"""Retrieve selected upstream Willow ZIP members with CRC and SHA-256 checks."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
import os
from pathlib import Path
import re
import urllib.request
from tempfile import TemporaryDirectory
import zipfile


ARCHIVE = 'google_105Q_surface_code_d3_d5_d7'
ARCHIVE_LENGTH = 5716907033
ARCHIVE_MD5 = '21fa6ad35b395d838ebcdbc92e364a12'
URL = f'https://zenodo.org/records/13273331/files/{ARCHIVE}.zip?download=1'
DECODER = 'harmony_decoder_with_si1000_prior'
MEMBERS = (
    'metadata.json',
    'circuit_noisy_si1000.stim',
    'detection_events.b8',
    'obs_flips_actual.b8',
    f'decoding_results/{DECODER}/obs_flips_predicted.b8',
    f'decoding_results/{DECODER}/error_model.dem',
)


class RemoteArchive:
    """Seekable ZIP reader with a small set of fetched byte ranges."""

    def __init__(self):
        self.position = 0
        self.ranges = []

    def seek(self, offset, whence=os.SEEK_SET):
        start = {os.SEEK_SET: 0, os.SEEK_CUR: self.position,
                 os.SEEK_END: ARCHIVE_LENGTH}[whence]
        self.position = start + offset
        if self.position < 0:
            raise ValueError('Cannot seek before the archive start')
        return self.position

    def tell(self):
        return self.position

    def seekable(self):
        return True

    def cache(self, start, stop):
        for cached_start, cached_stop, data in self.ranges:
            if cached_start <= start <= stop <= cached_stop:
                return data[start-cached_start:stop-cached_start]
        url = f'{URL}&member_range={start}-{stop-1}'
        request = urllib.request.Request(url, headers={'Range': f'bytes={start}-{stop-1}',
                                                     'Accept-Encoding': 'identity'})
        with urllib.request.urlopen(request, timeout=45) as response:
            content_range = f'bytes {start}-{stop-1}/{ARCHIVE_LENGTH}'
            if response.status != 206 or response.headers.get('Content-Range') != content_range:
                raise OSError(f'Zenodo did not return the requested range: {content_range}')
            data = response.read(stop - start + 1)
        if len(data) != stop - start:
            raise OSError(f'Incomplete byte range {content_range}')
        self.ranges.append((start, stop, data))
        return data

    def read(self, size=-1):
        start = self.position
        stop = ARCHIVE_LENGTH if size < 0 else min(start + size, ARCHIVE_LENGTH)
        if start >= stop:
            return b''
        data = self.cache(start, stop)
        self.position = stop
        return data


def verify_archive(path):
    digest = hashlib.md5()
    with path.open('rb') as archive:
        for block in iter(lambda: archive.read(1024 * 1024), b''):
            digest.update(block)
    if digest.hexdigest() != ARCHIVE_MD5:
        raise ValueError(f'The ZIP does not match Zenodo MD5 {ARCHIVE_MD5}')


def write_supplement(archive, entries, destination, pinned):
    destination.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination.parent) as tmp:
        staged = Path(tmp)/'members.zip'
        with zipfile.ZipFile(staged, 'w') as subset:
            for member in entries:
                name = member.filename.split('/', maxsplit=1)[1]
                data = archive.read(member)
                observed = {'bytes': len(data), 'sha256': hashlib.sha256(data).hexdigest(),
                            'zip_crc32': f'{member.CRC:08x}'}
                if observed != pinned[name]:
                    raise ValueError(f'Upstream member differs from its pinned identity: {name}')
                info = zipfile.ZipInfo(name, (2024,8,20,0,0,0))
                info.compress_type = zipfile.ZIP_DEFLATED
                info.external_attr = 0o100644 << 16
                subset.writestr(info, data)
        staged.replace(destination)
    print(f'Verified and packed {len(entries)} D56 source members in {destination}')


def fetch(archive_path, out, configurations, d56=None):
    if archive_path:
        verify_archive(archive_path)
        source = archive_path
    else:
        source = RemoteArchive()
        source.cache(ARCHIVE_LENGTH - 2 * 1024 * 1024, ARCHIVE_LENGTH)

    with zipfile.ZipFile(source) as archive:
        configs = sorted({name.split('/')[1] for name in archive.namelist()
                          if re.fullmatch(fr'{ARCHIVE}/d\d_at_\w+/', name)})
        if not configurations and not d56:
            print('\n'.join(configs))
            return
        if d56:
            pinned = json.loads(Path(__file__).with_name('willow_d56_manifest.json').read_text())['members']
            selected = [f'{ARCHIVE}/{name}' for name in sorted(pinned)]
        else:
            selected = [f'{ARCHIVE}/README/README.md']
            for config in configurations:
                selected.extend(f'{ARCHIVE}/{config}/{name}' for name in MEMBERS)
        entries = [archive.getinfo(name) for name in selected]
        if isinstance(source, RemoteArchive):
            ranges = []
            for info in sorted(entries, key=lambda entry: entry.header_offset):
                start = info.header_offset
                # The small cushion includes the local header and ZIP64 fields.
                stop = min(ARCHIVE_LENGTH, start + info.compress_size + 4096)
                if ranges and start <= ranges[-1][1] + 65536:
                    ranges[-1] = (ranges[-1][0], max(ranges[-1][1], stop))
                else:
                    ranges.append((start, stop))
            with ThreadPoolExecutor(max_workers=4) as pool:
                for _ in pool.map(lambda bounds: source.cache(*bounds), ranges):
                    pass

        if d56:
            write_supplement(archive, entries, d56, pinned)
            return

        manifest = {'doi': '10.5281/zenodo.13273331', 'version': '1.0.0',
                    'license': 'CC BY 4.0', 'source_url': URL,
                    'upstream_archive_md5': ARCHIVE_MD5, 'members': {}}
        for info in entries:
            content = archive.read(info)
            relative = info.filename.split('/', maxsplit=1)[1]
            destination = out / relative
            destination.parent.mkdir(parents=True, exist_ok=True)
            destination.write_bytes(content)
            manifest['members'][relative] = {
                'sha256': hashlib.sha256(content).hexdigest(), 'bytes': len(content),
                'zip_crc32': f'{info.CRC:08x}',
            }
            print(f'{relative} ({len(content):,} bytes)', flush=True)
        (out / 'source_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n',
                                                  encoding='utf-8')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, help='Use a local copy of the upstream ZIP')
    parser.add_argument('--out', type=Path, default=Path('inputs'))
    parser.add_argument('config', nargs='*', help='Configuration paths, e.g. d3_at_q8_5/X/r30')
    parser.add_argument('--d56', type=Path, metavar='ZIP', help='Fetch the pinned preparation-analysis members into ZIP')
    args = parser.parse_args()
    if args.d56 and args.config:
        parser.error('--d56 selects its own members and takes no configuration paths')
    fetch(args.archive, args.out, args.config, args.d56)


if __name__ == '__main__':
    main()
