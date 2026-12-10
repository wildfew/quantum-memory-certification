"""Verify the Paper A Markdown manuscript and internal cross-references."""
import argparse
from pathlib import Path
import re
from urllib.parse import unquote, urlsplit


ANCHOR = re.compile(r'^<a id="([\w-]+)"></a>[ \t]*$', re.M)
MARKDOWN_LINK = re.compile(
    r'(!?)\[([^\[\]\n]+)\]\((<[^>\n]+>|(?:[^()\s]+|\([^()\n]*\))+)(?:[ \t]+"[^"\n]*")?\)'
)
APPENDIX = re.compile(r'^## Appendix ([A-I])\. ', re.M)
OBJECTS = {
    'Theorem': {'': 4},
    'Proposition': {'': 5, 'B': 2},
    'Lemma': {'': 1, 'C': 1},
    'Corollary': {'': 2, 'D': 1},
    'Figure': {'': 5, 'B': 2},
    'Table': {'': 4, 'A': 1, 'B': 1, 'G': 1, 'I': 2},
}
ASSET_PREFIXES = {'Figure': 'fig-', 'Table': 'tab-'}
STATEMENT_ANCHORS = {
    'thm-dilute': ('Theorem', '1'),
    'thm-loss': ('Theorem', '2'),
    'thm-order': ('Theorem', '3'),
    'thm-parities': ('Theorem', '4'),
    'thm-hgp': ('Proposition', '1'),
    'thm-budget': ('Proposition', '2'),
    'prop-screen': ('Proposition', '3'),
    'prop-gibbs': ('Proposition', '4'),
    'prop-st': ('Proposition', '5'),
    'thm-segments': ('Proposition', 'B1'),
    'thm-windows': ('Proposition', 'B2'),
    'lem-scopes': ('Lemma', '1'),
    'lem-wall': ('Lemma', 'C1'),
    'cor-patch': ('Corollary', '1'),
    'corollary-2': ('Corollary', '2'),
    'cor-history': ('Corollary', 'D1'),
}
OBJECT_LABEL = r'[A-Z]?\d+(?:\([A-Za-z]+\))?(?![\w(])'
CAPTION = re.compile(r'^\*\*(' + '|'.join(OBJECTS) + rf') ({OBJECT_LABEL})', re.M)
THEOREM_PART = re.compile(r'^[ \t]*(?:\*\*)?(?:Part )?\(([ab])\)(?=\*\*|[.: \t]|$)', re.M)
TAG = re.compile(r'\\tag\{([^}]+)\}')
MATH = re.compile(r'\$\$.*?\$\$|\$[^$\n]+\$', re.S)
EQUATION_LINK = r'\[\(([A-Z]?\d+)\)\]\(#eq-[\w-]+\)'
SEPARATOR = r'(?:[ \t]*(?:[–—-]|,)[ \t]*(?:(?:and|or)[ \t]+)?|[ \t]+(?:and|or|to)[ \t]+)'
OBJECT_ITEM = re.compile(rf'\[({OBJECT_LABEL})\]\(#([\w-]+)\)|\b({OBJECT_LABEL})')
OBJECT_CALLOUT = re.compile(
    r'(?<!supplementary )\b(figures?|figs?\.|tables?|propositions?|props?\.|theorems?|lemmas?|corollary|corollaries)'
    rf'[ \t]+((?:{OBJECT_ITEM.pattern})(?:{SEPARATOR}(?:{OBJECT_ITEM.pattern}))*)',
    re.I,
)


def numbered(prefix, count):
    return [prefix + str(i) for i in range(1, count + 1)]


def check_links(root, text, anchors):
    """Resolve all local links without fetching any external URL."""
    internal = []
    images = []
    for image, label, raw in MARKDOWN_LINK.findall(MATH.sub('', text)):
        target = urlsplit(raw.strip('<>'))
        if target.scheme or target.netloc:
            assert not image, raw
            continue
        fragment = unquote(target.fragment)
        if target.path:
            path = (root / unquote(target.path)).resolve()
            assert path.is_relative_to(root) and path.is_file(), raw
            if fragment:
                assert path.suffix.lower() == '.md' and fragment in ANCHOR.findall(
                    path.read_text(encoding='utf8')), raw
            if image:
                assert not fragment and path.is_relative_to(root / 'figures') and path.suffix == '.png', raw
                with path.open('rb') as asset:
                    assert asset.read(8) == b'\x89PNG\r\n\x1a\n', raw
                images.append(path)
        else:
            assert not image and fragment in anchors, (label, raw)
            internal.append((label, fragment))
    assert len(images) == len(set(images)) == 7
    return internal


def check_numbering(body, anchors, displays):
    appendices = list(APPENDIX.finditer(body))
    boundaries = [match.start() for match in appendices] + [len(body)]
    parts = {'': body[:boundaries[0]]}
    for appendix, start, end in zip(appendices, boundaries, boundaries[1:]):
        parts[appendix[1]] = body[start:end]
    for appendix, part in parts.items():
        counts = {}
        for kind, label in CAPTION.findall(part):
            counts.setdefault(kind, []).append(label)
        for kind, expected in OBJECTS.items():
            assert counts.get(kind, []) == numbered(appendix, expected.get(appendix, 0)), (appendix, kind, counts)

    expected_tags = {'': 25, 'A': 3, 'B': 6, 'C': 6, 'D': 1, 'E': 5}
    for appendix, part in parts.items():
        assert TAG.findall(part) == numbered(appendix, expected_tags.get(appendix, 0)), (appendix, TAG.findall(part))
    tags = TAG.findall(body)
    targets = {}
    for anchor, match in anchors.items():
        if anchor.startswith('eq-'):
            display = re.match(r'\s*\$\$(.*?)\$\$', body[match.end():], re.S)
            assert display, f'No display at #{anchor}'
            found = TAG.findall(display[1])
            assert len(found) == 1, (anchor, found)
            targets[anchor] = found[0]
    assert sorted(targets.values()) == sorted(tags), (sorted(targets.values()), sorted(tags))
    assert sorted(tag for display in displays for tag in TAG.findall(display[1])) == sorted(tags)
    assert targets.get('eq-fold') == 'A3'
    for anchor in ('eq-patch-menu', 'eq-css-bulk', 'eq-sampling-endpoint'):
        assert targets.get(anchor, '').isdecimal(), f'Missing main equation #{anchor}'
    assert re.search(r'^### A\.1\. [^\n]+\n(?:(?!^### ).)*?<a id="eq-fold"></a>', parts['A'], re.M | re.S)
    return tags, targets


def object_targets(body, anchors, matches):
    """Match displayed captions and theorem parts to their stable anchors."""
    objects = {}
    for caption in CAPTION.finditer(body):
        kind, label = caption.groups()
        target = next(match[1] for match in reversed(matches) if match.start() < caption.start())
        if kind in ASSET_PREFIXES:
            assert target.startswith(ASSET_PREFIXES[kind]), (caption[0], target)
        else:
            assert STATEMENT_ANCHORS.get(target) == (kind, label), (caption[0], target)
        assert target not in objects, (caption[0], target)
        objects[target] = kind, (label,)

    assert 'thm-toric' in anchors, 'Missing Theorem 2(b) anchor'
    end_of_section = anchors['sec-connected'].start()
    assert anchors['thm-loss'].end() < anchors['thm-toric'].start() < end_of_section, 'Misplaced Theorem 2(b) anchor'
    theorem = body[anchors['thm-loss'].end():end_of_section]
    assert THEOREM_PART.findall(theorem) == ['a', 'b'], 'Theorem 2 must have exactly parts (a) and (b)'
    torus = THEOREM_PART.match(body[anchors['thm-toric'].end():end_of_section].lstrip())
    assert torus and torus[1] == 'b', '#thm-toric must precede Theorem 2(b)'
    objects['thm-loss'] = 'Theorem', ('2', '2(a)')
    objects['thm-toric'] = 'Theorem', ('2(b)',)
    return objects


def check(root=None, article=None):
    root = Path(root).resolve() if root else Path(__file__).resolve().parents[1]
    article = Path(article) if article else root / 'PAPER_A.md'
    t = article.read_text(encoding='utf8')
    body, bib = re.split(r'^## References[ \t]*\n', t, flags=re.M)
    assert body.rstrip().endswith('<a id="references"></a>')
    matches = list(ANCHOR.finditer(t))
    anchors = {match[1]: match for match in matches}
    assert len(anchors) == len(matches), 'Duplicate manuscript anchors'
    links = check_links(root, t, anchors)
    assert not re.findall(r'[\x00-\x08\x0b-\x1f]|@@|TODO|FIXME|TBD', t)
    rom = "I II III IV V VI".split()
    assert re.findall(r'^## ([IVX]+)\. ', body, re.M) == rom
    assert re.findall(r'^## Appendix ([A-I])\. ', body, re.M) == list('ABCDEFGHI')
    intro = body.split('## I. Introduction')[1].split('<a id="sec-model">')[0]
    road = intro.strip().split('\n\n')[-1]
    assert re.findall(r'Section \[([IVX]+)\]\(#sec-', road) == rom[1:]
    assert re.findall(r'\[([A-I])\]\(#sec-app-', road) == ['A', 'I']
    assert t.splitlines()[2] == 'Qiwei Zhang, Weijian Liu'
    assert 150 <= len(body.split('## Abstract\n')[1].split('<a id="sec-intro">')[0].split()) <= 225
    assert 'arxiv.org/html/' not in bib
    assert t.count('take full responsibility') == t.count('## AI use disclosure') == 1
    assert 'OpenAI' not in t.split('## AI use disclosure')[0]
    assert 'OpenAI' not in t.split('## Data and code availability')[1]
    assert 'sec-patch-audit' in t and 'sec-app-b-12' in t
    index = body.split('**Table A1.')[1].split('\n\n')[1]
    for label in STATEMENT_ANCHORS:
        assert f'](#{label})' in index, ('Missing statement in Table A1', label)
    for file in re.findall(r'\x60([^\x60]+\.py)\x60',index):
        assert (root / file).is_file(),file
    for part in re.split(r'^## ', body, flags=re.M):
        nums = re.findall(r'^### (?:([A-I])\.)?([A-Z]|\d+)\. ', part, re.M)
        if not nums:
            continue
        for i, (a, k) in enumerate(nums, 1):
            if a:
                assert part.startswith('Appendix ' + a + '.') and k == str(i), (part[:30], nums)
            else:
                assert k == chr(i + 64), (part[:30], nums)
    table_count = sum(OBJECTS['Table'].values())
    assert len(re.findall(r'^\|[ :|-]+\|$', body, re.M)) == table_count
    for table in re.findall(r'(?:^\|.*\|\n)+', body, re.M):
        widths = {line.count('|') for line in table.splitlines()}
        assert len(widths) == 1, table[:100]
    displays = list(re.finditer(r'\$\$(.*?)\$\$', body, re.S))
    assert len(displays) * 2 == body.count('$$')
    tags, equations = check_numbering(body, anchors, displays)
    objects = object_targets(body, anchors, matches)
    labels = {kind: set() for kind in OBJECTS}
    for kind, aliases in objects.values():
        labels[kind].update(aliases)
    for a, k in links:
        near = t[anchors[k].end():].lstrip()
        # Allow stacked alias anchors immediately before a heading
        while near.startswith('<a id="'):
            near = near.split('</a>', 1)[1].lstrip()
        if k.startswith('ref-'):
            assert a == k[4:] and near.startswith('[' + k[4:] + '] '), (a, k)
        elif k.startswith('sec-'):
            if re.fullmatch(r'[IVX]+ [A-Z]', a):
                section, sub = a.split()
                parent = re.findall(r'^## ([IVX]+)\. ', body[:anchors[k].start()], re.M)[-1]
                assert parent == section and near.startswith('### ' + sub + '. '), (a, k, parent, near[:60])
            else:
                assert re.match(r'##+ (?:Appendix )?' + re.escape(a) + r'\.', near), (a, k, near[:70])
        elif k in equations:
            assert a == f'({equations[k]})', (a, k)
        elif k in objects:
            assert a in objects[k][1], (a, k, objects[k])
        else:
            assert k == 'references' and a.lower() == 'references', (a, k)
    inline = re.sub(r'\$\$.*?\$\$', '', body, flags=re.S)
    assert all(line.count('$') % 2 == 0 for line in inline.splitlines())
    for math in [m[1] for m in displays] + re.findall(r'\$([^$\n]+)\$', inline):
        group = re.sub(r'\\[{}]', '', math)
        depth = 0
        for char in group:
            depth += (char == '{') - (char == '}')
            assert depth >= 0, math
        assert depth == 0, math
    for m in displays:
        z = re.sub(r'\\(?:end\{(?:aligned|cases)\}|tag\{.*?\})', '', m[1]).strip()
        after = body[m.end():].strip()
        assert z[-1] in '.,' and not (z[-1] == '.' and after[0].islower()) and not (z[-1] == ',' and after[0].isupper()), (z, after[:35])
    prose = MATH.sub('', body)
    assert not re.search(r'(?:Section|Sec\.) [1-9]|§\d|\(10[abc]\)', prose)
    assert not set(re.findall(r'\(([A-Z]?\d+)\)', prose)) - set(tags)
    assert not re.search(r'(?<!\[)\([A-Z]?\d+\)', prose)
    equation_groups = re.compile(rf'\b(?:Equations?|Eqs?\.)[ \t]+{EQUATION_LINK}(?:{SEPARATOR}{EQUATION_LINK})*')
    groups = list(equation_groups.finditer(prose))
    assert all(any(group.start() <= match.start() < group.end() for group in groups)
               for match in re.finditer(EQUATION_LINK, prose)), 'Equation link lacks an equation callout'
    kinds = {'f': 'Figure', 't': 'Table', 'p': 'Proposition', 'l': 'Lemma', 'c': 'Corollary'}
    for match in OBJECT_CALLOUT.finditer(prose):
        callout, items = match.group(1, 2)
        kind = 'Theorem' if callout.lower().startswith('theorem') else kinds[callout[0].lower()]
        for label, target, plain in OBJECT_ITEM.findall(items):
            if target:
                assert target in objects and objects[target][0] == kind and label in objects[target][1], (callout, items)
            else:
                assert plain in labels[kind], (callout, items)
    assert r'1/\log_2 6' in body.split('## III.')[1].split('## IV.')[0]
    assert 'dp^4' in body and '4,123' in body and '0.678' in body
    refs = re.findall(r'^\[(\d+)\] ', bib, re.M)
    seq = list(dict.fromkeys(re.findall(r'\]\(#ref-(\d+)\)', body)))
    assert len(refs) == 55 and refs == seq == [str(i + 1) for i in range(len(refs))]
    assert not re.search(r'\[\d+(?:[ \t]*[,–—-][ \t]*\d+)*\](?!\()', prose), 'Unlinked numbered citation'
    urls = re.findall(r'\]\((https://[^)]+)\)', bib)
    assert len(urls) == len(set(urls)) == len(refs)
    entries = re.findall(r'^<a id="ref-(\d+)"></a>[ \t]*\n\s*\[(\d+)\] ', bib, re.M)
    assert entries == [(number, number) for number in refs], 'Mismatched bibliography anchors'
    assert [key for key in anchors if key.startswith('ref-')] == ['ref-' + number for number in refs]
    assert 'tree/v1.0.0' in intro and 'tree/v1.0.1' in intro
    for target, (kind, names) in objects.items():
        if kind in ('Figure','Table'):
            assert any(fragment == target for _,fragment in links), ('Uncited',kind,names)
    for target in ('sec-patch-audit','sec-app-b-12','sec-app-i-7'):
        assert any(fragment == target for _,fragment in links),target
    print('Roadmap II-VI, monotonic appendices A-I, all subsections, 4 theorems (including parts 2(a) and 2(b)), '
          f'7 propositions, 2 lemmas, 3 corollaries, 7 figures, {table_count} tables,', len(displays),
          'display equations,', len(tags), 'tags,', len(links), 'internal links and', len(refs),
          'ordered references verified.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('article', nargs='?', type=Path, help='Optional Markdown preview to check')
    check(article=parser.parse_args().article)
