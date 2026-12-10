"""Verify the Markdown manuscript and reproduce its quantitative checks."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

from check_article import check

BASE = Path(__file__).resolve().parent
ROOT = BASE.parent


def run(*args, cwd=BASE, numerical=False):
    cmd = [sys.executable, "-B"]
    if not numerical:
        cmd.append("-S")
    print("+", *args, flush=True)
    subprocess.run(cmd + list(args), cwd=cwd, check=True)


def manifest():
    entries = (ROOT / "SHA256SUMS").read_text(encoding="utf8").splitlines()
    for entry in entries:
        digest, name = entry.split("  ",1)
        path = (ROOT/name).resolve()
        assert path.is_relative_to(ROOT) and path.is_file(), name
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise RuntimeError("Digest mismatch for " + name)
    print("Verified",len(entries),"SHA-256 digests.",flush=True)


def compare(a,b):
    if isinstance(a,dict):
        assert a.keys()==b.keys()
        for key in a:
            compare(a[key], b[key])
    elif isinstance(a,list):
        assert len(a) == len(b)
        for x,y in zip(a,b):
            compare(x,y)
    elif isinstance(a,float):
        # Numerical inversion can differ in the last decimal places across SciPy builds.
        assert math.isclose(a,b,rel_tol=3e-8,abs_tol=1e-18),(a,b)
    else:
        assert a==b,(a,b)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--manifest", action="store_true", help="Verify SHA256SUMS before running the checks.")
    ap.add_argument("--full", action="store_true", help="Run the standard checks and all numerical replays.")
    ap.add_argument("--scheme1", action="store_true", help="Replay the nominal and detector-based Willow weighted-tail results.")
    ap.add_argument("--jobs", type=int, default=1, help="Workers for the nominal path enumeration.")
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError("Please enable Python assertions.")
    if args.manifest:
        manifest()
    check(root=ROOT)
    if args.scheme1 or args.full:
        import zipfile
        device = BASE/'device'
        run("checks/test_half_weight.py","-v")
        run("checks/test_willow_revision.py","-v")
        run("test_short_graph.py",cwd=device,numerical=True)
        with TemporaryDirectory(dir=ROOT) as stage:
            target=Path(stage)
            with zipfile.ZipFile(device/'willow_subset.zip') as z:
                assert all((target/name).resolve().is_relative_to(target.resolve()) for name in z.namelist())
                z.extractall(target)
            run('willow_observations.py','--inputs',str(target/'inputs'),'--verify','results',cwd=device,numerical=True)
            run('run_willow_validation.py','--inputs',str(target/'inputs'),'--verify','results',cwd=device,numerical=True)
            run('benchmark_willow_projection.py','--inputs',str(target/'inputs'),cwd=device,numerical=True)
            run('plot_willow.py','results/willow_v8_results.json',str(target/'figure5.png'),cwd=device,numerical=True)
            assert (target/'figure5.png').read_bytes().startswith(b'\x89PNG\r\n\x1a\n')
            for script, result, options in (
                    ('run_willow_weighted_records.py','willow_weighted_records.json',[]),
                    ('run_scheme1.py','willow_short_cycles.json',['--jobs',str(args.jobs)])):
                run(script,'--inputs',str(target/'inputs'),'--verify','results/'+result,
                    *options,cwd=device,numerical=True)
        if not args.full:
            print('All weighted-tail checks passed.')
            return
        harmony = ROOT / "supplement" / "harmony"
        run("check.py", "--results", "measured", "--repeat", "repeat",
            cwd=harmony / "half", numerical=True)
        run("verify.py", "results", "../inputs/willow_subset.zip",
            cwd=harmony / "partial", numerical=True)
    run("-m","unittest","discover","-s","checks","-v")
    run("-m","unittest","discover","-s","certificates","-v")
    for name in ("check_finite","check_single_probe","check_pinned","check_spacetime","check_interpolation","check_walls","check_rotated_screening","check_toric"):
        run("theory/"+name+".py")
    run("theory/check_cross.py")
    run("theory/check_pair_scales.py")
    run("pairs/pair_stabilizers.py", "--lattice", "11", "13", "17", "21", "25")
    run("pairs/pair_stabilizers.py","11")
    run("gibbs_example.py")
    run("adaptive.py")
    run("certificates/finite_surface.py","--verify","certificates/finite_surface.json")
    run("certificates/joint.py")
    with TemporaryDirectory(dir=ROOT) as tmp:
        p = Path(tmp)
        (p/"checks").mkdir()
        shutil.copyfile(BASE/"path_certificate.py", p/"path_certificate.py")
        run("path_certificate.py","--table",cwd=p)
        assert (p/"checks/path_bounds.csv").read_text() == (BASE/"checks/path_bounds.csv").read_text()
        import zipfile
        device = BASE/'device'
        with zipfile.ZipFile(device/'willow_subset.zip') as z:
            assert all((p/name).resolve().is_relative_to(p.resolve()) for name in z.namelist())
            z.extractall(p)
        run('verify_willow.py','--inputs',str(p/'inputs'),cwd=device)
        if args.full:
            run('finite_bounds.py',numerical=True)
            run('analyze_willow.py','--inputs',str(p/'inputs'),'--out',str(p/'willow'),cwd=device,numerical=True)
            for name in ['willow_summary.json']:
                compare(json.loads((device/'results'/name).read_text()),json.loads((p/'willow'/name).read_text()))
            print('Verified all Willow counts, model maps, witnesses, distances and confidence endpoints.')
            for denominator in (7,10,20):
                run("pairs/exact_distance_three.py","--verify",f"pairs/d3_p3_{denominator}.json",numerical=True)
            for script, filename in (("run_willow.py","willow_v8_results.json"), ("contrast.py","contrast.json")):
                dest = p/filename
                run(script,"--inputs",str(p/"inputs"),"--out",str(dest),cwd=device,numerical=True)
                compare(json.loads((device/"results"/filename).read_text()), json.loads(dest.read_text()))
            run("verify_results.py",str(p/"willow_v8_results.json"),"--inputs",str(p/"inputs"),
                "--pinned-manifest","willow_source_manifest.json",cwd=device,numerical=True)
            print("Verified the six projected dictionaries, contrasts and three exact pair LPs.")
            run("theory/check_hgp_conjugation.py", numerical=True)
    print("All requested checks passed.")


if __name__=="__main__":
    main()
