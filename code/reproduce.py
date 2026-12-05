"""Reproduce the article's quantitative checks from an extracted archive."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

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


def article():
    text = (ROOT/"PAPER_COMPLETE.md").read_text(encoding="utf8")
    anchors = re.findall(r'<a id="([^"]+)"></a>',text)
    assert len(anchors) == len(set(anchors))
    assert not set(re.findall(r'\]\(#([^)]+)\)',text)) - set(anchors)
    figures = re.findall(r'!\[[^]]+\]\(([^)]+)\)',text)
    assert len(set(figures)) == len(figures) == 5
    for filename in figures:
        assert (ROOT/filename).read_bytes()[:8] == b"\x89PNG\r\n\x1a\n"
    tags = re.findall(r'\\tag\{([^}]+)\}',text)
    assert len(tags) == len(set(tags))
    assert set(map(str,range(1,20))) <= set(tags)
    refs = re.findall(r'<a id="ref-(\d+)">',text)
    assert refs == list(map(str,range(1,len(refs)+1)))
    assert set(refs) == set(re.findall(r'\]\(#ref-(\d+)\)',text))
    assert text.count("$$")%2 == 0
    outside = re.sub(r'\$\$.*?\$\$',"",text,flags=re.S)
    assert all(line.count("$")%2 == 0 for line in outside.splitlines())
    for expr in re.findall(r'\$\$(.*?)\$\$',text,flags=re.S) + re.findall(r'\$([^$\n]+)\$',outside):
        expr = re.sub(r'\\[{}]', '', expr)
        assert expr.count("{")==expr.count("}"), expr
    print("Checked article anchors, math delimiters, braces, citations, equations and five images.", flush=True)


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
    ap.add_argument("--manifest", action="store_true",help="Check all packaged hashes first.")
    ap.add_argument("--full", action="store_true",help="Also run numerical tests and regenerate all BB tables.")
    args = ap.parse_args()
    if not __debug__:
        raise RuntimeError("Please enable Python assertions.")
    if args.manifest:
        manifest()
    article()
    run("check_article.py")
    run("-m","unittest","discover","-s","checks","-v")
    run("-m","unittest","discover","-s","certificates","-v")
    for name in ("check_keys","check_walls","check_rotated_screening","check_toric"):
        run("theory/"+name+".py")
    run("gibbs_example.py")
    run("adaptive.py")
    run("circuit/rank_cost.py","--verify")
    run("circuit/parity.py","--verify")
    run("certificates/finite_surface.py","--verify","certificates/finite_surface.json")
    run("certificates/joint.py")
    with TemporaryDirectory() as tmp:
        p = Path(tmp)
        (p/"checks").mkdir()
        shutil.copyfile(BASE/"path_certificate.py", p/"path_certificate.py")
        run("path_certificate.py","--table",cwd=p)
        assert (p/"checks/path_bounds.csv").read_text() == (BASE/"checks/path_bounds.csv").read_text()
        if args.full:
            run("theory/check_hgp_conjugation.py", numerical=True)
            run("-m","unittest","discover","-s","circuit","-v", numerical=True)
            dst = p/"bb.json"
            run("circuit/bb_pair_audit.py","--output",str(dst), numerical=True)
            expected = json.loads((BASE/"circuit/bb_pair_audit_results.json").read_text())
            rebuilt = json.loads(dst.read_text())
            compare(expected, rebuilt)
            sys.path.insert(0,str(BASE/"circuit"))
            from planning import rows
            compare(json.loads((BASE/"circuit/planning.json").read_text()), list(rows()))
            for script, name, options in (
                    ("parallel_audit.py", "parallel_audit_exact.json", ["reference","--cycles","1","2","--rates","0.0001","0.001","--output"]),
                    ("parallel_audit.py", "parallel_audit_results.json", ["reference","--simulations","1000000","--output"]),
                    ("replay.py","replay_results.json",["--out"])):
                run("circuit/"+script,*options,str(dst),numerical=True)
                compare(json.loads((BASE/"circuit"/name).read_text()),json.loads(dst.read_text()))
            print("Rebuilt all BB pair, weight and decoder tables.")
    print("All requested checks passed.")


if __name__=="__main__":
    main()
