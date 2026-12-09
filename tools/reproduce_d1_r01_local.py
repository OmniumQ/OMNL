"""Run the archived R01 using its included source copies, without rewriting original scripts.
WARNING: executing updates output CSVs in the target directory. Use a working copy.
"""
from pathlib import Path
import argparse, runpy, tempfile, shutil, os
p=argparse.ArgumentParser();p.add_argument("--output", required=True);a=p.parse_args()
src=Path(__file__).resolve().parents[1]/"experiments"/"OMNL_DENEY1_R01"
dst=Path(a.output).resolve()
if dst.exists(): raise SystemExit("Choose a new output directory")
shutil.copytree(src,dst)
for name in ("run.py","internal.py"):
    original=dst/name
    lines=original.read_text(encoding="utf-8").splitlines(keepends=True)
    start=next(i for i,l in enumerate(lines) if l.startswith("with zipfile.ZipFile("))
    end=start+1
    while end<len(lines) and lines[end].startswith((" ","\t")): end+=1
    adapted=dst/("portable_"+name)
    adapted.write_text("".join(lines[:start]+lines[end:]),encoding="utf-8")
    runpy.run_path(str(adapted),run_name="__main__")
