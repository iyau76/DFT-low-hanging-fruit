"""Rebuild the catalogue, replay certificates, optionally typeset the papers."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time
import zipfile

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
PAPER = ("main.tex", "references.bib")
REQUIRED = (*PAPER, "README.md", "AUDIT.md", "certify.py", "claim.json")
PATTERN = r"(\d{3})_[a-z][a-z0-9_]*"
BEGIN, END = "<!-- index:start -->", "<!-- index:end -->"


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def load():
    records = {}
    for p in sorted(ROOT.iterdir()):
        if not p.is_dir() or not re.match(r"\d", p.name):
            continue
        match = re.fullmatch(PATTERN, p.name)
        require(match, p.name)
        num = match[1]
        require(num not in records, "Duplicate ID " + num)
        for f in REQUIRED:
            require((p/f).is_file() and (p/f).stat().st_size, f"{p.name}: missing {f}")
        doc = json.loads((p/"claim.json").read_text(encoding="utf8"))
        require((p/"README.md").read_text(encoding="utf8").splitlines()[0] == "# "+doc["title"],
                f"{num}: README and claim titles differ")
        require(doc["id"] == num and doc["schema"] == 1, num)
        for k in ("title","statement","check","manual","kind","output"):
            require(isinstance(doc[k],str) and doc[k].strip() and "|" not in doc[k]
                    and "\n" not in doc[k], f"{num}: {k}")
        require(isinstance(doc["requires"],list) and isinstance(doc["hypotheses"],list)
                and all(isinstance(s,str) and s for s in doc["hypotheses"])
                and doc["hypotheses"], num)
        require(doc["output"].startswith("CERTIFIED: "), num)
        require(not doc["formalized"], "Add a Lean build before declaring formalization")
        require(not any(x.is_symlink() for x in p.rglob("*")), "Symlinks not supported")
        for md in p.rglob("*.md"):
            for link in re.findall(r"\]\(([^)\s]+)\)", md.read_text(encoding="utf8")):
                target = link.split("#")[0]
                if target=="main.pdf" and md.parent==p and (p/"figures").is_dir():
                    continue  # The paper build itself can restore a missing generated PDF.
                if target and not target.startswith(("https://","http://","mailto:")):
                    file = (md.parent / target).resolve()
                    require(file.is_relative_to(ROOT) and file.exists(), f"{md.name} -> {link}")
        records[num] = (p,doc)
    require(records, "No claims found")
    return records


def order(records, ids):
    out, active = [], set()
    def visit(num):
        require(num in records, "No such ID " + str(num))
        require(num not in active, "Cyclic prerequisite " + num)
        if num in out:
            return
        active.add(num)
        for dep in records[num][1]["requires"]:
            visit(dep)
        active.remove(num)
        out.append(num)
    for num in ids or records:
        visit(num)
    return out


def index(records, update):
    rows = ["| 编号 | 题名 | 证据类型 | 程序复算范围 |",
            "|---|---|---|---|"]
    for n,(p,d) in records.items():
        rows.append(f"| [{n}]({p.name}/claim.json) | [{d['title']}]({p.name}/) | "
                    f"{d['kind']} | {d['check']} · [审计]({p.name}/AUDIT.md) |")
    path = ROOT/"README.md"
    old = path.read_text(encoding="utf8")
    require(old.count(BEGIN) == old.count(END) == 1, "README index markers missing")
    result = old.split(BEGIN)[0]+BEGIN+"\n"+"\n".join(rows)+"\n"+END+old.split(END)[1]
    if update:
        path.write_text(result,encoding="utf8",newline="\n")
    require(update or old == result, "Run python tools/check.py --update --index-only")
    BUILD.mkdir(exist_ok=True)
    (BUILD/"catalog.json").write_text(json.dumps([d for _,d in records.values()],
        indent=2, ensure_ascii=False)+"\n",encoding="utf8")
    (BUILD/"index.md").write_text("\n".join(rows)+"\n",encoding="utf8")


def run(cmd, p, seconds=600):
    env = dict(os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", MKL_NUM_THREADS="1")
    proc = subprocess.run(cmd, cwd=p, env=env, stdout=subprocess.PIPE,
                          stderr=subprocess.STDOUT, timeout=seconds)
    out = proc.stdout.decode("utf8","replace").strip()
    require(proc.returncode == 0, f"{cmd} failed\n{out[-2400:]}")
    return out


def replay(src, doc, temp):
    # Test from a copy with no parent-project files and disabled user site/PYTHONPATH.
    dest = temp/"entry"
    shutil.copytree(src,dest,ignore=shutil.ignore_patterns("__pycache__",".git"))
    out = run([sys.executable,"-I","-B","certify.py"],dest)
    require(out.splitlines()[-1] == doc["output"], "Unexpected certificate scope: "+out[-400:])
    if (dest/"portable").is_dir():
        portable = dest/"portable"
        tiny = run([sys.executable,"-I","-B","run.py"],portable)
        require(json.loads(tiny.splitlines()[-1]) == json.loads((portable/"claim.json").read_text()),
                "Portable interval mismatch")
    (BUILD/(src.name+".log")).write_text(out+"\n",encoding="utf8")


def tex(p):
    return run(["pdflatex","-no-shell-escape","-halt-on-error","-interaction=nonstopmode","main.tex"],p,90)


def clean_log(stage):
    # Only the last pass must be clean. Cross-references settle on earlier passes.
    log = (stage/"main.log").read_text(encoding="latin1")
    issues = [line for line in log.splitlines() if re.search(
        r"\bwarning(?:s)?\s*[:(]|undefined (references|citations)|Missing character:|(?:Over|Under)full \\[hv]box",
        line,re.I)]
    require(not issues, "TeX diagnostics:\n" + "\n".join(issues[:12]))


def typeset(src, temp, redraw=False):
    stage = temp/"paper"
    stage.mkdir()
    files = list(map(Path,PAPER))
    illustrated = (src/"figures").is_dir()
    if illustrated:
        files += [x.relative_to(src) for x in sorted((src/"figures").rglob("*"))
                  if x.is_file() and x.suffix in {".pdf",".png",".svg",".py",".csv",".json"}]
        require(Path("figures/make_figures.py") in files and any(x.suffix==".pdf" for x in files),
                f"{src.name}: incomplete figures")
        for pdf in (x for x in files if x.suffix==".pdf"):
            require(pdf.with_suffix(".svg") in files or pdf.with_suffix(".png") in files,
                    f"{pdf}: missing preview")
        # The figure script and proof must remain reproducible after extraction.
        if (src/"kernels").is_dir():
            files += [x.relative_to(src) for x in sorted((src/"kernels").rglob("*"))
                      if x.is_file() and x.suffix in {".json",".py"}]
            files.append(Path("certify.py"))
    for name in files:
        (stage/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src/name,stage/name)
    if illustrated:
        for extra in ("requirements.txt","LICENSE"):
            shutil.copyfile(ROOT/extra,stage/extra)
            files.append(Path(extra))
        for num in json.loads((src/"claim.json").read_text(encoding="utf8"))["requires"]:
            if num=="006":
                for extra in ("trial.json","certify.py"):
                    name=Path("threshold")/extra
                    (stage/name).parent.mkdir(exist_ok=True)
                    shutil.copyfile(ROOT/"006_critical_charge"/extra,stage/name)
                    files.append(name)
    tex(stage)
    bib=run(["bibtex","main"],stage,60)
    require("Warning--" not in bib,bib)
    tex(stage)
    tex(stage)
    clean_log(stage)
    archive = temp/"source.zip"
    with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED) as z:
        for name in (*files,Path("main.bbl")):
            z.write(stage/name,name.as_posix())
    with zipfile.ZipFile(archive) as z:
        require(z.testzip() is None, src.name)
        dest = temp/"unpacked"
        z.extractall(dest)
    tex(dest)
    tex(dest)
    clean_log(dest)
    pdf = dest/"main.pdf"
    require(pdf.read_bytes().startswith(b"%PDF"),src.name)
    if illustrated and redraw:
        run([sys.executable,"-I","-B","figures/make_figures.py"],dest)
        for name in files:
            if name.suffix in {".png",".svg",".pdf"}:
                require((dest/name).read_bytes()==(stage/name).read_bytes(),
                        f"{name}: rendering differs, check figure inputs and renderer versions")
    shutil.copyfile(archive, BUILD/(src.name+".zip"))
    shutil.copyfile(pdf, BUILD/(src.name+".pdf"))
    if illustrated or (src/"main.pdf").exists():
        shutil.copyfile(pdf,src/"main.pdf")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("ids",nargs="*")
    ap.add_argument("--update",action="store_true",help="regenerate README table")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--index-only",action="store_true")
    mode.add_argument("--papers",action="store_true",help="also build and round-trip TeX archives")
    mode.add_argument("--papers-only",action="store_true")
    ap.add_argument("--redraw",action="store_true",help="also compare regenerated figures inside the unpacked archive")
    args = ap.parse_args()
    if args.redraw and not (args.papers or args.papers_only):
        ap.error("--redraw requires --papers or --papers-only")
    records = load()
    order(records,[])
    index(records,args.update)
    if args.index_only:
        return
    report = []
    for n in order(records,args.ids):
        p,doc = records[n]
        start = time.monotonic()
        with tempfile.TemporaryDirectory() as name:
            if not args.papers_only:
                replay(p,doc,Path(name))
            if args.papers or args.papers_only:
                typeset(p,Path(name),args.redraw)
        seconds = round(time.monotonic()-start,2)
        print(n, seconds, "s", "TeX" if args.papers_only else doc["output"], flush=True)
        report.append(dict(id=n,seconds=seconds,arithmetic=not args.papers_only,
                           tex=args.papers or args.papers_only))
    (BUILD/"report.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    hashes = []
    for n in report:
        p = records[n["id"]][0]
        for ext in ([".pdf",".zip"] if n["tex"] else []) + ([".log"] if n["arithmetic"] else []):
            f = BUILD/(p.name+ext)
            hashes.append(hashlib.sha256(f.read_bytes()).hexdigest()+"  "+f.name)
    (BUILD/"SHA256SUMS").write_text("\n".join(hashes)+"\n",encoding="ascii",newline="\n")


if __name__ == "__main__":
    main()
