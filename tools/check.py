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


def load(restoring=()):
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
                if target=="main.pdf" and md.parent==p and (restoring is None or num in restoring):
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
    rows = ["| 编号 | 题名与中文导读 | 英文论文 | 证据类型 | 程序复算范围 |",
            "|---|---|---|---|---|"]
    for n,(p,d) in records.items():
        rows.append(f"| [{n}]({p.name}/claim.json) | [{d['title']}]({p.name}/) | "
                    f"[PDF]({p.name}/main.pdf) | {d['kind']} | {d['check']} · [审计]({p.name}/AUDIT.md) |")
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


def replay(src, doc, dest):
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


def finish_tex(folder):
    # A moving float can change page labels one pass after citations resolve.
    tex(folder)
    for _ in range(4):
        tex(folder)
        log = (folder/"main.log").read_text(encoding="latin1")
        if not re.search(r"Label\(s\) may have changed|Rerun to get|Rerun LaTeX",log,re.I):
            break
    clean_log(folder)


def files_for_paper(src):
    """Only the typesetting sources, arithmetic/plot inputs and their dependencies."""
    files = {Path(name): src/name for name in PAPER}
    for file in src.rglob("*"):
        if not file.is_file() or "__pycache__" in file.parts:
            continue
        name = file.relative_to(src)
        if file.suffix in {".json", ".py", ".npz", ".npy", ".csv"} or (
            name.parts[0] == "figures" and file.suffix in {".pdf", ".svg", ".png"}
        ):
            files[name] = file
    for name in ("requirements.txt","LICENSE"):
        files[Path(name)] = ROOT/name
    doc = json.loads((src/"claim.json").read_text(encoding="utf8"))
    for num in doc["requires"]:
        require(num == "006", f"{src.name}: add source inputs for prerequisite {num}")
        for name in ("trial.json","certify.py","claim.json"):
            files[Path("threshold")/name] = ROOT/"006_critical_charge"/name
    return files


def typeset(src, temp, redraw=False, *, verify=False, sync=True, figure_python=None):
    stage = temp/"paper"
    stage.mkdir()
    files = files_for_paper(src)
    images = sorted(x for x in files if x.suffix == ".pdf")
    require(Path("figures/make_figures.py") in files and images,
            f"{src.name}: missing plots or plotting program")
    for pdf in images:
        require(pdf.with_suffix(".svg") in files or pdf.with_suffix(".png") in files,
                f"{pdf}: missing preview")
    for name, source in files.items():
        (stage/name).parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(source,stage/name)
    tex(stage)
    bib=run(["bibtex","main"],stage,60)
    require("Warning--" not in bib,bib)
    finish_tex(stage)
    archive = temp/"source.zip"
    with zipfile.ZipFile(archive,"w",zipfile.ZIP_DEFLATED) as z:
        for name in sorted((*files,Path("main.bbl"))):
            z.write(stage/name,name.as_posix())
    with zipfile.ZipFile(archive) as z:
        require(z.testzip() is None, src.name)
        dest = temp/"unpacked"
        z.extractall(dest)
    if verify:
        # Re-run from the actual extracted distribution before compiling or plotting.
        if (dest/"threshold").is_dir():
            dep = dest/"threshold"
            output = run([sys.executable,"-I","-B","certify.py"],dep)
            expected = json.loads((dep/"claim.json").read_text(encoding="utf8"))["output"]
            require(output.splitlines()[-1] == expected, "Missing threshold certificate")
        replay(src,json.loads((dest/"claim.json").read_text(encoding="utf8")),dest)
    if redraw:
        # A stale figure left in place must not pass as a successful redraw.
        targets = [name for name in files if name.suffix in {".png",".svg",".pdf"}]
        for name in targets:
            (dest/name).unlink()
        run([figure_python or sys.executable,"-I","-B","figures/make_figures.py"],dest)
        for name in targets:
            require((dest/name).is_file() and (dest/name).read_bytes()==(stage/name).read_bytes(),
                    f"{src.name}/{name}: rendering differs, check inputs and renderer versions")
    finish_tex(dest)
    pdf = dest/"main.pdf"
    require(pdf.read_bytes().startswith(b"%PDF"),src.name)
    shutil.copyfile(archive, BUILD/(src.name+".zip"))
    shutil.copyfile(pdf, BUILD/(src.name+".pdf"))
    if sync and (not (src/"main.pdf").exists() or (src/"main.pdf").read_bytes()!=pdf.read_bytes()):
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
    ap.add_argument("--no-sync",action="store_true",help="write compiled PDFs only under build/")
    ap.add_argument("--figure-python",action="append",metavar="ID=PYTHON",default=[],
                    help="use a separate renderer for one entry, e.g. 001=/path/to/python")
    args = ap.parse_args()
    if args.redraw and not (args.papers or args.papers_only):
        ap.error("--redraw requires --papers or --papers-only")
    papers = args.papers or args.papers_only
    records = load((args.ids or None) if papers and not args.no_sync else ())
    renderers = {}
    for spec in args.figure_python:
        num, sep, exe = spec.partition("=")
        if not args.redraw or not sep or num not in records or not Path(exe).is_file():
            ap.error("--figure-python needs --redraw and ID=path/to/python")
        renderers[num] = str(Path(exe).resolve())
    order(records,[])
    index(records,args.update)
    if args.index_only:
        return
    report = []
    for n in order(records,args.ids):
        p,doc = records[n]
        start = time.monotonic()
        with tempfile.TemporaryDirectory() as name:
            temp = Path(name)
            if papers:
                typeset(p,temp,args.redraw,verify=args.papers,sync=not args.no_sync,
                        figure_python=renderers.get(n))
            else:
                shutil.copytree(p,temp/"entry",ignore=shutil.ignore_patterns("__pycache__",".git"))
                replay(p,doc,temp/"entry")
        seconds = round(time.monotonic()-start,2)
        print(n, seconds, "s", "TeX" if args.papers_only else doc["output"], flush=True)
        report.append(dict(id=n,seconds=seconds,arithmetic=not args.papers_only,
                           tex=papers, redraw=args.redraw))
    (BUILD/"report.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf8")
    hashes = []
    for n in report:
        p = records[n["id"]][0]
        for ext in ([".pdf",".zip"] if n["tex"] else []) + ([".log"] if n["arithmetic"] else []):
            f = BUILD/(p.name+ext)
            hashes.append(hashlib.sha256(f.read_bytes()).hexdigest()+"  "+f.name)
    if papers and len(report)==len(records):
        pack = BUILD/"reading-pack.zip"
        with zipfile.ZipFile(pack,"w",zipfile.ZIP_DEFLATED) as z:
            for src,_ in records.values():
                for ext in (".pdf",".zip"):
                    z.write(BUILD/(src.name+ext),src.name+ext)
            z.write(ROOT/"LICENSE","LICENSE")
        hashes.append(hashlib.sha256(pack.read_bytes()).hexdigest()+"  "+pack.name)
    (BUILD/"SHA256SUMS").write_text("\n".join(hashes)+"\n",encoding="ascii",newline="\n")


if __name__ == "__main__":
    main()
