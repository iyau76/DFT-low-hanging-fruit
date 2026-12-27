"""Assemble the twelve standalone PDF papers with a Chinese contents section.

Requires PyMuPDF 1.28 and XeLaTeX with ctex and Fandol. The individual
papers require neither this script nor XeLaTeX.
"""
from pathlib import Path
import json
import subprocess
import tempfile
import pymupdf as pdf

ROOT = Path(__file__).resolve().parents[1]
BUILD = ROOT / "build"
TITLE = "库仑电子体系的密度、关联与响应"
COVER_PAGES = 2
NOTES = {
    "001": r"电子排斥使电荷向外转移，体密度仍随半径严格递减。\\核上的尖点还限定了所有正半径处密度对数斜率的下界。",
    "002": r"保留两团氢原子电子云的重叠尾，固定它们的总密度。\\电子对仍可改变相对位置。把动能代价计入后，能量降低的首项为 $C_6/R^6$。",
    "003": r"增大电子排斥的强度，同时固定电子密度，排斥期望下降得有多快？\\在四个构型间转移概率，可以给每个有限耦合区间找出严格为正的下降速率下界。",
    "004": r"用均匀场抵消氦二聚体在非均匀偏置下的诱导偶极，电子云仍会重排。\\在指定核间距和基组下，组合场保留了原偏置约 $98.58\%$ 的自响应。",
    "005": r"两片自旋扰动互不接触，各自的净磁矩为零。半局域关联项的混合曲率为零。\\在一个弱耦合周期模型中，扣除精确交换后，关联能的混合曲率仍严格为正。",
    "006": r"在第二个电子的电离阈值处，谱隙闭合，通常的误差估计失效。\\按电子间距加权后，同一试探态可同时给出临界核电荷的上界和下界。",
    "007": r"严格递减的电子密度也可能无法用正权指数和逐点逼近。\\把核附近的四个密度值与远处一点合起来，就能检验这种表示必须满足的条件。",
    "008": r"任意有限电子数与任意主壳层填充下，氢样球平均体密度全空间严格递减。\\延拓至固定电子数的大核电荷相互作用原子，同时证双电子尖点左界在 $3\le N\le 9$ 失效。",
    "009": r"在外部三电子氦谱下界前提下，联立核尖点、球面通量桥与离子能隙屏蔽 Riccati 垒。\\将中性锂基态三维体密度的严格单调递减性完整封闭到全部正半径。",
    "010": r"满壳层玻尔原子的精确交换能化归为单密度径向导数积分，无需双点展开。\\给出 20 位线性常数、Airy 分数幂 $N^{7/9},N^{5/9}$ 项与全阶 $N^{\alpha/3}\ln N$ 选择定则。",
    "011": r"给出 $1<s\le 3.1$ 精确加权排斥常数，并证单电子加权移除法有 $N/Z\to 1.024022\ldots$ 普适障碍。\\进而给出全体实数 $Z\ge 4$ 的显式有限核电荷上界与锂附近连续核电荷的四电子束缚窗口。",
    "012": r"双 Yukawa 卷积构造出在一切 $N\le N_0$ 及周期邻域与 PBEsol 恒等的缩放不变有界泛函。\\其大核电荷相互作用原子的 $Z\ln Z$ 与 $Z$ 项系数仍可任意指定，说明有限基准无法辨识渐近项。",
}
PREAMBLE = r"""
\documentclass[UTF8,a4paper,fontset=fandol,zihao=-4]{ctexart}
\usepackage[margin=22mm,top=20mm,bottom=16mm]{geometry}
\usepackage{amsmath,xcolor,fontspec}
\setmainfont{lmroman10-regular.otf}
\setsansfont{lmsans10-regular.otf}[BoldFont=lmsans10-bold.otf]
\definecolor{ink}{HTML}{14283C}
\definecolor{rule}{HTML}{ABC2D1}
\definecolor{blue}{HTML}{145B83}
\pagestyle{empty}\setlength{\parindent}{0pt}
\newcommand{\note}[4]{%
  {\color{rule}\hrule height .45pt}\vspace{7.5pt}%
  \noindent\makebox[32pt][l]{\color{blue}\sffamily\bfseries\large #1}%
  \parbox[t]{\dimexpr\linewidth-66pt}{\raggedright\sffamily\bfseries\fontsize{11.5}{14.8}\selectfont #2}\hfill
  \makebox[28pt][r]{\color{blue}\sffamily\bfseries #3}\par
  \vspace{3pt}\noindent\hspace*{32pt}\begin{minipage}[t]{\dimexpr\linewidth-53pt}
  \fontsize{10.2}{15.0}\selectfont #4\end{minipage}\par\vspace{6.5pt}}
\begin{document}
\color{ink}
{\color{blue}\sffamily\bfseries MATHEMATICAL PHYSICS\hfill ChatGPT}\par
\vspace{8pt}
{\sffamily\bfseries\fontsize{23}{29}\selectfont @TITLE@}\par
\vspace{5pt}
{\large Density, correlation, excess charge, and response in Coulomb systems}\par
\vspace{13pt}
{\sffamily\bfseries\color{blue} 目\quad 录\hfill 合订页码}\par\vspace{6pt}
"""
ENDING = r"""
{\color{rule}\hrule height .45pt}
\vspace{9pt}
{\small 选取题名可跳至相应论文。各篇保留独立页码，点击页脚的页码可返回目录。}
\end{document}
"""


def make_cover(records, folder):
    tex = PREAMBLE.replace("@TITLE@", TITLE)
    for idx, (num, title, start, _) in enumerate(records):
        if idx == 6:
            tex += r"\newpage" + "\n"
            tex += r"{\sffamily\bfseries\color{blue} 目\quad 录（续）\hfill 合订页码}\par\vspace{6pt}" + "\n"
        tex += r"\note{%s}{%s}{%d}{%s}" % (num, title, start + 1, NOTES[num]) + "\n"
    (folder / "contents.tex").write_text(tex + ENDING, encoding="utf8")
    proc = subprocess.run(
        ["xelatex", "-no-shell-escape", "-halt-on-error", "-interaction=nonstopmode", "contents.tex"],
        cwd=folder, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
    )
    log = proc.stdout.decode("utf8", "replace")
    if proc.returncode or any(s in log for s in ("Overfull", "Missing character", "Underfull")):
        raise RuntimeError(log[-1800:])
    cover = pdf.open(folder / "contents.pdf")
    if len(cover) != COVER_PAGES:
        raise ValueError(f"Expected {COVER_PAGES} contents pages, got {len(cover)}")
    return cover


def jump(page, rect, number, to=None):
    page.insert_link(dict(kind=pdf.LINK_GOTO, page=number,
                          to=to if to is not None else pdf.Point(0, 0), **{"from": rect}))


def assemble():
    BUILD.mkdir(exist_ok=True)
    records, start = [], COVER_PAGES
    for num in NOTES:
        src, = ROOT.glob(num + "_*")
        title = json.loads((src / "claim.json").read_text(encoding="utf8"))["title"]
        paper = pdf.open(src / "main.pdf")
        records.append((num, title, start, paper))
        start += len(paper)
    out = pdf.open()
    with tempfile.TemporaryDirectory() as temp:
        cover = make_cover(records, Path(temp))
        out.insert_pdf(cover)
        cover.close()
    toc = [[1, "目录", 1]]
    expected = 0
    for num, title, start, paper in records:
        out.insert_pdf(paper, links=False)
        toc.append([1, num + "  " + title, start + 1])
        for level, label, index in paper.get_toc():
            if index > 0:
                toc.append([level + 1, label, start + index])
        for orig in paper:
            page = out[start + orig.number]
            for link in orig.get_links():
                if link["kind"] in (pdf.LINK_NAMED, pdf.LINK_GOTO) and 0 <= link.get("page", -1) < len(paper):
                    jump(page, link["from"], start + link["page"], link.get("to"))
                elif link["kind"] == pdf.LINK_URI:
                    page.insert_link({k: link[k] for k in ("from", "kind", "uri")})
                else:
                    raise ValueError((num, orig.number, link))
                expected += 1
            w, h = page.rect.width, page.rect.height
            jump(page, pdf.Rect(w / 2 - 18, h - 55, w / 2 + 18, h - 12), 0)
            expected += 1
        found = None
        for pno in range(COVER_PAGES):
            hits = [rect for rect in out[pno].search_for(num) if rect.x0 < 95]
            if hits:
                found = (out[pno], hits[0])
                break
        if found is None:
            raise ValueError(f"Contents label missing for {num}")
        page, label = found
        jump(page, pdf.Rect(label.x0 - 3, label.y0 - 4, page.rect.width - 54, label.y0 + 59), start)
        expected += 1
    out.set_toc(toc, collapse=1)
    out.set_metadata({"title": TITLE, "author": "ChatGPT", "subject": "Electronic structure theory"})
    path = BUILD / "Coulomb-notes.pdf"
    out.save(path, garbage=3, deflate=True)
    out.close()
    with pdf.open(path) as result:
        links = [link for page in result for link in page.get_links()]
        if len(links) != expected or any(not 0 <= a.get("page", -1) < len(result)
                                         for a in links if a["kind"] != pdf.LINK_URI):
            raise ValueError("Missing or broken destination")
        cover_links = [link["page"] for pno in range(COVER_PAGES) for link in result[pno].get_links()]
        if cover_links != [r[2] for r in records]:
            raise ValueError("Contents and section starts disagree")
        for _, _, start, paper in records:
            for orig in paper:
                merged = result[start + orig.number]
                old, new = orig.get_links(), merged.get_links()
                if len(new) != len(old) + 1 or merged.get_text() != orig.get_text():
                    raise ValueError("Page or reference lost in merging")
                back = new[-1]
                if back.get("page") != 0 or not any(
                    word[4] == str(orig.number + 1) and pdf.Rect(word[:4]).intersects(back["from"])
                    for word in merged.get_text("words")
                ):
                    raise ValueError("Return link misses the printed page number")
                for before, after in zip(old, new[:-1]):
                    if before["kind"] == pdf.LINK_URI:
                        if before["uri"] != after.get("uri"):
                            raise ValueError("External link altered")
                    elif start + before["page"] != after.get("page"):
                        raise ValueError("Cross-reference moved during merging")
        print(len(result), "pages,", len(links), "links,", len(result.get_toc()), "bookmarks")


if __name__ == "__main__":
    assemble()
