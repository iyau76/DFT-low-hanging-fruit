# 低垂果实 · 电子结构中的数学问题

氦原子的电子云会不会在离核更远的地方反而变浓？两片总磁矩都为零的薄层会不会彼此影响？这里收集的是能用一句话问清，回答起来需要认真检查物理假设的问题。每篇短文都附有可复算部分和审计记录。

第一次来可以从 [007 的五点判据](007_exponential_mixtures/PROOF.md)读起。如果关心密度泛函的训练标签，建议看 [004 的氦二聚体](004_helium_dimer_response/)。[候选问题](notes/questions.md)和[位置熵推论](notes/位置熵.md)另列，未单独计入证书数量。

## 研究目录

<!-- index:start -->
| 编号 | 问题 | 证据类型 | 程序复算范围 |
|---|---|---|---|
| [001](001_helium_density_monotonicity/claim.json) | [电子密度从核到远处一直下降吗？](001_helium_density_monotonicity/) | 解析证明与区间界 | 23 个内区面板与 22,200 个外区格 · [审计](001_helium_density_monotonicity/AUDIT.md) |
| [002](002_hydrogen_dispersion/claim.json) | [固定两个氢原子的密度，还有色散吗？](002_hydrogen_dispersion/) | 双侧界 | C₆ 谱界及 24、32、64 bohr 的定密度界 · [审计](002_hydrogen_dispersion/AUDIT.md) |
| [003](003_adiabatic_concavity/claim.json) | [保持密度时，排斥能下降得有多快？](003_adiabatic_concavity/) | 解析证明 | 四构型消项、梯度代价和显式常数 · [审计](003_adiabatic_concavity/AUDIT.md) |
| [004](004_helium_dimer_response/claim.json) | [偶极几乎不变，电子云还会重排吗？](004_helium_dimer_response/) | 有限场数据复算 | He₂ · 5.6 bohr · aug-cc-pVDZ，保留 98.57%–98.59% · [审计](004_helium_dimer_response/AUDIT.md) |
| [005](005_disjoint_spin_curvature/claim.json) | [两片零净磁化的薄层会相互影响吗？](005_disjoint_spin_curvature/) | 弱耦合反例 | 二阶系数、格点尾项与弱耦合余项 · [审计](005_disjoint_spin_curvature/AUDIT.md) |
| [006](006_critical_charge/claim.json) | [核电荷降到多少会失去第二个电子？](006_critical_charge/) | 加权残差界 | 100 次试探态、临界电荷与排斥期望 · [审计](006_critical_charge/AUDIT.md) |
| [007](007_exponential_mixtures/claim.json) | [无穷多条正指数曲线能叠成氦吗？](007_exponential_mixtures/) | 表示不可能性 | 核处矩恒等式、能隙和五点判据首项 · [审计](007_exponential_mixtures/AUDIT.md) |
<!-- index:end -->

## 如何核验

推荐 Python 3.12。在仓库根目录运行下列命令。依赖表对应本地已测版本。

~~~sh
python -m pip install -r requirements.txt
python tools/check.py
~~~

只复算一项可用 `python tools/check.py 004`。选择 001 会先复算其依赖的 006。进入某个编号目录运行 `python -I -B certify.py` 则只检查该目录，外部输入须按审计说明另核。001 默认最多用四个进程，设置环境变量 `CERT_JOBS=1` 可串行运行。

每条末行的 **CERTIFIED** 限于该行指定的有限运算。数学短文负责从有限检查到物理结论的推导。尤其是 004，程序从存档的有限场数据重算比值，原始量子化学求解误差仍需单独评估。[可选的 PySCF 脚本](004_helium_dimer_response/reproduce_fci.py)能从核坐标重做计算。全仓当前均未经 Lean 形式化。

## 阅读英文稿

安装含 pdfLaTeX、BibTeX、AMS 与 booktabs 的 TeX Live 后运行

~~~sh
python tools/check.py --papers
~~~

程序在临时目录内复算各项，编译英文稿，再从每个源码 ZIP 独立重编译。输出的 PDF、源码包、日志、校验和、机器可读总表位于 `build/`。若只需编译，使用 `--papers-only`。源码包包含 main.tex、references.bib 和 main.bbl，核验程序、原始数据及详细补证另随仓库提供。

这些是供审读的无署名研究稿。公开前应由人类作者确认论证、署名、AI 协作说明、补充材料和授权。各条的文献范围与尚未解决的问题见 AUDIT.md。当前[保留权利](LICENSE)。

## 添加一题

按现有三位编号目录添加 README.md、claim.json、certify.py、AUDIT.md、main.tex 和 references.bib。参考[字段说明](CONTRIBUTING.md)。用 `python tools/check.py --update --index-only` 写回目录，再执行全仓检查。GitHub Actions 会独立生成总表并检查与本页是否一致。
