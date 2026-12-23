# DFT-low-hanging-fruit

在构建下一代密度泛函与电子结构方法的过程中，我们不断撞见一类特殊的基础问题：它们往往只需一句话就能把物理图景问清楚——例如“氦原子的电子云会不会在离核更远的地方反而变浓？”“固定两颗氢原子的重叠总密度，远距色散力究竟还剩不能被密度锁死的多少自由度？”“被广泛使用的交换关联近似在连续轨道空间里是否真的存在能量下界？”——有的作为物理直觉被默认使用了几十年，有的作为公开猜想尘封在文献角落。

之所以称它们为“低垂的果实（Low-Hanging Fruit）”，是因为一旦看清背后的几何对称性或变分病灶，再配合现代计算机严格区间算术封住有限区间上的分析死角，这些曾经卡在繁琐估计里的命题便可以被干净、成批地摘下。它们有的直接构成密度泛函的精确数学约束与诊断标尺，有的则是旅途中顺手解开的库仑多体小品。在 AI 能够批量解决数学开放问题的当下，通过 AI 解决物理、化学中的问题，不仅具备数学的形而上意义，更具备现实性意义。

本仓库以“一题一目录”的方式收录这些独立成果。每一道题目都遵循统一的交付契约：
- **人类可读的数学物理短文**（`main.tex` / `main.pdf`）：交代问题渊源、核心阻碍、辅助构造的物理动机与完整证明脉络；
- **独立可复算的核验脚本**（`certify.py`）：在隔离环境中对有限区间界、代数恒等式或有限场基准数据进行确定性复算；
- **诚实的证据边界审计**（`AUDIT.md`）：逐条划清纯解析推导、外部文献定理前提与程序核验的实际覆盖范围。

[001 英文样章](001_helium_density_monotonicity/main.pdf) · [中文导读与插图](001_helium_density_monotonicity/) · [写作与审读标准](WRITING.md) · [候选问题](notes/questions.md) · [位置熵推论](notes/位置熵.md)

## 研究目录

<!-- index:start -->
| 编号 | 题名 | 证据类型 | 程序复算范围 |
|---|---|---|---|
| [001](001_helium_density_monotonicity/claim.json) | [双电子库仑原子全空间电子密度严格单调性与广义 Kato 尖点不等式](001_helium_density_monotonicity/) | 解析证明与区间界 | 23 个内区面板与 22,200 个外区格 · [审计](001_helium_density_monotonicity/AUDIT.md) |
| [002](002_hydrogen_dispersion/claim.json) | [固定重叠氢原子密度之和下伦敦色散系数的双侧界](002_hydrogen_dispersion/) | 双侧界 | C₆ 谱界及 24、32、64 bohr 的定密度界 · [审计](002_hydrogen_dispersion/AUDIT.md) |
| [003](003_adiabatic_concavity/claim.json) | [定密度库仑绝热连接在有限区间上的严格强凹定理](003_adiabatic_concavity/) | 解析证明 | 四构型消项、梯度代价和显式常数 · [审计](003_adiabatic_concavity/AUDIT.md) |
| [004](004_helium_dimer_response/claim.json) | [氦二聚体中与偶极响应正交的局域极化模式及其全组态相互作用计算](004_helium_dimer_response/) | 有限场数据复算 | He₂ · 5.6 bohr · aug-cc-pVDZ，保留 98.57%–98.59% · [审计](004_helium_dimer_response/AUDIT.md) |
| [005](005_disjoint_spin_curvature/claim.json) | [空间分离的零净磁矩自旋扰动之间的严格正关联混合曲率](005_disjoint_spin_curvature/) | 弱耦合反例 | 二阶系数、格点尾项与弱耦合余项 · [审计](005_disjoint_spin_curvature/AUDIT.md) |
| [006](006_critical_charge/claim.json) | [双电子库仑原子临界核电荷的双侧界与临界态排斥能下界](006_critical_charge/) | 加权残差界 | 100 次试探态、临界电荷与排斥期望 · [审计](006_critical_charge/AUDIT.md) |
| [007](007_exponential_mixtures/claim.json) | [类氦原子基态密度的正权指数混合表示障碍与五点判据](007_exponential_mixtures/) | 表示不可能性 | 核处矩恒等式、能隙和五点判据首项 · [审计](007_exponential_mixtures/AUDIT.md) |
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

安装含 pdfLaTeX、BibTeX、AMS、booktabs、microtype、hyperref 和 Latin Modern 的 TeX Live 后运行

~~~sh
python tools/check.py --papers
~~~

程序在临时目录内复算各项，编译英文稿，再从每个源码 ZIP 独立重编译。输出的 PDF、源码包、日志、校验和、机器可读总表位于 `build/`。若只需编译，使用 `--papers-only`。源码包包含 main.tex、references.bib 和 main.bbl。有 figures/ 的条目还会打包插图、绘图程序和所需数据，通过重编后同步更新条目内的 main.pdf。001 的包内另含临界态证书和验证程序。用 `python tools/check.py 001 --papers-only --redraw` 可在相同绘图环境下对比解包重绘的文件。

001 样章署名 ChatGPT，其他条目暂未署名。公开前应由人类作者确认论证、署名、AI 协作说明、补充材料和授权。各条的文献范围与尚未解决的问题见 AUDIT.md。当前[保留权利](LICENSE)。

## 添加一题

按现有三位编号目录添加 README.md、claim.json、certify.py、AUDIT.md、main.tex 和 references.bib。参考[字段说明](CONTRIBUTING.md)。用 `python tools/check.py --update --index-only` 写回目录，再执行全仓检查。GitHub Actions 会独立生成总表并检查与本页是否一致。
