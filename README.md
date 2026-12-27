<div align="center">

# DFT-low-hanging-fruit

**库仑多体体系与密度泛函理论中的严格数学物理短篇集**  
*Rigorous Bounds, Exact Constraints, and Structural Counterexamples in Coulomb Systems & Density Functional Theory*

[![Verify Notes](https://github.com/iyau76/DFT-low-hanging-fruit/actions/workflows/check.yml/badge.svg)](https://github.com/iyau76/DFT-low-hanging-fruit/actions/workflows/check.yml)
![Entries](https://img.shields.io/badge/Certified_Notes-001--012-145B83)
![Verification](https://img.shields.io/badge/Arithmetic-Exact_Rationals_%26_Arb_Intervals-2E6F40)
![Typesetting](https://img.shields.io/badge/Manuscripts-pdfLaTeX-374151)
[![License](https://img.shields.io/badge/License-Apache--2.0_%2F_CC_BY_4.0-5C4B8B)](LICENSE)

[**问题缘起与时代坐标**](#问题缘起与时代坐标) · [**研究目录总表**](#研究目录) · [**三条物理主线与图景**](#三条物理主线与图景) · [**三层证据契约**](#三层证据契约) · [**一键独立复算**](#一键独立复算与编译)

</div>

---

## 问题缘起与时代坐标

在研发下一代交换关联泛函与第一性原理电子结构方法的过程中，我们反复撞见一类根基性的物理问题。它们的物理图像往往用一句话就能问透：

- **双电子与多电子原子的电子云体密度，会不会在离核更远的某个球壳外突然回升？**（[`001`](001_helium_density_monotonicity/) 解决悬置近半世纪的双电子猜想；[`008`](008_hydrogenic_shell_monotonicity/) 与 [`009`](009_lithium_density_monotonicity/) 将其推进至任意主壳层填充氢样原子、固定电子数大 $Z$ 相互作用原子与中性锂全空间严格单调性）
- **把两颗氢原子的重叠总电荷密度彻底锁死，电子对还能不能在不触动单粒子密度的前提下协同涨落出 $-C_6/R^6$ 的伦敦色散力？**（[`002`](002_hydrogen_dispersion/)）
- **不假定外势可表示性与基态非简并，Levy–Lieb 定密度绝热连接曲线在有限耦合区间上是否一定以严格为正的二次曲率向下弯曲？**（[`003`](003_adiabatic_concavity/)）
- **满壳层玻尔原子的精确交换能大电子数展开，究竟有没有 $N^{2/3}\ln N$ 项，Airy 转折层如何生出 $N^{7/9}, N^{5/9}$ 分数幂？单电子加权移除法又能把库仑原子的超额电子数压到多紧，它的普适几何障碍在哪里？**（[`010`](010_bohr_atom_exchange_asymptotics/)、[`011`](011_excess_charge_weighted_obstruction/)）
- **即便支付 100% Fock 精确交换，半局域关联泛函在空间分离自旋涨落上漏掉了什么？仅靠均匀外场响应、有限粒子数基准（$N\le N_0$）与有限组周期密度，又能否唯一辨识非均匀响应核或大 $Z$ 原子交换渐近项？**（[`004`](004_helium_dimer_response/)、[`005`](005_disjoint_spin_curvature/)、[`012`](012_finite_benchmark_nonidentifiability/)）

这些问题中，有的作为公开猜想在数学物理文献里尘封了数十年，有的作为“理所当然”的物理直觉被默认使用了两代人，有的则直接切中当代传统与机器学习泛函的隐性病灶。一旦找准背后的几何对称性（如虚时间 Feynman–Kac 路径球面反射、Hill 单束缚态加权投影、四构型球壳概率重配、对数半径 Robin 振子与双 Yukawa 核电荷计数），再以精确有理数与严格区间球算术（Arb ball arithmetic）封死有限参数域上的分析死角，这批长期卡在繁琐估计里的“低垂果实”便可以被干净、成批地摘下。

我们正处在一个学术生产关系剧烈重构的节点。当人工智能大幅压低了分析估计、大基组试探构造与形式化验算的门槛，单纯证明一个孤立猜想的稀缺性正在迅速消解。但当物理、化学与材料领域的具体矛盾涌入严格数学，定理本身便不再止步于形而上的智识竞技——每一条精确不等式、渐近包络与结构性反例，都可以直接转化为新一代电子结构理论的**精确数学约束、变分适定性判据与响应可辨识性标尺**，进而重塑我们对真实物质世界的计算能力。

基于这一认识，本仓库中全部十二篇英文手稿、推导程序与配图均保留 **`ChatGPT`** 署名。人工智能凝聚的是人类过往数百年科学文献与集体智慧的结晶；将人类在真实科研攻关中提出的问题意识，与机器可复算、可审计的严格推理合订公开，本身就是这一时代最诚实的档案形式。

---

## 研究目录

<!-- index:start -->
| 编号 | 题名与中文导读 | 英文论文 | 证据类型 | 程序复算范围 |
|---|---|---|---|---|
| [001](001_helium_density_monotonicity/claim.json) | [双电子库仑原子全空间电子密度严格单调性与广义 Kato 尖点不等式](001_helium_density_monotonicity/) | [PDF](001_helium_density_monotonicity/main.pdf) | 解析证明与区间界 | 23 个内区面板与 22,200 个外区格 · [审计](001_helium_density_monotonicity/AUDIT.md) |
| [002](002_hydrogen_dispersion/claim.json) | [固定重叠氢原子密度之和下伦敦色散系数的双侧界](002_hydrogen_dispersion/) | [PDF](002_hydrogen_dispersion/main.pdf) | 双侧界 | C₆ 谱界及 24、32、64 bohr 的定密度界 · [审计](002_hydrogen_dispersion/AUDIT.md) |
| [003](003_adiabatic_concavity/claim.json) | [定密度库仑绝热连接在有限区间上的严格强凹定理](003_adiabatic_concavity/) | [PDF](003_adiabatic_concavity/main.pdf) | 解析证明 | 四构型消项、梯度代价和显式常数 · [审计](003_adiabatic_concavity/AUDIT.md) |
| [004](004_helium_dimer_response/claim.json) | [氦二聚体中与偶极响应正交的局域极化模式及其全组态相互作用计算](004_helium_dimer_response/) | [PDF](004_helium_dimer_response/main.pdf) | 有限场数据复算 | He₂ · 5.6 bohr · aug-cc-pVDZ，保留 98.57%–98.59% · [审计](004_helium_dimer_response/AUDIT.md) |
| [005](005_disjoint_spin_curvature/claim.json) | [空间分离的零净磁矩自旋扰动之间的严格正关联混合曲率](005_disjoint_spin_curvature/) | [PDF](005_disjoint_spin_curvature/main.pdf) | 弱耦合反例 | 二阶系数、格点尾项与弱耦合余项 · [审计](005_disjoint_spin_curvature/AUDIT.md) |
| [006](006_critical_charge/claim.json) | [双电子库仑原子临界核电荷的双侧界与临界态排斥能下界](006_critical_charge/) | [PDF](006_critical_charge/main.pdf) | 加权残差界 | 100 次试探态、临界电荷与排斥期望 · [审计](006_critical_charge/AUDIT.md) |
| [007](007_exponential_mixtures/claim.json) | [类氦原子基态密度的正权指数混合表示障碍与五点判据](007_exponential_mixtures/) | [PDF](007_exponential_mixtures/main.pdf) | 表示不可能性 | 核处矩、能隙、五点判据及氦试探态的区间验算 · [审计](007_exponential_mixtures/AUDIT.md) |
| [008](008_hydrogenic_shell_monotonicity/claim.json) | [任意主壳层填充下氢样体密度的严格单调性与多电子原子大核电荷定理](008_hydrogenic_shell_monotonicity/) | [PDF](008_hydrogenic_shell_monotonicity/main.pdf) | 解析证明与区间界 | 闭壳望远镜恒等式、n<=10 Bernstein 证书、8<=n<=511 ODE 区间包围、波核谱投影与外转折点比较 · [审计](008_hydrogenic_shell_monotonicity/AUDIT.md) |
| [009](009_lithium_density_monotonicity/claim.json) | [中性锂三维基态电子密度的全空间严格单调性](009_lithium_density_monotonicity/) | [PDF](009_lithium_density_monotonicity/main.pdf) | 解析证明与区间界 | Li+ Hylleraas Temple 界、Li 三电子 ECG 上界、外区 98,600 段整数 Riccati 垒、H^-1 残差及 165 段球面通量桥 · [审计](009_lithium_density_monotonicity/AUDIT.md) |
| [010](010_bohr_atom_exchange_asymptotics/claim.json) | [闭壳层玻尔原子精确交换能的解析大电子数展开与次主导对数项判定](010_bohr_atom_exchange_asymptotics/) | [PDF](010_bohr_atom_exchange_asymptotics/main.pdf) | 解析证明与区间界 | 465 对壳层三路有理恒等式、符号对数留数、全阶热核递推及 Airy/Scott 20 位 Arb 球算术界 · [审计](010_bohr_atom_exchange_asymptotics/AUDIT.md) |
| [011](011_excess_charge_weighted_obstruction/claim.json) | [库仑原子超额电子数上界、单电子加权移除法的普适障碍与锂附近连续核电荷束缚窗口](011_excess_charge_weighted_obstruction/) | [PDF](011_excess_charge_weighted_obstruction/main.pdf) | 解析证明与区间界 | 160 位 Arb 精确几何与偶极正定、整数径向 Neumann 谱指数、五组二元 Bernstein 证书及 150 项四电子 ECG 整数区间复核 · [审计](011_excess_charge_weighted_obstruction/AUDIT.md) |
| [012](012_finite_benchmark_nonidentifiability/claim.json) | [有限粒子数与周期基准下大核电荷原子交换渐近项的不可辨识性](012_finite_benchmark_nonidentifiability/) | [PDF](012_finite_benchmark_nonidentifiability/main.pdf) | 解析证明与符号区间核验 | 精确三维 Yukawa 核归一化与傅里叶乘子、均匀气不变量 N_UEG=8/3、缩放与有限质量截断、160 位 Arb 慢变周期 O(delta^4) 展开及 Scott 核质量发散 · [审计](012_finite_benchmark_nonidentifiability/AUDIT.md) |
<!-- index:end -->

> **延伸阅读与后续靶点**：[电子排斥对双电子位置熵与全部分位半径的单向推动](notes/位置熵.md) · [候选后续问题清单](notes/questions.md) · [数学物理证明写作与审读标准](WRITING.md)

---

## 三条物理主线与图景

十二项工作并非零散拼盘，它们沿着密度泛函理论从**原子基态几何与电离边界**、**定密度多体关联与大核电荷渐近**到**非局域外场响应与泛函不可辨识性**的三级台阶次第展开。

### Ⅰ. 库仑原子基态的实空间几何、壳层单调性与电离极限（`001` · `006` · `007` · `008` · `009` · `011`）

对三维任意核电荷 $Z \ge Z_c$（直至零电离能临界束缚态）的双电子库仑原子基态，[**`001`**](001_helium_density_monotonicity/main.pdf) 完整证明了实空间球平均体密度 $n(r)$ 在全空间 $(0, \infty)$ 上严格满足双侧对数斜率不等式：

$$-2Z\,n(r) < n'(r) < 0 \qquad (\forall\, r > 0), \qquad n'(0^+) = -2Z\,n(0).$$

左端下界通过反向虚时间 Feynman–Kac 梯子图的球面超平面反射与径向单调似然比（MLR）耦合纯解析导出，表明电子间库仑排斥在任意正半径处都把电子云向外推得比裸氢样指数衰减 $e^{-2Zr}$ 更缓；右端单调递减则联合内区球通量平衡与外区 Riccati 微分比较完成闭环。其中近电离阈值（$Z \downarrow Z_c$）处谱隙闭合带来的分析奇性，由 [**`006`**](006_critical_charge/main.pdf) 利用 Hill 负氢离子单束缚态定理与排斥势 $1/d$ 加权投影单独攻克——同一 100 阶整数系数试探态同时锁死临界核电荷 $0.911028210655250 < Z_c < 0.911028224078377$ 与普通 $L^2$ 归一化临界态排斥期望 $B > 0.245036691319253$。[**`007`**](007_exponential_mixtures/main.pdf) 进一步追问：既然双电子基态密度处处正、光滑单调递减且近核对数凸，它能否表示为正权重指数衰减之和 $\int_0^\infty e^{-tr}\,d\mu(t)$（Bernstein 完全单调函数）？结合精确三阶核尖点导数定理与电离能下界，我们证明对一切 $Z \ge 3/2$ 的精确类氦基态该表示严格不可能成立，并给出无需数值求导的五点实空间采样判据。

向多电子壳层推进时，[**`008`**](008_hydrogenic_shell_monotonicity/main.pdf) 证明了任意主壳层 $n \ge 1$、任意部分填充的氢样基态球平均体密度全空间严格递减（联立闭壳望远镜恒等式、$n\le 10$ Bernstein 证书、$8\le n\le 511$ 径向 ODE 区间包围、波核谱投影与外转折点比较），并将其延拓至任意固定 $N$、充分大 $Z$ 的精确相互作用原子——同时证明双电子核尖点左界 $n'(r) > -2Zn(r)$ 在 $3\le N\le 9$ 即告失效。[**`009`**](009_lithium_density_monotonicity/main.pdf) 进一步在中性锂（$N=Z=3$）上攻克壳层拐肩与三电子关联：在外部三电子氦谱下界前提下，联立核尖点、$165$ 段球面通量桥与离子能隙屏蔽的 $98{,}600$ 段整数 Riccati 垒，将中性锂三维体密度的严格递减性封闭到全部正半径。与 `006` 互为对偶，[**`011`**](011_excess_charge_weighted_obstruction/main.pdf) 固定核电荷研究最大严格束缚电子数 $N_c(Z)$：精确解出 $1 < s \le 3.1$ 的加权库仑排斥常数 $\beta_s$ 并证 $s=5$ 球对称破缺，构造出同时满足**全部**单电子位置加权移除不等式且 $N/Z \to 1.024022\ldots > 1$ 的反对称纯态障碍，进而给出覆盖全体实数 $Z \ge 4$ 的显式有限核电荷上界（在元素周期表上全面收紧 HPS 简式）以及锂附近连续核电荷 $Z \in [2.98705, 3)$ 上 $N_c(Z)\ge 4 > Z+1$ 的严格束缚窗口。

<p align="center">
  <img src="001_helium_density_monotonicity/figures/slopes.svg" alt="双电子库仑基态无量纲对数斜率与证明分区" width="88%">
</p>

### Ⅱ. 定密度电子关联与大电子数精确交换渐近（`002` · `003` · `010`）

在 Kohn–Sham 与广义 Kohn–Sham 框架中，普适泛函 $F^\lambda[\rho] = \inf_{\Psi \mapsto \rho} \langle \Psi | \hat{T} + \lambda \hat{V}_{ee} | \Psi \rangle$ 将单粒子边缘密度严格锁死。[**`002`**](002_hydrogen_dispersion/main.pdf) 证明：哪怕把总密度精确冻结为相距 $R$ 的两颗基态氢原子密度之和 $n_R = \rho_A + \rho_B$（保留真实指数重叠尾并允许同侧双占据离子扇区涨落），受限搜索泛函 $F[n_R] - T_s[n_R]$ 在有限核间距 $R \in \{24, 32, 64\}\ \text{bohr}$ 下仍被严格限制在显式 $-C_6/R^6$ 双侧区间内，且 $R \to \infty$ 时精确收敛至氢原子伦敦色散系数 $C_6 \in [6.4990267053300167, 6.4990267055613290]$。[**`003`**](003_adiabatic_concavity/main.pdf) 则将“不改动单粒子密度而重配电子对联合概率”的思想推广至一般 $N \ge 2$ 电子三维密度：利用四构型球壳局部交换与费米反对称乘子，在不假设外势可表示性（$v$-representability）或基态非简并的条件下，证明任意紧耦合区间 $[-\Lambda, \Lambda]$ 上的定密度绝热连接满足一致二次强凹不等式（曲率模量 $\mu(\rho, \Lambda) > 0$），从根源上排除了绝热连接出现仿射平段的可能。[**`010`**](010_bohr_atom_exchange_asymptotics/main.pdf) 转向大电子数渐近基准——满壳层玻尔原子：通过三维库仑投影算符的精确微分解，将非局域 Fock 交换能严格坍缩为仅依赖径向密度导数的单积分 $E_x = -\frac{\pi^2}{2}\int_0^\infty r^5 [n'(r)]^2\,dr$，由此解析导出 $B_o = 1/(3\pi^2)$、20 位 Arb 认证线性常数 $C_o = 0.05428779815740743315\ \text{Ha}$、由 Airy 转折层产生的 $N^{7/9}, N^{5/9}$ 分数幂项与精确 $N^{1/3}\ln N$ 系数，并建立全阶 $N^{\alpha/3}\ln N$ 选择定则（严格排除 $N^{2/3}\ln N$ 项）。

<p align="center">
  <img src="002_hydrogen_dispersion/figures/dipole_mechanism.svg" alt="固定边缘密度下的偶极关联涨落机制" width="88%">
</p>

### Ⅲ. 非局域关联下界、响应零空间与有限基准不可辨识性（`004` · `005` · `012`）

第三条主线直接面向新一代传统与机器学习泛函的架构诊断。[**`005`**](005_disjoint_spin_curvature/main.pdf) 在三维连续周期盒中构造了两片空间支撑严格分离、各自净磁矩为零的光滑自旋密度扰动：任何有限阶半局域关联泛函（包括依赖裸动能密度 $\tau_\sigma$ 及其有限阶空间导数的 meta-GGA 关联项）在这两个不相交区域之间的混合二阶变分曲率恒为零；然而在完整扣除无相互作用动能 $T_s$ 与 100% Fock 精确交换后，精确泛函在有限弱耦合区间 $0 < \lambda \le 10^{-9}$ 内仍保有严格为正的纯关联混合曲率（二阶系数落在 $(0.0197, 0.0253)$），从数学上证明了“100% 精确交换 + 任意有限阶半局域关联”依然存在不可消除的非局域自旋关联盲区。[**`004`**](004_helium_dimer_response/main.pdf) 揭示了神经泛函训练中的**高维响应零空间**：在 $R = 5.6\ \text{bohr}$ 的 $\mathrm{He}_2$ 全组态相互作用（FCI / `aug-cc-pVDZ`）精确基准中，用均匀外电场完全抵消局域壳层探测势诱导的净偶极矩后，所得偶极正交组合场对一切均匀外场响应完全“隐身”，却依然保留了原始局域偏置 **$98.58\%$** 的自响应能量曲率。[**`012`**](012_finite_benchmark_nonidentifiability/main.pdf) 进一步将“基准不可辨识性”推向极限：利用双密度标度 Yukawa 卷积与标度不变电荷计数器 $\mathcal{N}[n]$，严格构造出满足平移、旋转、均匀坐标缩放、Lieb–Oxford 界 $1\le F\le 1.804$ 及慢变周期 $O(\delta^4)$ 展开的非局域交换泛函族——对**任意**有限粒子数上限 $N_0$、**任意**有限组光滑正周期密度与**任意**目标系数 $(\eta, C_0)\in(0,\infty)\times\mathbb{R}$，都存在在所有质量 $\le N_0$ 的密度（涵盖整个元素周期表及其全部变分导数）及各周期密度一致邻域上与 PBEsol **完全恒等**、却在相互作用大 $Z$ 中性原子上取到任意指定 $Z\ln Z$ 与 $Z$ 渐近项的泛函。

<p align="center">
  <img src="004_helium_dimer_response/figures/density.svg" alt="氦二聚体中与均匀场偶极响应完全正交的壳层极化模式" width="88%">
</p>

---

## 三层证据契约

为了彻底杜绝“数值拟合冒充数学定理”或“脚本跑通掩盖连续分析缺口”，本仓库采用严格的**一题一目录**自包含规范（详见 [`CONTRIBUTING.md`](CONTRIBUTING.md)）：

```text
00X_<problem_slug>/
├── main.tex & main.pdf      # 英文数学物理短文：问题渊源、朴素路线失效处、辅助构造动机与完整证明
├── references.bib           # 精确到页码/定理号的原始文献书目（零 BibTeX / LaTeX 警告编译）
├── README.md                # 中文导读：核心物理图像、关键公式脉络与独立复现指令
├── claim.json               # 机器可读命题契约：精确结论、前提假设、前置依赖与算术核验边界
├── certify.py               # 隔离环境确定性核验程序：纯整数、有理数或向外舍入球算术（禁止浮点混入判据）
├── figures/make_figures.py  # 可重现矢量制图脚本：从同一套认证数据生成 PDF / SVG / PNG 图版
└── AUDIT.md                 # 独立证据边界审计：逐条剥离解析推导、外部谱定理前提、程序覆盖范围与未决边界
```

每道题目的证据被严格切分为各司其职的三层：
1. **连续泛函与谱分析层（`main.tex`）**：负责算符自伴域、Sobolev 正则性、极限交换、对称反射与外部经典谱定理（如 Hill 定理、临界态存在性定理）的逻辑衔接；
2. **精确算术证书层（`certify.py`）**：负责有限维矩阵二次型、高阶多项式残差、格点截断余项与区间覆盖的精确有理数或区间球算术核验，成功时输出与 `claim.json` 严格匹配的 `CERTIFIED: ...` 签名；
3. **诚实边界审计层（`AUDIT.md`）**：明确记录已知近似先例、单位制换算细节以及当前定理**不曾声称**的外推范围（例如有限基组 FCI 基准与连续完备基极限的界限）。全部条目当前均以传统解析证明配合严格计算机算术呈现（`formalized: false`），未附加 Lean 4 形式化声明。

---

## 一键独立复算与编译

### 1. 复算算术证书

推荐使用 **Python 3.12**。克隆仓库后在根目录安装锁定依赖并运行全仓检查器：

```sh
python -m pip install -r requirements.txt
python tools/check.py
```

- **单题快速核验**：运行 `python tools/check.py 006` 或 `python tools/check.py 004`（指定 `001` 时会自动按依赖图先行核验 `006`；`001` 默认最多并行 4 进程，可通过环境变量 `CERT_JOBS=1` 切换为单核串行）。
- **单目录隔离运行**：进入任意条目目录执行 `python -I -B certify.py`。其中 [`004`](004_helium_dimer_response/) 除默认从归档密度矩阵进行有理数复算外，还提供从核坐标重头求解 $23{,}409$ 维 FCI 问题的两条独立路径——[有限场差分求解 `reproduce_fci.py`](004_helium_dimer_response/reproduce_fci.py) 与 [零场共轭梯度线性响应 `zero_field.py`](004_helium_dimer_response/zero_field.py)（需额外安装 `pyscf==2.15.0`）。

### 2. 从零重编全部英文论文与源码包

在装有 TeX Live（含 `pdflatex`、`bibtex`、AMS 宏包、`booktabs`、`microtype`、`hyperref` 与 `lmodern`）的环境中运行：

```sh
python tools/check.py --papers
```

检查器会为每一篇论文构建独立的自包含源码压缩包（`build/00X_*.zip`），随后在**全新空白临时目录**中解包、重跑 `certify.py` 算术认证、执行多轮 `pdflatex`/`bibtex` 编译，并严格拦截任何未定义引用、BibTeX 警告或 `Overfull` / `Underfull` 版面坏盒（仅检查排版而不重跑算术可使用 `--papers-only`；附加 `--redraw` 可进一步删除包内原图并从 `figures/make_figures.py` 检验重绘可移植性）。

### 3. 生成附中文总目录的单册合订本

当十二篇独立 `main.pdf` 就绪后，在装有 `pymupdf>=1.28` 与 `xelatex`（含 `ctex` 及 Fandol 中文字体）的环境中执行：

```sh
python tools/collection.py
```

即可在 `build/Coulomb-notes.pdf` 生成带双页中文导读目录、跨篇内部超链接重映射、书签树以及“点击页码一键返回总目录”的完整合订本（共 113 页）。

---

## 贡献规范与开源许可

- **新增条目**：按三位编号目录规范提交 `README.md`、`claim.json`、`certify.py`、`AUDIT.md`、`main.tex`、`references.bib` 与 `figures/make_figures.py`，运行 `python tools/check.py --update --index-only` 自动同步本页总表后通过全仓检查（详见 [`CONTRIBUTING.md`](CONTRIBUTING.md) 与 [`WRITING.md`](WRITING.md)）。每次推送均由 [GitHub Actions](.github/workflows/check.yml) 在干净的 Ubuntu 24.04 容器中全量重放算术核验与 TeX 编译。
- **许可协议**：本仓库采用双协议开源（详见 [`LICENSE`](LICENSE)）——所有验证代码、构建工具与数据结构遵循 **Apache License 2.0**；所有数学物理手稿（TeX / PDF）、导读文档与科学图表遵循 **CC BY 4.0**（Creative Commons Attribution 4.0 International）。
