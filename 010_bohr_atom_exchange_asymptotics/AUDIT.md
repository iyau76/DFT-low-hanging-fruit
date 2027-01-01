# 证据与反例

## 原始文献与外部归档关系

- **问题来源与先例**：Argaman、Redd、Cancio 与 Burke（2022，*Phys. Rev. Lett.* **129**, 153001，`doi:10.1103/PhysRevLett.129.153001`）及其补充材料数值拟合了闭壳层玻尔原子的交换能展开，提出 $\bar{B}_o = \frac{7}{27\pi^2}$、$B_o^{\mathrm{LDA}} = -\frac{2}{27\pi^2}$ 与 $B_o = \frac{1}{3\pi^2}$，并由 Crisostomo 等（2023，*Lett. Math. Phys.* **113**, 42）与 Redd 等（2024，*J. Chem. Phys.* **160**, 044101）进一步系统讨论高阶 $N^{\alpha/3}\ln N$ 项问题。
- **OpenRSI 对应归档**：本条目的完整多篇分析证明与全量验证档案已单独作为公开题解提交并获 OpenRSI Physics Commons 正式录用（`PC-11182`，Issue `#10162`，`accepted` / `AI-checked`）。本目录将其核心定理、符号留数推导与 20 位 Arb 球算术证书提炼为符合本仓库三层契约的自包含短篇。
- **基础恒等式来源**：三维库仑闭壳投影核闭式表达源自 Deryuzhkova、Levin 与 Yakovlev（2006，`arXiv:physics/0608245`），核芯无界氢样密度与闭合壳层 Kato 推广见 March（1986，*Phys. Rev. A* **33**, 88–89）及 Heilmann 与 Lieb（1995，*Phys. Rev. A* **52**, 3628–3643）；边缘电子气背景见 Kohn 与 Mattsson（1998，*Phys. Rev. Lett.* **81**, 3487–3490）。

## 分步审查与证据边界

- **精确有理恒等式层**：`certify.py` 阶段 1 在 `flint.fmpq` 精确有理数中独立比对三套公式——Wronskian 双积分（`shells.pair`）、单密度径向导数积分（`radial_pair.via_density`）与 Jacobi 谱积分（`jacobi_exchange.via_jacobi`）——在全部 465 对有序壳层（$1 \le m \le n \le 30$）上零误差全等，并在全部 104 个满壳层上核验对角完整椭圆积分闭式公式。
- **符号与全阶形式展开层**：`certify.py` 阶段 2–3 在 SymPy 精确有理环中提取全部主导与次主导对数留数（$a_X = 7/9$、$a_L = -2/9$、$b_X = -677/5600$、$b_L = 248/2835$），并独立通过直接离对角热核多项式递推检验 Bernoulli 矩闭式公式至 $h^{12}$，确认核极点在任意阶均被相消（无 $\ln^2 N$ 项），从而证明总能量中的形式对数项 $N^{\alpha/3}\ln N$ 仅可能出现在奇数阶 $\alpha = 3-2j$（其中 $\alpha=3$ 与 $\alpha=1$ 已显式证非零，$\alpha\le -1$ 阶是否非零未作证明）。
- **20 位 Arb 球算术层**：`certify.py` 阶段 4 在两套独立参数与重叠二进网格（$R = 24{,}576$ 与 $R = 32{,}768$，256 位工作精度）上调用 `edge_cert.evaluate` 与 `core_cert.enclose`，对所有 Hurwitz zeta 展开、Hankel 尾项和复积分面板给出向外舍入球包围，严格判定 $A_1 < 0 < A_2$ 并锁死 $\bar{C}_o$、$C_o^{\mathrm{LDA}}$、$C_o$ 至 20 位有效数字。
- **物理边界提醒**：玻尔原子关闭了电子间排斥与 Thomas–Fermi 屏蔽；在真实相互作用中性原子中，屏蔽改变了主导超越 LDA 交换对数系数（由玻尔原子的 $-\frac{1}{3\pi^2}Z\ln Z$ 降至 $-\frac{17}{108\pi^2}Z\ln Z$），因此不能把玻尔原子系数直接当作中性真实原子的系数使用。
