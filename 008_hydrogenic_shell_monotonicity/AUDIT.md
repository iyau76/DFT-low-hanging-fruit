# 证据与反例

## 原始文献核对

- Weinstein、Politzer 与 Srebrenik（1975，*Theor. Chim. Acta* **38**, 159–163）率先讨论原子电荷体密度单调性与壳层结构的关系；Hoffmann-Ostenhof 与 Hoffmann-Ostenhof（1977，*Phys. Rev. A* **16**, 1782–1785）建立远区径向微分不等式；Maria Hoffmann-Ostenhof（2004，Oberwolfach Reports 53/2004）将库仑原子密度单调性正式记为公开问题。
- Fournais、Hoffmann-Ostenhof、Hoffmann-Ostenhof 与 Sørensen（2008，*Math. Z.* **259**, 123–130，`doi:10.1007/s00209-007-0215-3`）证明多电子原子球平均体密度在全空间严格为正，用于远区凸性论证中排除零点。
- Friesecke 与 Goddard（2009，*Multiscale Model. Simul.* **7**, 1876–1897，`doi:10.1137/080736648`，Theorem 3.1 与 Table 2）给出第二主壳层 $3 \le N \le 10$ 在 $Z \to \infty$ 时的精确退化微扰极限占据：$N=3$ 为 $S=1, P=0$；$N=4,5,6$ 为 $S = 2/(1+c_N^2)$ 且 $|c_N| < 1/4$；$N=7,\dots,10$ 为 $S=2, P=N-4$。该文献仅用于推导 $3 \le N \le 9$ 的核尖点左界失效（$45S > 17P$）与 $3 \le N \le 10$ 的双壳峰数目；主定理（任意主壳层填充单调性）本身完全不依赖任何组态混合系数。

## 分步审查

- **闭壳望远镜恒等式与单 $s$ 轨道化归**：对固定主量子数 $j$，径向升降算符相消给出 $\sum_{\ell=0}^{j-1}(2\ell+1)R_{j\ell}R_{j\ell}' = -R_{j0}^2$，该恒等式在 `certify.py` 阶段 1 中对 $1 \le n \le 10$ 以精确有理多项式逐系数核验，一般 $n$ 见正文解析证明。$A$ 与 $3B$ 的微分恒等式由单粒子方程 $u'' + Qu = 0$ 及无穷远指数衰减唯一确定。
- **任意填充强不等式**：放缩 $T \le U$ 在每个半径点独立将所有局部上升通道填满、下降通道清空，因而自动覆盖任意简并纯态或混态，且在 $x \ge 2n^2$ 上因所有 $xR_{n\ell}$ 均为正凸衰减解而自动有 $R_{n\ell}' < 0$，无需额外比较。
- **波核局部谱投影（$\Lambda \ge 5.3$）**：整函数下界 $M(\sqrt{E}) \le \mathbf{1}_{E<1}$ 同时覆盖负能谱（纯虚 $p$）与正能谱（实 $p$）；$P = -\partial_z^2 + V(z)$ 在 $( -b, \infty)$ 上以 Dirichlet 实现，半轴 Hardy 不等式保证二次型域为 $H^1_0$；由于紧支集傅里叶核支撑于 $[-2R, 2R]$ 且 $R = m\pi < b$，有限传播速度保证对角元仅依赖距原点不超过 $R$ 的光滑区段，即使波前抵达左端点反射信号也来不及返回原点。
- **外转折点区（$0 < \Lambda < 5.3$）**：$y(0) = 1$ 处的初斜率通过向左积分 Riccati 方程 $dq/d(-u) = c - q^2$ 的保序性严格包围在 $(0.726, 0.730)$ 内；在 $\dot{y} > 0$ 段，高角动量轨道通过 Wronskian 恒等式 $(f'u_n - fu_n')' = \ell(\ell+1)fu_n/x^2$ 推出 $f'/f \le u_n'/u_n$，因而单调递减自动传递至全部 $\ell$。
- **相互作用极限的量词边界**：大 $Z$ 传递利用缩放哈密顿量 $H_\beta$（$\beta = 1/Z$）的基态在 $H^2$ 中的紧性、核边分布球积分与 Hardy 估计给出 $[0, L]$ 上密度与一阶导数一致收敛，并在 $[L, \infty)$ 上由 $v'' \ge 2(I_\beta - 1/x)v$（$L = 2n^2 + 1$）与密度正性排除远区反弹。该论证不提供有效 $Z_0(N)$ 显式数值，也不覆盖 $N = Z \to \infty$（中性原子大 $Z$ 极限）。

## 算术与图

- `certify.py` 全程使用 Python `fractions.Fraction` 与 `python-flint` 0.9.0 向外舍入 Arb 球算术，禁止以浮点采样决定符号，断言关闭（`-O`）时主动报错退出。
- `figures/make_figures.py` 绘制的两张双面板矢量图（`second_shell` 与 `all_shell_envelope`）以确定性元数据输出 PDF / SVG / PNG；其中图 1 展示 $N=3,4,9$ 在 $Z\to\infty$ 的解析氢样曲线，图 2 左板展示 $n=16$ 的精确拉盖尔函数计算曲线，右板直接绘制 `certify.py` 阶段 4 认证的 12 段波核下界与外层包络上界。
