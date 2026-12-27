# 证据与反例

## 原始文献与外部输入核对

- **唯一外部谱界输入**：Shelley、Yang 与 Tartakovsky，*Sharp Ionization Bounds for Helium and Lithium*（Hexagon Math 预印本 `2611.00325v1`，2026，Sections 5–6）给出的三电子费米库仑算符下界 $T - 2V + W \ge -2.903724674\,\mathrm{Ha}$。该结论是独立的计算机辅助证明（含氦负离子无束缚定理），本仓库未重跑其原始证书，主定理的严格性显式以此下界为前提。
- **高斯试探参数来源与授权**：`li_certificates.json` 中的三电子 $\mathrm{Li}$ 显式相关高斯指数初值源自 Shelley、Tartakovsky 与 Yang 的补充数据（Zenodo `doi:10.5281/zenodo.24130570`，v0.2.1，按 CC BY 4.0 授权），舍去第四颗电子并在三电子哈密顿量下重优化后取整保存；证明不假设浮点优化的精度，所有能量上界均由 `certify.py` 从整数系数重新在 220 位 Arb 球算术中严格计算。
- **基础谱定理引用**：原子球平均体密度全空间严格为正引自 Fournais、Hoffmann-Ostenhof、Hoffmann-Ostenhof 与 Sørensen（2008，*Math. Z.* **259**, 123–130，`doi:10.1007/s00209-007-0215-3`）；外区径向比较框架引自 Hoffmann-Ostenhof 与 Hoffmann-Ostenhof（1977，*Phys. Rev. A* **16**, 1782–1785）；$\mathrm{Li}^+$ 能量下界使用经典 Temple 不等式（1928）。

## 分步审查与边界说明

- **归档九维高斯积分包的证据边界**：`li_certificates.json`（SHA-256 `924e92c6827e14868cc5c36d6ff75bf69f32ced6b7b7e43acf0bee6823534030`）包含两部分数据：
  1. **直接由 `certify.py` 从整数系数从零算出的部分**：$\mathrm{Li}^+$ 8 阶 Hylleraas 试探态的精确有理/220 位 Arb 能量、Temple 下界、残差与加权 IMS 二阶矩半径；$\mathrm{Li}$ 三电子相关高斯的 220 位 Arb Rayleigh 商上界；外区 $[2.14, 12]\,a_0$ 全部 98,600 段纯整数 Riccati 比较垒；$2p$ 源项与氢样 $1s^2 2p_0$ 的精确重叠及 9 项高斯核芯近似误差；
  2. **由独立 C++ 扩展精度球算术程序预计算并归档的部分**（`heat_S`、`heat_P`、`core_cert`、`radial_header`/`radial_rows`）：在 x86-64 Linux GCC（`-std=c++17 -O3 -fno-fast-math -ffp-contract=off`，IEC 60559 80 位扩展精度球算术，中心 $2^{-62}$ 相对舍入预算、半径乘 $1+2^{-56}$ 且每步加 $10^{-4500}$ 下溢余量，配合 23 位精度的 Arb 预制 Taylor 表）下从整数表 `s900.txt`、`p_solve.txt`、`b9.txt` 生成；`certify.py` 随后用 225 位 Arb 球算术独立核验全部 Poisson 求和热核尾项、对数梯形求积复带解析误差、内球 $[0, 0.03]\,a_0$ 能量下界与 $[0.03, 2.14]\,a_0$ 全部 165 段自适应球面通量下界（最小余量 $0.0008288 > 0.0005$）。
- **单调性与双壳峰并不矛盾**：本定理证明的是三维体密度 $\rho'(r) < 0$，它完全允许径向分布 $4\pi r^2 \rho(r)$ 存在 K/L 双壳层峰。
- **CCSD 曲线仅作直观对照**：`figures/li_slope.csv` 中的 CCSD/cc-pCVTZ 对数斜率仅用于图 2a 与严格上界做视觉对照，未进入任何证明步骤或不等式判据。
- **未涵盖的边界**：本条目仅证明中性锂 $Z = 3$；连续核电荷 $Z = 2 + q$（$q \downarrow 0$ 弱束缚极限）会出现体密度非单调的一谷一峰反例，而中性铍（$Z = 4$）中间区间的无条件闭合仍为开放问题。
