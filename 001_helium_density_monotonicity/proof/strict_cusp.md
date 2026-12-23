# 全空间的严格下界与角扇区

[路径比较](path_comparison.md)先给出每个角扇区的非降关系。单调函数即便实解析，也可能在孤立点有零导数。这里利用库仑方程排除零导数，得到

\[
 \boxed{\quad n'(r)>-2Z n(r)\quad (0<r<\infty,\ \lambda>0).\quad}
\]

只假定归一化正谱底态存在，故包括阈值。以下同时给出无需假定指数衰减的原点等式证明。

## 角平均的径向导数不可能在内点消失

记 \(r=|x|,s=|y|,\ u=-\hat x\cdot\hat y,\ V=(r^2+s^2+2rsu)^{-1/2}\)，\(F=e^{Z(r+s)}\Psi\)，\(\delta=E+Z^2\)。在 \(r>s>0\) 上无任何共点，椭圆正则性给出全部所需导数，含角平均在内。令
\[
 {\cal D}=\tfrac12(\partial_{rr}+\partial_{ss})+
 (1/r-Z)\partial_r+(1/s-Z)\partial_s,\quad
 A(r,s)=\int_{-1}^1 F\,du .
\]
角向拉普拉斯积分为零，氢样变换后的方程为
\[
 {\cal D} A=\lambda\int_{-1}^1 VF\,du-\delta A.
\]
[路径比较的角帽结论](path_comparison.md)给
\(G(v)=\int_v^1 F_r\,du\ge0\)，特别是 \(A_r=G(-1)\ge0\)。
若 \(A_r\) 在此开集某点取零，则在那里 \({\cal D}A_r\ge0\)。对上式微分，
\[
 {\cal D} A_r=(r^{-2}-\delta)A_r+
 \lambda\int_{-1}^1 (V_r F+V F_r)\,du .
\]
此时 \(\int V F_r=V(-1)A_r+\int V_u G\le0\)。又因 \(r>s\)，\(V_r=-(r+su)V^3<0\)，与 \({\cal D}A_r\ge0\) 矛盾。故 \(A_r>0\)。再由 \(F_u\ge0\) 得
\[
 \tfrac12\partial_r\int F^2\,du
      =F(-1) A_r+\int F_u G>0 .
\]
在任意 \(r_0>0\) 处，只需在固定区间 \(s\in[r_0/4,r_0/2]\) 积分并在 \(r=r_0\) 求导，已给 \(e^{2Zr}n(r)\) 严格正的导数贡献。其余 \(s\) 的积分按路径比较非降。因此右差商下极限严格为正。密度在核外可微也可直接由 \(H^2\) 推出，避开原点的紧环上 \(r\mapsto\Psi(r\omega,y)\) 属于一维 \(H^2_r(L^2_{\omega,y})\)，从而为 \(C^1\)。

## 加强到任一非退化角帽

定义 \(B(r,s,v)=\int_v^1 F(r,s,u)du\)。对 \(r,s>0,\ -1<v<1\) 有
\[
 \left({\cal D}+\kappa(1-v^2)\partial_{vv}\right)B
     =\lambda\int_v^1 VF\,du-\delta B,\qquad
 \kappa=(r^{-2}+s^{-2})/2 .
\]
这里 \(r=s\) 也不触及共点，因为排除了 \(u=-1\)。记左侧算符为 \({\cal L}\)。若 \(B_r=G(v)\) 在内点等于零，则
\[
 0\le {\cal L} B_r=(r^{-2}-\delta)B_r+
    r^{-3}(1-v^2)B_{vv}+
    \lambda\int_v^1(V_rF+V F_r)du.
\]
由 \(B_{vv}=-F_u\le0\) 和上节的分部积分，右侧至多是 \(\lambda\int_v^1 V_r F\)。当 \(r\ge s\) 时这严格为负。当 \(r<s\) 时牛顿球壳定理给 \(\int_{-1}^1 V_r\,du=0\)。\(V_r\) 仅在 \(-r/s\) 从正变负，故去掉任意左端非空子区间后余下的积分严格为负，乘正的非降 \(F\) 仍严格为负。矛盾。这样 \(B_r>0\)，同理 \(B_s>0\)。在整个球且 \(r<s\) 时也有 \(A_r>0\)，此时 \(\int_{-1}^1 V_rF\le0\) 由同一变号论证得到。若 \(A_r=0\)，分部积分中的 \(\int V_u G\) 已由上述结果严格为负。

## 核点的右导数

为涵盖临界点，仅用 \(H^2\)、角排序和弱方程。记 \(m(r)^2=4\pi\int\Psi(x,y)^2dy\)，\(m(0)>0\)。在半径 \(R\) 的球上，
\[
 R^2 m(R)m'(R)=
 \int_{|x|<R}\big[|\nabla_{x,y}\Psi|^2+
     2(-Z/r-Z/s+\lambda V-E)\Psi^2\big]dx\,dy.
\]
写 \(v=\nabla_{x,y}\Psi\in H^1\)。对光滑紧支 \(v_j\to v\)，
\(\|v-v_j\|_{r<R}\le (2R/\pi)\|\nabla_x(v-v_j)\|_2\)，且
\(\|v_j\|_{r<R}=O_j(R^{3/2})\)。先令 \(R\to0\)，再令 \(j\to\infty\)，可知动能项是 \(o(R^2)\)。球内 \(1/s,V\) 两项均为 \(O(R^3)\)，因为对每个 \(x\)，[条件均值](small_beta_and_exterior.md)至多为 \(Z\)。由连续迹，核吸引项为 \(-Z m(0)^2R^2+o(R^2)\)。因此 \(m'(R)\to-Zm(0)\)，即 \(n'(0+)=-2Z n(0)\)。此段沿用[核内审查](historical_inner_review.md)提出的局部估计。
