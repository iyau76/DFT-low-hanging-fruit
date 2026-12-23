# 已知函数的角积分与连续参数证书

[主证明](../README.md)的 (2)–(7) 只使用试探态的矩、谱残差和一个球面上的局部动能界。这里给出输入及计算细节。取周长坐标
\[
 a=(r+d-s)/2,\quad b=(s+d-r)/2,\quad c=(r+s-d)/2 .
\]
三者独立非负，\(r=a+c,\ s=b+c,\ d=a+b\)，体积元为 \(16\pi^2rsd\,da\,db\,dc\)。程序另记 \(J=rsd\)，与主证明中单变量积分 \(J(u)\) 区别。所有轴上的指数率 \(A,A,C\) 为正有理数，\(C\ge A\)。

## 整数见证与残差

令 \(x=Aa,\ y=Ab,\ z=Cc\)，输入整数态即
\[
 f=e^{-(x+y+z)/2}\sum_{i+j+k\le n} t_{ijk} L_i(x)L_j(y)L_k(z),\qquad
 t_{ijk}=t_{jik}.
\]
按总次数、\(i\)、\(j\) 升序，只存 \(i\ge j\)。在一组内省去共同尺度 \(16\pi^2/(A^2 C)\)，使用普通 Laguerre 正交关系。有理核算所用关系是
\[
 xL_i=(2i+1)L_i-iL_{i-1}-(i+1)L_{i+1},\qquad
 (\partial_x-1/2)L_i=-L_i/2-\sum_{j<i} L_j .
\]
乘 \(J\) 后的 \(q_0,V\) 只含多项式系数，见[算符模板](../kernels/threshold_upper/laguerre.py)和独立梯度推导（原项目 ../ritz_witness/REVIEW.md）。模板矩阵按所需长度扩到 \(n+3\)。投影到交换对称空间时对相等索引只算一次，对不等索引合并两个分量。在 [states.py](../kernels/inner_density/states.py) 中重新展开作用结果时把不等索引的整数先除以二。

把未归一化的质量记作 \(M\)，残差 \(R\) 为主证明中对单位态定义的残差。下文在积分中用未归一化的 \(P_R=J\sqrt M R\,e^{(x+y+z)/2}\)，并省略权重 \(e^{-x-y-z}\)。所需的三个上界分别来自积分

\[
 M\|R\|^2=\int P_R^2/J,\qquad
 M\|\sqrt d R\|^2=\int P_R^2/(rs),\qquad
 M\|d R\|^2=\int dP_R^2/(rs).
\]

1. 第一项复用 [plain](../kernels/critical_density/bounds.py)。依次沿三个坐标作差商，将 \(P_R=xP_1+yP_2+zP_3\)。余常数逐次检查为零。用三角不等式以及 \(x^2/J\le A^2/s\le A^2\sqrt{AC}/(2\sqrt{yz})\)，第二项交换 \(x,y\)，第三项用 \(z^2/J\le C^2/d\le C^2 A/(2\sqrt{xy})\)。半幂权经广义 Laguerre 正交积分，\(\pi<355/113\)。
2. 第二项复用 [thirds.norm](../kernels/threshold_upper/thirds.py)，由 \(rs\ge9(abc/4)^{2/3}\) 改成乘积权。两条不等式 \(a+c\ge3(a^2c/4)^{1/3}\) 与 \(b+c\ge3(b^2c/4)^{1/3}\) 的乘积即为所需。
3. 第三项用 \(d/(rs)\le1/r+1/s\le\sqrt{AC}(1/\sqrt{xz}+1/\sqrt{yz})/2\)，由对称性只需作一次半幂积分。

## 逐半径界

记 \(R_f=\partial_r f,\ S_f=\partial_s f,\ D_f=\partial_d f\)，三个距离在求导时独立。为检查 \(L=5/4\)，计算
\[
 Q=e^{A(a+b)+Cc}\left[
 J\{L^2 f^2-R_f^2-S_f^2-2D_f^2\}
 -s(r^2+d^2-s^2)R_f D_f-r(s^2+d^2-r^2)S_f D_f\right] .
\]
两交叉项来自三角形余弦，故括号内是 \(J(L^2 f^2-|\nabla_{x,y}f|^2)\)。[slice.py](../kernels/inner_density/slice.py) 将 \(b\) 的 0、1、2 次幂用 Laguerre 三对角矩阵积分。只需完全展开 \(a,c\)，每个乘积保留相同的正整数公因子。得到 \(\bar Q(a,c)=\int Q e^{-Ab}db\)，常数项为零，另有
\[
 r^2+d^2-s^2=2[ar+(a-c)b],\qquad
 s^2+d^2-r^2=2[b^2+rb-ac].
\]

固定 \(r>0\) 后令 \(a=rt,\ c=r(1-t)\)。乘正因子后的待证量是
\[
 r^{-1}\int_0^1 \bar Q(rt,r(1-t))e^{(C-A)rt}dt .
\]
每个单项 \(v a^i c^j\) 与指数展开第 \(k\) 项的积分为
\[
 v\,\frac{(C-A)^k}{k!}\,\frac{(i+k)!j!}{(i+j+k+1)!}\,r^{i+j+k-1}.
\]
保留至 \(k=28\)。只对负系数加第 29 项除以 \(1-0.9(C-A)/30\) 的尾下界，由逐项比值得到。结果是一元有理多项式 \(P\)，无需在原点除零。令 \(n=\deg P\)，检查 \((1+u)^n P(0.9u/(1+u))\) 的每一项严格为正。相应 Bernstein 系数除以 \(P(0)\) 的最小值写在结果的 `slice` 中。其值常为 1，这是首项已经给出最小系数。

## 整个电荷区间

在一段上写 \(\beta=\beta_0+t(\beta_1-\beta_0),\ 0\le t\le1\)，把两端的实试探振幅正比例缩放到几乎相同的范数，记作 \(f_0,f_1\)。取 \(f=(1-t)f_0+t f_1,\ \phi=f/\|f\|\)。上述逐半径界在 \(f_0,f_1\) 及极化项 \(Q(f_0+f_1)-Q(f_0)-Q(f_1)\) 上分别验证。代码对缩放前的两态取极化，正比例缩放保持符号。

任意与参数无关的二次型在 \(f\) 上的 Bernstein 系数正是端点值和双线性混合值。质量的三个系数均正。对 \(V,d,d^2\)、核接触和 \(q_\beta\)，将分母质量升到相同次数，成对的系数比的最小和最大值包住规范化后的量。\(q_\beta\) 项是三次。相同方式可包住 \(i=\langle\phi,q_\beta\phi\rangle\) 与端点连线 \(i_c\) 的差绝对值。

最后注意
\[
 (q_\beta-i_c)f=(1-t)(q_{\beta_0}-i_0)f_0+
 t(q_{\beta_1}-i_1)f_1+
 t(1-t)(\Delta\beta V+\Delta i)(f_1-f_0).
\]
对 \(S=1,\sqrt d,d\) 分别取乘上 \(S\) 的范数。前两项用端点范数的最大值。末项去掉 \(t(1-t)\) 改乘 \(1/4\)。对 \(S=1\) 用 \(\|V g\|\le 2\sqrt{\langle g,Tg\rangle}\) 和三角不等式，另两个平方范数直接用 \(V,1,d,d^2\) 矩。三项合并除以 \(\|f\|\) 的下界，最后加 \(|i-i_c|\cdot\|S\phi\|\)。因此所有估计对闭区间统一有效，允许不同区间的试探函数在接缝处不同。

[panels.py](../kernels/inner_density/panels.py) 实现这些运算。最右试探点 1.097661 已略超真实临界排斥，只在谱底存在归一化基态的部分使用主定理。\(\beta_c<1.097661\) 用 [100 次见证的下界](../../006_critical_charge/trial.json)即可（还须按 [整数残差法](../kernels/threshold_upper/thirds.py) 验证下界）。在外区 \(\beta\ge1.097\) 时直接用 \(I\ge0,\ \beta\ge1.097\)，等效于沿用[外区验证](../kernels/exterior.py)中 \(\beta=1.097\) 的末端比较函数。
