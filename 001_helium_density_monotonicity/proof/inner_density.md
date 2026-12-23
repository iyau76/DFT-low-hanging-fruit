# 从氦到失去第二个电子的临界点，密度在哪些半径递减？

在无限核质量、无外场的非相对论双电子库仑原子中，若谱底有归一化基态，则其真实电子数密度满足

\[
 \boxed{\qquad -2Z n(R)\ < n'(R)<0 \qquad(R>0).\qquad}                 \tag{1}
\]

这包括氦、负氢离子与临界原子。这里用三维体密度，径向壳层上的电子数分布还要乘 \(4\pi R^2\)。外部排斥强度若取一般正数，可由坐标伸缩归入同一结论。核处下界由尖点取到。单调性问题的早期背景见 [Fournais、Hoffmann-Ostenhof 等，Oberwolfach Reports，第 53 页](https://ems.press/content/serial-article-files/45974#page=53)。

[角路径比较](path_comparison.md)给出下界，[严格性](strict_cusp.md)由角平均的内点比较得到。[纯解析估计](small_beta_and_exterior.md)给出 \(Z\ge2\) 时的上界，并把其余电荷的问题缩到 \(ZR<0.9\)。本页补这片内区。证明用整数多项式给连续算符域中的试探态做误差估计，正半径和电荷都不作点采样。23 段的右侧上界均小于 3，最大值小于 2.939517，见[对应区间](../kernels/inner_density/verified_n.json)、[临界末段](../kernels/inner_density/verified_o.json)与[独立核查](historical_inner_review.md)。核处误差估计使用修正后的两个导数范数之积。

## 如果密度第一次停止下降

以下按 \(Z\) 缩放两电子位置，比例常数 \(\beta=1/Z\)。记 \(r=|x|,\ s=|y|,\ d=|x-y|\)，
\[
 T=-\tfrac12(\Delta_x+\Delta_y),\quad V=1/d,\quad
 q_\beta=1/r+1/s-T-1/2-\beta V,\quad
 q_\beta\psi=I\psi .
\]
\(I=\sup\sigma(q_\beta)\ge0\) 是缩放后的电离能。缩放后振幅取实对称正基态的一个非零倍数，稍后在另一种内积下定标。写 \(m^2(r)=4\pi\int\psi(x,y)^2dy\)。所有试探态和误差在两粒子交换和同步旋转下不变。

设 \(u\le0.9\) 是 \(m'\) 的第一个零点。[球平均密度在原点的右正则性和尖点](https://arxiv.org/abs/math-ph/0603019)给出内邻域严格递减。也可直接由 (3) 中的球内梯度界和径向通量在充分小的正半径得到严格下降，详见下文。核外正则性保证可取第一个零点。令 \(P=\int_{r<u}\psi^2\)。将方程乘 \(\psi\) 在球内积分，在 \(u\) 处径向边界项消失。由 \(m^2\) 的递减性，球内 \(1/r\) 平均至少为 \(3/(2u)\)。[角路径比较](small_beta_and_exterior.md)还给出每个 \(x\) 上的条件平均
\[
 \langle V\rangle_x\le\langle1/s\rangle_x\le1 .
\]
这来自角度的反向排序、牛顿球壳定理和第二半径相对于裸氢样径向分布的非降似然比。故第一个零点必须满足
\[
 3\le\frac{u}{P}\int_{r<u}|\nabla_{x,y}\psi|^2+
            2u\{1/2+I+(\beta-1)_+\}.                                \tag{2}
\]
右侧只剩下局部动能和电离能。这样可以避开原点附近直接求密度导数带来的不均匀误差。

## 把试探态的误差转成球内动能界

令 \(\phi\) 为下面的单位 \(L^2\) 试探态。记 \(e=\psi-\phi\)，
\[
 X=\|e\|_2,\qquad G=\|\nabla_x e\|_2,\qquad H=\|T e\|_2.
\]
由对称性和傅里叶乘子，
\(\|\nabla_x\nabla_{x,y}e\|_2=\sqrt2 H,\ \|\Delta_xe\|_2\le\sqrt2 H\)。
任意固定 \(x\) 处的 \(\sqrt{4\pi}\|e(x,\cdot)\|_2\) 不超过
\(B=\sqrt{2\sqrt2 GH}\)。在 \(x\) 的动量空间用权 \(|p|^2(a^2+|p|^2)\) 的向量值 Cauchy 不等式，倒权积分含 \((2\pi)^{-3}\) 为 \(1/(4\pi a)\)。因此迹的平方乘 \(4\pi\) 至多为 \((a^2G^2+\|\Delta_xe\|^2)/a\)，在 \(a=\|\Delta_xe\|/G\) 取到该表达式的最小值，\(G=0\) 时 \(e=0\)。

用 \(M=\sqrt{4\pi}\|\phi(0,\cdot)\|_2-B>0\)。由 (1) 的下界，
\[
 P\ge M^2 u^3 J(u),\quad J(u)=\int_0^1 t^2e^{-2ut}dt .
\]
试探态的多项式检验（原项目 SLICE.md）给出对每个 \(0<r\le0.9\)
\[
 \int |\nabla_{x,y}\phi(x,y)|^2dy\le L^2\int\phi(x,y)^2dy,\qquad L=5/4 .
\]
对 \(e\) 和 \(\nabla_{x,y} e\) 分别用球内不等式 \(\|v\|_{r<u}\le (2u/\pi)\|\nabla_x v\|_2\)，可沿射线对 \(r v\) 用一端自由的 Poincaré 不等式证明。也可以直接用全局范数，取两者中更紧的一个。由三角不等式，(2) 中的动能项满足
\[
 \sqrt{\frac uP}\,\|\nabla_{x,y}\psi\|_{r<u}
 \le L\sqrt u+
 \frac{L\min\{2G/\pi,X/u,B\sqrt{u/3}\}
           +\sqrt2\min\{2H/\pi,G/u\}}{M\sqrt{J(u)}} .                  \tag{3}
\]
用 16 个等分闭区间，以每个区间左端控制 \(1/u\)（首段舍去该项），右端控制 \(\sqrt u\) 和 \(J\)。\(J\) 以 11 次 Taylor 多项式的积分从下控制。只需验证右侧的平方加上 (2) 的第二项严格小于 3。

为避免单侧导数在阈值上的正则性问题，也可保留 (2) 推导中的球面通量。对任意趋零的正半径，\(m^2\) 连续且有正下界，故 \(2u\langle1/r\rangle_{r<u}\to3\)。只要 (3) 给出的平方加势项在首段一致小于 3，径向通量必在充分小的球面上严格为负。这只用到 \(H^2_x(L^2_y)\) 的连续迹以及核外径向可微性。

## 临界点也可用的误差估计

设 \(i=\langle\phi,q_\beta\phi\rangle,\ p=I-i\ge0,\ R=(q_\beta-i)\phi,\ \epsilon=(-i)_+\)。用 \(j=i+\epsilon\) 保证 \(I\ge j\ge0\)。试探态在真实阈值上一般会有略微负的 \(i\)，不能用它充当正谱隙。取 \(W=m_*+kV,\ m_*\ge0,\ k>0\)，使
\[
 K=q_\beta-j+W
\]
至多有一个严格正方向。构造见下节。写
\[
 D=\langle\phi,W\phi\rangle,\quad
 \sigma=\|W^{-1/2}R\|,\quad
 \ell^2=\langle\phi,W^{-1}\phi\rangle-1/D .
\]
使用 \(D>\epsilon\)。若 \(u\perp W\phi\)，则
\[
 (q_\beta-j)[u]\le-\alpha\|u\|_W^2,\qquad
 \alpha=1-(\sigma+\epsilon\ell)^2/(D-\epsilon)>0.                    \tag{4}
\]
因为 \(K[\phi]=D-\epsilon\)，二阶行列式给
\(K[u]\le|\langle u,K\phi\rangle|^2/(D-\epsilon)\)，而
\(|\langle u,\phi\rangle|\le\ell\|u\|_W\) 来自减去 \(W\phi/D\)。用
\(\ell^2\le\bar d/(k+m_*\bar d)-1/D\)，其中 \(\bar d=\langle d\rangle_\phi\)，这是关于 \(d\) 的凹函数平均。故计算上 \(\ell\) 取 \(D\) 的上界，(4) 分母取其下界。

由 (4) 可定标使 \(\langle\psi,W\phi\rangle=D\)。记 \(\eta=\|e\|_W\)，用
\((q_\beta-j)[\psi]\ge0\) 得 \(\eta\le2(\sigma+\epsilon\ell)/\alpha\)。
令这一上界满足 \(\ell\eta<1\)。再由
\[
 p\langle\psi,\phi\rangle=\langle R,e\rangle,\qquad
 (q_\beta-j)e=(p-\epsilon)e+p\phi-R
\]
得到可迭代的
\[
 p\le\frac{\sigma\eta}{1-\ell\eta},\qquad
 \eta\le\frac{\sigma}{\alpha(1-\ell\eta)} .                          \tag{5}
\]
第二式用 (4)，舍去 \((p-\epsilon)X^2\) 后代入第一式即可。

当 \(m_*>0\)，有 \(X\le\eta/\sqrt{m_*}\)。阈值附近另用 \(w=\min\{\sqrt d,\sqrt N\}\) 乘 \(e\)。对 \(we\) 用同一个行列式和局部化公式，不要求它正交。写 \(d_2=\langle d^2\rangle_\phi,\ D_R=\|dR\|\)。由于
\[
 |\langle we,K\phi\rangle|
 \le\eta\left[\sqrt{k+2m_*\bar d+m_*^2d_2/k}
                        +(D_R+\epsilon\sqrt{d_2})/\sqrt k\right],
\]
而局部化代价不超过 \(\|e\|_V^2/4\)，令 \(N\to\infty\) 后得到
\[
 kX^2\le\eta^2\left[
 \frac{(\sqrt{k+2m_*\bar d+m_*^2d_2/k}
                 +(D_R+\epsilon\sqrt{d_2})/\sqrt k)^2}{D-\epsilon}
                 +\frac{1}{4k}\right]+(D_R+p\sqrt{d_2})X.            \tag{6}
\]
确切地说，投影项用 \(\|e\|_V\le\eta/\sqrt{k}\) 和 \(w^2\le d\)。体项用 \(p-\epsilon\ge0\)，其余两项按 \(L^2\) 估计。可先在零处光滑化 \(w\) 或由 Hardy 和链式法则取极限。只需 \(k\int w^2 e^2/d\) 的单调收敛。试探态以外没有预设任何距离矩。

最后 \(-(q_\beta-i)[e]\le(\sigma+p\ell)\eta\)，由 (5) 其上界可取 (5) 的 \(p\) 上界 \(\bar p\)。用氢样能量不等式
\(\langle 1/r+1/s\rangle_e\le 2 XG\) 和三维 Hardy 得
\[
 G\le X+\sqrt{(1/2-i)X^2+\bar p},\qquad
 H\le\|R\|+\bar p(1+X)+(1/2+|i|)X+
         \sqrt{8+4\beta^2+8(1-\beta)_+}\,G.                           \tag{7}
\]
这里 \(d\le r+s\) 控制势平方中的交叉项，\(\|e/d\|_2\le2G\) 用相对位移坐标，另两个奇点分别用单粒子 Hardy。式 (3) 中取这些范数的上界。

## 一个正方向从何而来

对 \(0\le\tau\le1\) 有 \(q_\tau=(1-\tau)q_0+\tau q_1\)。在裸氢样乘积 \(g=e^{-r-s}/\pi\) 的正交补上，\(q_0\le1/8,\ q_1\le0.012\)。第一个常数来自氢样能级。为得第二个常数，用 [Hill 的负氢离子定理](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.38.643)，\(q_1\) 仅有一个正谱值 \(I_1\)，单位本征态记为 \(v\)。[一份有理试探](../kernels/inner_density/trials/h0.json)给出能量 \(i_h>0\)、残差 \(\sigma_h\) 与对 \(g\) 的重叠平方 \(P_h\)。由谱定理和 Temple 界，
\[
 I_1\le i_h+\sigma_h^2/i_h,\quad
 |\langle g,v\rangle|\ge
 \sqrt{P_h(1-\sigma_h^2/i_h^2)}-\sqrt{1-P_h}\,\sigma_h/i_h .
\]
取负氢离子试探态平行和垂直 \(v\) 分解，或将 \(v\) 对试探态分解，即得第二式。代入 \(I_1(1-|\langle g,v\rangle|^2)<0.012\)，所以同一个正交补可同时控制两个端点。若 \(\beta\in[\beta_0,\beta_1]\)，选 \(\tau<\beta_0\) 得 \(k=\beta_0-\tau,\ m_*=\inf i-(1-\tau)/8-0.012\tau\)，用区间下端代替 \(\inf i\)，只保留 \(m_*\ge0\) 的选项。若 \(\beta_0>1\)，还可直接用 Hill，取 \(k=\beta_0-1,\ m_*=\max(0,\inf i)\)，不再要求固定正交补。各面板只需一组可行常数即可。

## 复算

从项目根目录运行

~~~powershell
& python -B -m dft.inner_density.grid
~~~

支持按组复算，例如在命令后加 `hko`。依赖 NumPy、SciPy、SymPy 和 python-flint。不要启用删除断言的运行模式。入口用每个已存的整数态从头检查全部不等式、端点和文件摘要。浮点数用于生成候选和显示进度。对最终判断有作用的计算使用有理数、大整数及开平方、立方根的有向有理包围。各组 JSON 用于显示，最终比较用舍入前的界。局部动能与插值细节（原项目 SLICE.md）另列。
