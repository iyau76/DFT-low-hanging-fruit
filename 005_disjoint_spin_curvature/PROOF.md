# 两块互不接触的磁化仍有相关曲率

三维周期库仑盒中只有两个电子。零场基态是单重态，Kohn–Sham 参考由一个常数轨道双占据。取两段完全分隔的薄片，各自净磁化均为零。固定总密度，在两段同时引入很小的磁化，扣除完整精确交换后得到严格为正的相关混合曲率。任意有限阶、二次可微的半局域自旋能对这两个方向的混合曲率都为零。此处保留了薄片之外全部可变形方向，使用的是连续空间的完整逆响应。

## 周期库仑模型

用无量纲坐标 \(x,y\in\mathbb T^3=(\mathbb R/2\pi\mathbb Z)^3\)，积分测度 \(d\mu=(2\pi)^{-3}d^3x\)。一个上旋、一个下旋，按自旋排列坐标。哈密顿量为

$$
H_\lambda=-\tfrac12(\Delta_x+\Delta_y)+\lambda V(x-y),\qquad
V_p=\begin{cases}|p|^{-2}&p\ne0,\\0&p=0.\end{cases}
$$

\(V\) 是去掉常数模的三维周期库仑 Green 函数，乘以 \(2\pi^2\) 调整了归一化。若物理盒长为 \(2\pi a\) Bohr，取 \(\lambda=a/(2\pi^2)\) 并把下文能量乘 \(a^{-2}\) 即恢复物理原子单位。本文的 \(m\) 是相对归一化测度的磁化密度，物理密度等于它除以盒体积。

零场归一化正基态写成 \(g(x-y)\)，由共同平移和交换对称性得出。相对坐标零总动量方程为 \((-\Delta+\lambda V)g=Eg\)。总密度 \(n=2\)，磁化 \(m=0\)。\(m\) 的平均值固定为零，常数磁场在这一扇区严格无效。在 \(n\) 固定时 \(n_\uparrow=1+m/2,\ n_\downarrow=1-m/2\)，故实轨道方向 \(\delta\phi_\uparrow=\delta m/4,\ \delta\phi_\downarrow=-\delta m/4\)。允许局域轨道梯度和动能密度的有限阶导数仍只读取 \(m\) 的有限阶局域导数。取两块支撑正距离分离的试验密度，两个方向的导数在同一点至少有一组全为零。半局域积分的混合项逐点为零。归一条件在整条密度路径上成立。允许节点或多个占据轨道会改变这个论证。

## 连续逆响应等于定总密度曲率

扰动取 \(-[b(x)-b(y)]\)，正的磁化率算符记作 \(\chi_\lambda\)。对 \(q\ne0\)，令 \(B_qg=(e^{iqx}-e^{iqy})g\)，在总动量 \(q\) 的相对傅里叶基 \(e^{ipx+i(q-p)y}\) 中取

$$
d_q(p)=\tfrac12(|p|^2+|p-q|^2),\qquad
T_q=d_q+\lambda V-E,\qquad
\chi_\lambda(q)=2\langle B_qg,T_q^{-1}B_qg\rangle .
$$

\(V\) 在这个基中表示卷积。\(B_qg\) 在交换下反对称。上式的 2 来自基态能的二阶导数。平移使不同 \(q\) 之间严格解耦。

对充分小的实 \(\lambda\)，\(T_q\) 正且 \(T_q^{-1}\) 的范数为 \(O(|q|^{-2})\)。再用基态 Dirichlet 型，有 \(\|B_qg\|^2=2-2(g^2)_q\) 及 \(\langle B_qg,T_qB_qg\rangle=|q|^2\)。Cauchy–Schwarz 给出

$$
\chi_\lambda(q)\ \ge\ \frac{2\|B_qg\|^4}{|q|^2}.
$$

下文所用的 \(\lambda\) 下，所有 \(q\ne0\) 上的 \(|(g^2)_q|\) 都小于 \(1/2\)。所以 \(\chi_\lambda\) 在零均值空间上把 \(H^s\) 双射到 \(H^{s+2}\)，逆算符 \(K_\lambda\) 的型定义域为 \(H^1\)。计算无需设定小本征值截断或探针投影。

对给定实光滑零均值 \(m'\)，取 \(b=K_\lambda m'\)。一阶波函数 \(u=(H_\lambda-E)^{-1}[b(x)-b(y)]g\) 是实反对称函数，满足 \(4\int g(x-y)u(x,y)d\mu_y=m'(x)\)。以概率作线性插值，

$$
\psi_t(x,y)=\sqrt{g(x-y)^2+2t\,g(x-y)u(x,y)}.
$$

平方根在小 \(t\) 下有定义。\(g\) 在紧相对坐标空间有正下界，\(u\) 有界。后者可把 \(u\) 按总动量展开，在每个扇区用三维相对坐标 \(H^2\) 域控制；随 \(q\) 至多多项式增长的界与 \(b_q\) 的快速衰减保证一致收敛。该路径严格归一化，两个边缘之和始终为 2，边缘之差恰为 \(tm'\)。二次能量增量是 \(t^2\langle u,(H_\lambda-E)u\rangle=t^2\langle m',K_\lambda m'\rangle/2\)。反向界用有界物理场 \(tb\) 的基态能对固定 \(tm'\) 作 Legendre 试探，给出同一系数。作极化即得定总密度的混合曲率。放开总密度时，自旋交换对称性使电荷与自旋在线性阶解耦。

单轨道动能的 Hessian 是 \(|q|^2/8\)。Hartree 只依赖 \(n\)，完整精确交换的自旋 Hessian 是 \(-\lambda V_q/2\)，来自 \(E_x=-\lambda\sum_\sigma(n_\sigma|V|n_\sigma)/2\)。以下直接扣除这两项。

## 相关核的二阶系数

令 \(\epsilon_q=|q|^2/2\)、\(c_q=(g^2)_q\)、\(r_q=(T_q-\epsilon_q)B_qg\)。利用上面的能量一阶矩，预解式恒等式给出

$$
\chi_\lambda(q)=\frac4{\epsilon_q}-\frac{8c_q}{\epsilon_q}
+\frac{2}{\epsilon_q^2}\langle r_q,T_q^{-1}r_q\rangle.
$$

其中 \( (r_q)_p=q\cdot(p-q)g_{p-q}+q\cdot p\,g_p\)，是自由动能与两单体相位差的对易项。设 \(g=1+\lambda a+\lambda^2 d+O(\lambda^3)\)。对 \(p\ne0\)，

$$
a_p=-|p|^{-4},\qquad d_p=-\frac{(V*a)_p}{|p|^2},\qquad a_0=V_0=0.
$$

展开标量逆数得到

$$
\begin{aligned}
K_\lambda(q)&=\frac{|q|^2}{8}-\frac{\lambda V_q}{2}+\lambda^2 K_2(q)+O(\lambda^3),\\
K_2(q)&=\frac{2}{|q|^6}-\frac{(V*a)_q}{2}
+\frac{|q|^2}{4}(a*a)_q\\
&\qquad-\frac18\sum_{p\in\mathbb Z^3}
 \frac{[q\cdot(p-q)a_{p-q}+q\cdot p\,a_p]^2}{d_q(p)} .
\end{aligned}
$$

全部格点和绝对收敛。证书验证 \(S=\sum_{p\ne0}|p|^{-4}<19\)。第一个卷积项模至多 \(S/2\)，第二个至多 \(S\)，后一界使用 \(|q|^2\le 2(|p|^2+|p-q|^2)\)。预解式项非正，模至多 \(2\sum |p|^2 a_p^2/3\)，用到立方对称及 \(d_q(p)\ge |q|^2/4\)。所以所有 \(q\ne0\) 上 \(|K_2(q)|<32\)。沿第一轴，\(q=1,2,4,8\) 的系数约为 \(4.28169,3.24080,-0.33552,-1.14997\)。极限为 \(-\tfrac12\sum p_1^2 a_p^2\simeq-1.40033\)。极限中前两个卷积项趋零，可将格点分到靠近 0、靠近 \(q\) 与两端以外的部分分别用 \(|a_p|\propto|p|^{-4}\)、\(|V_p|\propto |p|^{-2}\) 控制。预解式项的两个移动包各趋于 \(-\tfrac14\sum p_1^2a_p^2\)，交叉项由平方可和序列的远距平移内积趋零。

## 两段支撑的整数证书

沿第一坐标取 \(f(x_1)=\sin 4x_1\)（\(|x_1|\le\pi/4\)），其余处取零。将 \(f\) 与 \(\rho_\eta(t)=C_\eta\exp[-1/(1-(t/\eta)^2)]\,\mathbf 1_{|t|<\eta}\) 卷积为 \(f_s\)，取 \(\eta=10^{-3}\)，\(C_\eta\) 使磨光核质量为一。令 \(j_s(x)=f_s(x_1-\pi)\)。两者各自积分为零，支撑相距至少 \(\pi/2-0.002\)，均不需要密度节点。

未磨光时，\(f_q=-4i\sin(q\pi/4)/[\pi(16-q^2)]\)（\(q\ne\pm4\)），\(f_4=-i/8\)。故混合系数为 \(\sum_{q\ge1}2(-1)^q |f_q|^2 K_2(qe_1)\)。[整数证书](certify.py)对 \(q\le24\) 的相对动量和枚举 \(|p|_\infty\le32\)，每项以 \(10^{-16}\) 为单位向下舍入。外壳 \(j=|p|_\infty\) 有 \(24j^2+2\) 点，另用 \(|p-qe_1|\ge j-q\) 给出库仑卷积及预解式尾界。场的 \(q>24\) 尾部用 \(|K_2|<32\) 和 \(|f_q|^2\le 16/[\pi^2(q^2-16)^2]\) 外包。偶磨光核的乘子满足 \(1-|\hat\rho_q|^2\le q^2 10^{-6}\)。乘上 \(32\|f'\|^2=64\)，磨光改变量至多 \(0.000064\)。最终得到

$$
0.0197<\langle f_s,K_2 j_s\rangle<0.0253 .
$$

库仑有限格点误差及试验函数高频尾均包含于区间。首项 \(q^2/8\) 与任何有限阶局域导数一样贡献零。完全扣掉 \(-\lambda V_q/2\) 后，正的首项来自电子对的相关响应。

## 一致解析余项和有限耦合

取复圆盘 \( |\lambda|\le10^{-3}\)，记 \(D=-\Delta\)。在 \(|z|=1/2\)，自由预解式 \((D-z)^{-1}:\ell^2\to\ell^1\) 范数至多 \(2\sqrt{1+S}<9\)，\(\|V\|_{L^2}=\sqrt S<5\)，\(\|D(D-z)^{-1}\|_{\ell^2\to\ell^2}\le2\)。对 Riesz 投影作用于常数向量，Neumann 级数给出 \(\|\widetilde g-1\|_{\ell^1}\le48|\lambda|\)、\(\|D\widetilde g\|_2\le11|\lambda|\)。用解析分支 \((\int\widetilde g^2)^{-1/2}\) 归一化，得 \(\|g-1\|_\infty\le112|\lambda|\)、\(\|Dg\|_2\le12|\lambda|\)，后一个界也控制 \(\|\nabla g\|_2\)。\(p=0\) 的本征方程给 \(|E|\le631|\lambda|^2\)。实轴上此分支是正的全空间基态，可直接由 \(\|g-1\|_\infty<1\) 及自伴基态正性判定。

类似地 \(d_q^{-1}:\ell^2\to\ell^1\) 的范数小于 9，因为 \(d_q(p)\ge |p|^2/2\)，\(d_q(0)\ge1/2\)。\(\|(\lambda V-E)d_q^{-1}\|\le45|\lambda|+4|E|<0.05\)。于是 \(\|T_q^{-1}\|\le5/|q|^2\)。实轴上 \(T_q>0\) 可由连续延拓及该 Neumann 估计得到。在复盘内将内积延拓为傅里叶系数的双线性型。\(\|r_q\|_2\le24|q||\lambda|\)，而分部积分和 \(\|Dg^2\|_{L^1}\le 2\|g\|_2\|Dg\|_2+2\|\nabla g\|_2^2\) 给 \(|q|^2|c_q|\le30|\lambda|\)。因此

$$
\left|\frac{\epsilon_q\chi_\lambda(q)}{4}-1\right|
\le\frac{60|\lambda|+2880|\lambda|^2}{|q|^2}
\le\frac{63|\lambda|}{|q|^2},
\qquad
\left|K_\lambda(q)-\frac{|q|^2}{8}\right|\le9|\lambda|.
$$

Cauchy 界给出对所有 \(q\ne0\) 同时成立的三阶余项上界 \(9\times10^6|\lambda|^3/(1-10^3|\lambda|)\)。用 \(\|f_s\|\|j_s\|\le1/8\) 夹住混合项余差。特别地，对 \(0<\lambda\le10^{-9}\)，严格有

$$
c_\lambda=\langle f_s,[K_\lambda-(-\Delta)/8+\lambda V/2]j_s\rangle
>0.018\,\lambda^2 .
$$

盒子虽小，模型始终是三维连续库仑哈密顿量。\(10^{-9}\) 是保守的认证区间端点，仅用于给出明确的有限参数。该定量结果限于非相对论周期模型。

这对薄片还能排除任何开放的耦合区间内见证恒为零的可能。任意实 \(\lambda\) 的周期基态非简并且严格正，作为 \(H^2\) 函数局部解析依赖于 \(\lambda\)。对足够大的 \(|q|\)，同样的自由预解式估计给 \(\|Vd_q^{-1}\|=O(|q|^{-1/2})\)，这是以 \(p-q/2\) 为中心对 \((|p-q/2|^2+|q|^2/4)^{-2}\) 求和后开平方的界。于是对固定实 \(\lambda\) 的复邻域，大 \(|q|\) 统一有 \(\|T_q^{-1}\|=O(|q|^{-2})\)，且 \(|q|^2|c_q|=O(1)\)。能量矩恒等式给 \(K_\lambda(q)-|q|^2/8=O(1)\)。剩余有限个 \(q\) 由实轴的正响应局部延拓。因此薄片混合项在全实轴是实解析函数，正耦合零点只能孤立。任意物理盒长区间内几乎每个盒长都存在同一对薄片见证，严格数值下界仍使用上面的认证范围。

## 如何读成场误差

在完整零均值空间比较模型的正稳定 Hessian \(K_{\mathrm m}\) 与 \(K_\lambda\)。两者在同一个均匀闭壳层参考上线性化，模型也尊重交换上下自旋的对称性。固定母项为精确动能和完整精确交换。即使允许半局域系数依空间而变，模型也必须满足 \(\langle f_s,(K_\lambda-K_{\mathrm m})j_s\rangle=c_\lambda\)。若所有光滑实磁场 \(b\) 的相对斜率误差至多 \(\varepsilon<1\)，即

$$
(1-\varepsilon)\langle b,\chi_\lambda b\rangle
\le\langle b,\chi_{\mathrm m}b\rangle
\le(1+\varepsilon)\langle b,\chi_\lambda b\rangle ,
$$

则变分对偶在完整空间给逆型序 \(K_\lambda/(1+\varepsilon)\preceq K_{\mathrm m}\preceq K_\lambda/(1-\varepsilon)\)。这里假设模型定义闭合的稳定线性响应，光滑场可作对偶试验。取 \(A=\langle f_s,K_\lambda f_s\rangle=\langle j_s,K_\lambda j_s\rangle\)，依双线性算子范数界，

$$
c_\lambda\le \frac{\varepsilon}{1-\varepsilon}A,\qquad
\sup_b\left|\frac{\langle b,\chi_{\mathrm m}b\rangle}{\langle b,\chi_\lambda b\rangle}-1\right|
\ge \frac{c_\lambda}{A+c_\lambda}
>0.071\,\lambda^2 .
$$

最后一个界使用 \(A\le1/4+9|\lambda|/8\)。场幅度可统一归一为精确磁化斜率 \(\langle b,\chi_\lambda b\rangle=1\)。若模型另有固定非局域项，须从见证中扣掉它的已知混合曲率，以扣除后的剩余量作检验。

要测量该混合曲率，可用 \(b_f=K_\lambda f_s\) 与 \(b_j=K_\lambda j_s\) 作为场。它们是有界光滑函数，且只沿第一坐标变化。对 \(b_f\pm b_j\) 测量弱场 \(h\) 下的 \(\partial_h\int(b_f\pm b_j)m_h\)，两个斜率之差为 \(4\langle f_s,K_\lambda j_s\rangle\)。也可测各傅里叶磁场的斜率并逐模取逆，避免把压缩后的响应当作完整逆响应。最坏场误差是对完整磁场族的结论，这两个场只用于重建精确混合曲率。磁场可取沿第三坐标、幅度随第一坐标变化，满足 \(\nabla\cdot\mathbf B=0\)。测量对象是沿该轴的自旋磁化。在无自旋轨道耦合的非相对论模型中，磁矢势的一阶轨道微扰保总自旋，与从单重态出发的自旋磁化矩阵元没有一阶交叉贡献。若直接用能量对真实磁场的二阶导数，须分辨其中的轨道磁响应。
