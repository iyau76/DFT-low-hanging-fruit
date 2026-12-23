# A small two-sided certificate for the second-electron threshold

Self-contained degree-40 rational certificate for [the two-electron critical nuclear charge problem](https://lefttosolve.com/physics/p/two-electron-atom-critical-nuclear-charge). Run Python 3.12 with NumPy on `run.py`. All inputs are embedded. No network, random seed, root finder, or external eigensolver is needed. The finite arithmetic is checked by running the file. The spectral argument below requires human review.

## Why one trial state bounds both sides

Scale both electron coordinates by $Z$ and divide the energy by $Z^2$. Let $r,s$ be their distances to the nucleus and $d$ their separation. In atomic units put
$$V=1/d,\quad q_b=(\Delta_1+\Delta_2)/2+1/r+1/s-1/2-bV,\quad b=1/Z.$$
Binding below the one-electron threshold is equivalent to a positive direction of $q_b$. The ground state, when bound, can be taken spatially symmetric. By [Hill's theorem on the negative hydrogen ion](https://doi.org/10.1103/PhysRevLett.38.643), $q_1$ has at most one positive direction. This is the external spectral input.

For a real symmetric trial $\psi$ write
$$g=\langle\psi,q_0\psi\rangle/\langle\psi,V\psi\rangle,\qquad
\delta^2=\int d\,|q_g\psi|^2/\langle\psi,V\psi\rangle.$$
The calculation gives $g>1$. For the next argument normalize $\|\psi\|_V=1$. Subtracting a multiple of $\psi$ from any form-domain $f$ to make it $q_1$-orthogonal to $\psi$ leaves a vector of nonpositive form. Consequently
$$q_1[f]\le\frac{|\langle f,q_1\psi\rangle|^2}{g-1}
\le\|f\|_V^2\frac{(g-1)^2+\delta^2}{g-1}.$$
The last step is weighted Cauchy–Schwarz. In $q_1\psi=(g-1)V\psi+q_g\psi$ the cross term vanishes by definition of $g$. This proves absence of binding at $b\ge g+\delta^2/(g-1)$. The trial itself proves binding for $b<g$. Hence
$$\frac1{g+\delta^2/(g-1)}\le Z_c\le\frac1g.$$
The reported upper endpoint is strictly larger than $1/g$, so the trial binds at the stated charge.

## Reproducing the two forms

Set $a=(r+d-s)/2$, $b'=(s+d-r)/2$, $c=(r+s-d)/2$, and $x=9a/10$, $y=9b'/10$, $z=3c$. The domain is the positive octant. After angular integration the volume element is $J\,dx\,dy\,dz$ up to a common constant, where $J=rsd$. This constant cancels from all quotients.

The trial is $e^{-(x+y+z)/2}\sum p_{ijk} L_i(x)L_j(y)L_k(z)$ with ordinary Laguerre polynomials. The 6391 integers are the independent coefficients from the project's degree-40 variational trial. Their optimization need not be trusted. Loop in increasing total degree through 40, then increasing $i$, then increasing $j\le\min(i,\mathrm{total}-i)$, with $k=\mathrm{total}-i-j$. Reflect $i,j$ without doubling the diagonal. The trial decays exponentially and the worst second-derivative singularities are inverse distances, locally square integrable in three relative dimensions. The continuous radial factors produce no surface or contact distributions in their second derivatives.

X uses $x L_i=(2i+1)L_i-(i+1)L_{i+1}-iL_{i-1}$ and Y uses $L_i'=-\sum_{j<i}L_j$ plus the exponential derivative. The lower-case coordinate functions apply $u(r,s,d)$ componentwise for $u=9$, and the capitals apply $t(\partial_r,\partial_s,\partial_d)$ for $t=40$. No operator raises the total degree by more than three in the full calculation. All differentiations act first. The distance Laplacian follows from the chain rule,

$$
\begin{aligned}
J(\Delta_1+\Delta_2)={}&J(\partial_{rr}+\partial_{ss}+2\partial_{dd})+
2sd\partial_r+2rd\partial_s+4rs\partial_d\\
&+s(r^2+d^2-s^2)\partial_{rd}+r(s^2+d^2-r^2)\partial_{sd}.
\end{aligned}
$$

With $K=2u^3t^2$, apply returns the Laguerre coefficients $H,W$ of $KJq_0\psi,KJV\psi$ (exponential implicit). Orthogonality gives $h=p\cdot H$, $v=p\cdot W$, $g=h/v$. For $P$ the ordinary Laguerre polynomial with coefficients $vH-hW$,

$$\delta^2=\frac1{Kv^3}\int_{\mathbb R_+^3} e^{-x-y-z}\frac{P^2}{rs}\,dx\,dy\,dz.$$

## Exact upper bound for the residual

AM–GM on $(a/2,a/2,c)$ and $(b'/2,b'/2,c)$ gives $rs\ge9(ab'c/4)^{2/3}$. Since $(4(9/10)^2\,3)^2<5^3$, it follows that $1/(rs)\le(5/9)(xyz)^{-2/3}$. Change each polynomial basis using

$$L_j=\sum_{i=0}^j\frac{(2/3)_{j-i}}{(j-i)!}\,L_i^{(-2/3)}.$$

The identity follows by dividing the two Laguerre generating functions. The new squared norms in weight $e^{-x}x^{-2/3}$ are $\Gamma(1/3)(1/3)_i/i!$. Log convexity between 1 and 2 yields $\Gamma(1/3)=3\Gamma(4/3)\le3$. The integral is therefore bounded above by $15$ times the sum of squared transformed coefficients with weights $\prod_{l=i,j,k}(1/3)_l/l!$ (one factor per axis).

The code uses arbitrary-precision Python integers in object arrays. With $M=43$ each coefficient initially carries $9^{M-i-j-k}$. Each triangular transform preserves this convention by including $9^{j-i}$ in the connection coefficient for $j\to i$. The squared weights restore $9^{2(i+j+k)}$ before one final division by $9^{2M}$. All divisions in rising are checked for zero remainder. Fractions and outward integer rounding to 14 decimal places finish the enclosure. There is no quadrature or basis truncation error to add because the finite polynomial defines the trial state exactly.
