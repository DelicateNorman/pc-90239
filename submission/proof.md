# Magnetic rectangles: a finite field certificate and sharp strong field stability

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST)  
Physics Commons PC-90239 — Partial result

Let $R_t$ have horizontal and vertical sides $e^t,e^{-t}$, centered at zero. Write $\lambda_k(t,B)$ for the $k$-th Dirichlet eigenvalue, with multiplicities, of
$$
 (-i\nabla-A)^2,\qquad A=B(-y,x)/2.
$$
Set $a=e^t$. Conjugation and rotation allow $B,t\ge0$. Krejčiřík [1] asks if $\lambda_1(t,B)\ge\lambda_1(0,B)$ always. Our proposal [2] gave a bound through 26 and a nonexplicit large field result. Here are two advances.

**Theorem 1.** For $|B|\le40$ and every aspect,
$$
 \lambda_1(t,B)-\lambda_1(0,B)\ \ge\ (a-a^{-1})^2/2.
$$

**Theorem 2.** Let $m_t$ denote the maximum of the torsion function $-\Delta\phi_t=1$ with zero boundary data on $R_t$. Put $r=\operatorname{sech}(2t)$ and, for $B>0$, define the best stability constant
$$
 S_k(B)=\inf_{t>0}\frac{1}{1-r}
    \log\frac{\lambda_k(t,B)-B}{\lambda_k(0,B)-B}.
$$
For every fixed $k\ge1$,
$$
 S_k(B)=2m_0 B-k\log B-\log C_k(0)+D_*+o(1)
 \quad (B\to\infty).
$$
Here $C_k(t)$ is given in Section 3, and $D_*$ is the minimum over $w>0$ of
$$
 D(w)=4m_0w+\log(\mu(w)-1),
 \qquad \mu(w)=\lambda_1^{\rm Dir}\big(-d^2/dy^2+y^2;\ |y|<\sqrt w/2\big).
$$
There is a unique minimizer $w_*$, with
$$
 5.841700<w_*<5.841701,\qquad 1.589945<D_*<1.589947 .
$$
The infimum defining $S_k$ is attained for all sufficiently large $B$. A sequence of shapes with $t>0$ achieves it up to **additive** $o(1)$ precisely when $B e^{-2t}\to w_*$. In particular the square strictly minimizes each fixed level for sufficiently large field, but the optimal constant in this log inequality comes from increasingly thin rectangles.

The normalization $1-r=(a^2-1)^2/(1+a^4)$ is the shape factor of Lotoreichik–Morin [3]. We also obtain the exact leading term of each fixed shifted eigenvalue on each fixed rectangle. The strong field statements supply **no numerical onset**. We do not settle the entire intermediate range.

## 1. An interior comparison rectangle

On $Q=R_0$ let $X,Y$ be the two directional magnetic energy forms in the displayed gauge. Set $H=X+Y$, $Z=Y-X$, $s=\tanh(2t)$, so $r=\sqrt{1-s^2}$. By the area preserving linear change to $Q$ as in [1], $r$ times the rectangle energy form is $H+sZ$. A phase along each slice gives $X,Y\ge\pi^2$ by Dirichlet Poincaré. A quarter turn $U$ preserves $H$ and reverses $Z$. Thus we can work separately on half-turn even and odd functions. Unless specified otherwise inequalities of forms are against the identity.

Put $m=\lambda_1(0,B)$, $h=1+(m-1)r$. We want $H+sZ\ge h$ as $1/r-1=(a-a^{-1})^2/2$. Section 2 certifies for each field an upper bound $m\le M<41.11$ and $H\ge53$ on the even space perpendicular to the first ordinary Dirichlet mode, hence on $U=-1$. It also certifies
$$
 H+sZ\ \ge\ 1+(M-1)f
$$
at the following nodes within each parity (decimals exact):
$$
\begin{array}{c|rrrrrr}
 \text{even }s & .20 & .30 & .45 & .62 & .80 & 1\\
 f & .9812 & .9574 & .8987 & .7950 & .6424 & .2295\\
 \text{odd }s & 0 & .50 & .80 & 1\\
 f & 1.0328 & .9037 & .6424 & .2295
\end{array}
$$
The last node uses $2Y\ge 2\pi^2$. On every adjacent interval the affine interpolant of $f$ dominates the tangent to $\sqrt{1-s^2}$ at the interval midpoint $v$, namely $(1-vs)/\sqrt{1-v^2}$, by the two endpoint checks. So affineness in $s$ gives the result between nodes.


For even vectors and $0<s<s_0=1/5$, use the interior node
$$
 H+s_0Z\ge d=m-\alpha(m-1),\qquad \alpha=.0188.
$$
If $h\le d$ interpolate with $H\ge m$. Otherwise, take unit vectors $u,v$ in $U=1,-1$ respectively, with energies $x\ge m,y\ge53$. The $H$ cross term and $Z$ diagonal terms vanish by rotation. Positivity at $s_0$ gives
$$
 |Z(u,v)|^2\le (x-d)(y-d)/s_0^2 .
$$
Since $(x-h)/(x-d)$ is increasing and likewise in $y$, positivity after subtracting $h$ on their span follows if
$$
 (m-h)(53-h)s_0^2\ge s^2(m-d)(53-d).
$$
Cancel $(1-r)(m-1)$ and use $1+r\le2$. It suffices that
$$
 2\alpha\left(1+\alpha\frac{m-1}{53-m}\right)\le s_0^2,
$$
true even at $m=41.11$. Splitting any even vector into the two components finishes the reduction, including pure sectors; $s=0$ is immediate. The use of a nondegenerate interior node instead of $s=1$ in [2] is crucial near the square.

## 2. Verification of the continuum bounds

The finite certificate is **certify.py**. The argument here specifies all its tests. At each node separately use the gauge with momenta $-i\partial_x+B(1+s)y/2$, $-i\partial_y-B(1-s)x/2$. This changes phase by a multiple of $xy$ in the exponent and hence preserves half-turn parity; at $s=0$ there is no change. Interpolation above is always in the original gauge. Put $u=1-s^2$. The new form has operator
$$
 K_s+u B L+u B^2 G_s,\quad K_s=-(1-s)\partial_x^2-(1+s)\partial_y^2,
 \quad L=i(x\partial_y-y\partial_x),
 \quad G_s=((1-s)x^2+(1+s)y^2)/4.
$$

In either parity let $P$ select the product sines $e_m e_n$ with $1\le m,n\le16$,
$e_m(x)=\sqrt2\sin(m\pi(x+1/2))$, $(-1)^{m+n}$ the parity. For a target $\ell<54$, the form minus $\ell$ on the remaining modes is at least
$$
 \gamma=(17\pi\sqrt{1-s}-40\sqrt{u/8})^2-54 .
$$
Indeed use the triangle inequality for the two weighted derivatives, $G_s\le1/8$ and the kinetic lower bound there. Both the bracket and $\gamma$ are checked positive at every node used ($s<1$).

The kinetic part has no cross terms across the cutoff. Completing the square against $\gamma$ shows it suffices to verify, on the retained modes,
$$
 P(K_s+uBL+uB^2G_s-\ell)P
 -\frac{u^2}{\gamma}\left(\frac75\,40^2 E_L+
                \frac72\,40^4(1+s)^2 E_{G_0}\right)>0,
 \qquad E_V=(VP)^*VP-(PVP)^2.
$$
Here $2ab\le(2/5)a^2+(5/2)b^2$. For the potential tail, the two coordinate multipliers send the retained modes into disjoint omitted sets (first or second index too large), so $E_{G_s}\le(1+s)^2 E_{G_0}$. For the test perpendicular to $e_1e_1$ this mode is removed **after** constructing the tail.


For reproducibility, use the following one-dimensional matrices from [2] in row $m$, column $p$ for $x,\partial_x,x\partial_x,x^2,x^4$ respectively, writing $v=m^2-p^2$. For opposite parities,
$$
 X_{mp}=-8mp/(\pi^2v^2),\qquad D_{mp}=4mp/v,\qquad C_{mp}=T_{mp}=F_{mp}=0 .
$$
For like parities $X,D$ vanish; $C_{mp}=-2mp/v,\ T_{mp}=8mp/(\pi v)^2$ off diagonal; $C_{mm}=-1/2,\ T_{mm}=1/12-1/(2\pi^2m^2)$. Here $F_{mp}=f(m-p)-f(m+p)$ with $f(0)=1/80$, $f(j)=(\pi j)^{-2}-24(\pi j)^{-4}$ for nonzero even $j$. These follow by product to sum and integration by parts. With $J_{mm}=\pi^2m^2$ diagonal, the compression of $L$ is $i(X\otimes D-D\otimes X)$, and the full Gram matrices are
$$
\begin{aligned}
 (LP)^*LP&=T\otimes J+J\otimes T-C\otimes C^T-C^T\otimes C,\\
 (G_0P)^*G_0P&=(F\otimes I+I\otimes F+2T\otimes T)/16
\end{aligned}
$$
restricted to the parity. The phase $i^{m\bmod 2}$ on column $(m,n)$ makes the compressed matrices real.

Use consecutive field endpoints
$$
 0,\ 10,\ 20,\ 26,\ 31,\ 35,\ 38,\ 40 .
$$
On each interval $[a_0,b_0]$ use a **single** nonzero integer trial in the phased even basis at $s=0$, suggested by the first Ritz vector at the midpoint. Its Rayleigh quotient $M(B)$ is quadratic. For it and the corrected matrices use the three substitutions
$$
 (1,B,B^2)\longmapsto (1,(x+y)/2,xy),\qquad
 (x,y)=(a_0,a_0),(a_0,b_0),(b_0,b_0).
$$
The resulting coefficients recombine with weights $(1-v)^2,2v(1-v),v^2$ at $B=(1-v)a_0+vb_0$. The program checks $1<M<41.11$ coefficientwise and certifies the matrices at all coefficients using targets $53$ or $1+(M-1)f$ as appropriate. There are $9\cdot7\cdot3=189$ matrices. For each, denoted $A$, a numerical inverse Cholesky factor suggests an integer matrix $U$ such that
$$
 \max_{ij}|(2^{-68} U^T A U-I)_{ij}|<1/256 .
$$
The dimension is 128 (a deleted coordinate is replaced by an isolated unit diagonal). Thus the norm of the symmetric error is below $1/2$, proving invertibility of $U$ and positivity of $A$. All tests, including trial evaluation and this last residual, use outward Arb balls; no accuracy assumption on numerical linear algebra is needed. This proves Theorem 1.


## 3. Exact prefactors on a fixed rectangle

Here and below $B>0$. Write $\phi=\phi_t$, $m=m_t$, $H=-D^2\phi(0)$, $\delta=\det H$. The unique maximum is central: compare with reflection across any vertical line between center and right edge in the cap to its right; the reflected minus original value is harmonic, nonnegative on the boundary, and positive on the open right edge. Use the other directions too. Thus $\phi_x\le0$ in the right half, strictly negative inside by harmonicity. Hopf's lemma there at zero and its counterpart in $y$ give $H>0$ since reflection kills the mixed entry. Its trace is one.

Let $\Phi$ map the unit disk $\mathbb D$ conformally onto $R_t$, $\Phi(0)=0$, $\rho=\Phi'(0)>0$. Write
$$
 J=|\Phi'|^2,\quad \psi=\phi\circ\Phi,\quad
 W(\theta)=-\partial_r\psi(e^{i\theta}),\qquad
 g=\exp\left(\frac1{2\pi}\int_0^{2\pi}\log W(\theta)\,d\theta\right).
$$
Here the subscript $r$ denotes radial differentiation. For $j=k-1$ the promised formula is
$$
 \lambda_k(t,B)-B\sim C_k(t) B^{j+2} e^{-2Bm},\qquad
 C_k(t)=4g\sqrt\delta\,\frac{(2\rho^2\delta)^j}{j!}.
$$
This is pointwise in shape. For the square $\delta=1/4$. Compare [4, Theorem 1.3 and Remark 1.10] on smooth domains: we use the related Hardy and Gaussian extremals, but obtain the matching lower bound by a constrained inverse and dual polynomial tests. We do not invoke a smooth-boundary asymptotic on a polygon.


### Wall and center limits

The Riemann map extends homeomorphically to the boundary by the Jordan domain theorem. It extends by reflection with nonvanishing derivative on open sides. At a prevertex $c$, square the difference from the corresponding corner: this straightens the right angle, and reflection now gives a locally univalent extension with simple zero. Hence $J\asymp |z-c|^{-1}$ near $c$. In particular $J\ge c_0>0$ and $J\in L^p$ for $1<p<2$. By conformal invariance of Dirichlet energy, $\psi\in H^1_0(\mathbb D)$ and $-\Delta\psi=J$. Thus $\psi\ge c_0(1-|z|^2)/4$. By disk Dirichlet regularity $\psi\in W^{2,p}$, so its normal trace is integrable, agrees with the classical one away from prevertices, and $W\ge c_0/2$ almost everywhere. Green's formula gives $\int W\,d\theta=\int J\,dA=1$. Radial rescaling $r=1-u/B$ and dominated convergence with the lower barrier yield, on the closed disk,
$$
 B e^{-2B\psi}\,dA \ \rightharpoonup\ d\theta/(2W).
$$
At the other end, put $Q_*=\rho^2 H$. Under $z=\xi/\sqrt B$, the measures $BJe^{-2B(m-\psi)}dA(z)$ converge in all polynomial moments to
$\rho^2 e^{-\xi^T Q_*\xi}dA(\xi)$, identifying complex points with real pairs. This follows by Taylor expansion, Gaussian domination near zero and exponential suppression elsewhere using $\int J=1$.

Two norm identities will be used. For either $\omega=W$ or $1/W$,
$$
 \inf_{p(0)=1}\int_0^{2\pi}\omega |p(e^{i\theta})|^2\,d\theta
 =2\pi\exp\left(\frac1{2\pi}\int\log\omega\right)
$$
over analytic polynomials. Jensen gives the lower bound. For $\omega\ge c>0$ form the holomorphic exponential of $-1/2$ times the Poisson integral of $\log\omega$ plus its harmonic conjugate in the analytic combination, with conjugate zero at the center. Its modulus is bounded and has limiting square $1/\omega$ almost everywhere. Normalize at zero, approximate each radial contraction uniformly by Taylor polynomials, and let the radii increase to one, using dominated convergence. For the other case apply this to $\omega+\epsilon$ and let $\epsilon$ decrease to zero (both logs integrable).

For the Gaussian define
$$
 d_j^2=\min_{\deg p<j}\int_{\mathbb C}|z^j-p(z)|^2 e^{-z^T Q_* z}\,dA
 =\frac{\pi}{\rho^2\sqrt\delta}\,j!\left(\frac{1}{2\rho^2\delta}\right)^j
$$
with $p=0$ for $j=0$. Indeed let $Z$ have this normalized Gaussian law. The coefficients in $\exp(uZ-u^2\mathbb E Z^2/2)$, multiplied by factorials, are monic orthogonal polynomials: pairing the generating functions at $u,v$ gives $\exp(u\bar v\mathbb E|Z|^2)$ and $\mathbb E|Z|^2=\operatorname{tr}(Q_*^{-1})/2$.

### Trial subspaces

Use the torsion gauge [2,3,5], $A=B(\phi_y,-\phi_x)$. The gradient is bounded: comparison with the one-dimensional wall barriers gives $\phi\le C\operatorname{dist}(\cdot,\partial R_t)$, then apply the interior gradient estimate on a disk of radius half that distance. A primitive of the gauge difference therefore gives a phase preserving $H^1_0$. With $D=-i\nabla-A$, $[D_x,D_y]=iB$, substituting $u=e^{B\phi}v$ gives
$$
 \|Du\|^2-B\|u\|^2=\|(D_x+iD_y)u\|^2=4\int e^{2B\phi}|\bar\partial v|^2,\qquad
 \bar\partial=(\partial_x+i\partial_y)/2 .
$$
Use compact support and density. In particular, from $4\|\bar\partial v\|^2=\|\nabla v\|^2$,
$$
 \lambda_k(t,B)-B\ge\pi^2(e^{2t}+e^{-2t}) e^{-2Bm_t}.\tag{1}
$$
After composition with $\Phi$ the shifted quotient becomes
$$
 \frac{4\int_{\mathbb D} e^{2B\psi}|\bar\partial v|^2}
 {\int_{\mathbb D} J e^{2B\psi}|v|^2},\qquad v\in H^1_0(\mathbb D)\setminus\{0\}.
$$
This change identifies the full form domains by conformal invariance and density; the weighted mass is continuous by Hölder and Sobolev embedding.


Fix a polynomial $f$ with $f(0)=1$. Use $v=F(1-e^{-2B\psi})$ with $F=f\sum_{\ell=0}^j c_\ell z^\ell$ and $\sum|c_\ell|^2=1$. The numerator divided by $2B$ is
$$
 2B\int |F|^2|\nabla\psi|^2 e^{-2B\psi}
 =\int W|F|^2\,d\theta+
 \int e^{-2B\psi}(\nabla |F|^2\cdot\nabla\psi-J|F|^2)\,dA.
$$
This is integration by parts (or Green's formula with $|F|^2e^{-2B\psi}$). The second term tends to zero uniformly by domination. The denominator times $B^{j+1}e^{-2Bm}$ is a quadratic form on $b_\ell=B^{(j-\ell)/2}c_\ell$ converging in matrix entries to the positive Gaussian Gram form above, with factor $\rho^2$; the cutoff tends to one in the center limit. Along any maximizing subsequence, if $\|b\|$ diverges the scaled quotient tends to zero. Otherwise extract a limit, with $|b_j|\to1$ and $c_\ell\to0$ for $\ell<j$. The limiting denominator is at least $\rho^2d_j^2$, while the first integral above tends to $\int W|f|^2$. Min-max and the first norm identity give
$$
 \limsup_{B\to\infty}\frac{\lambda_k(t,B)-B}{B^{j+2}e^{-2Bm}}
 \le \frac{4\pi g}{\rho^2d_j^2}=C_k(t).
$$


### A dual test for the inverse

Use the Cauchy transform $C h(z)=\pi^{-1}\int_{\mathbb D}h(w)/(z-w)\,dA(w)$ and let $P$ be orthogonal projection in $L^2$ onto the range of $v\mapsto e^{B\psi}\bar\partial v$ on $H^1_0$. This range is closed by the Dirichlet norm identity at each fixed $B$. The transform is a left inverse of $\bar\partial$ there before weighting, by the fundamental solution on zero extensions. Consequently, for
$$
 T=\sqrt J e^{B(\psi-m)} C e^{-B\psi}P,\qquad
 \lambda_k(t,B)-B=\frac{4 e^{-2Bm}}{\sigma_k(T)^2}, \tag{2}
$$
where singular values are in decreasing order. Indeed on the input range the squared norm ratio of $T$ is exactly $4e^{-2Bm}$ divided by the shifted quotient, and there are infinitely many nonzero singular values. Compactness follows also from compact embedding of $H^1$ into every finite $L^q$ and $J\in L^p$. Here $C$ maps $L^2$ to $H^1$ on the disk: the kernel is locally integrable and $\partial C$ is $L^2$ bounded by the unit-modulus Fourier multiplier on the plane. Most importantly,
$$
 \int e^{-B\psi}h\,P u\,dA=0
$$
for every holomorphic polynomial $h$, by integration by parts.

Let $A=\{|z|<1/4\}$ and $E=\{|w|>1/2\}$. Outside $A\times E$ either exponential supplies uniform exponential decay. More precisely split by input and output indicators and use the bounded map $\sqrt J C:L^2\to L^2$ before applying $P$ on the right. Geometric expansion on this product gives, in operator norm,
$$
 T=\sum_{\ell=0}^j a_\ell b_\ell+O(B^{-(j+3)/2}),
\quad
 a_\ell=\mathbf1_A\sqrt J e^{B(\psi-m)}z^\ell,\quad
 b_\ell(u)=-\frac1\pi\int_E\frac{e^{-B\psi}Pu}{w^{\ell+1}}\,dA .
$$
The remainder kernel before projection is bounded by a constant times the product of the weights times $|z|^{j+1}$ on this separated set; the center and wall limits bound its Hilbert–Schmidt norm as stated.

For any constants $q_\ell$, $\ell<j$, replace $b_j$ by
$b=b_j-\sum_{\ell<j}q_\ell b_\ell$ and replace $a_\ell$ for $\ell<j$ by $\tilde a_\ell=a_\ell+q_\ell a_j$, leaving the sum unchanged. For any polynomial $h$ the annihilation identity and contraction of $P$ give
$$
 \limsup B\|b\|^2\le
 \frac1{2\pi^2}\int_0^{2\pi}
 \frac{|1-\sum_{\ell<j}q_\ell w^{j-\ell}-w^{j+1}h(w)|^2}{W}\,d\theta,
 \qquad w=e^{i\theta}.
$$
In fact subtract $h$ from the combination of reciprocal powers cut off to $E$; outside $E$ this costs exponentially little. Multiplying by $w^{j+1}$ is only at the boundary. These tests realize every polynomial of constant term one, so the infimum of the right side is $1/(\pi g)$.

For the monic Gaussian minimizer $z^j-\sum_{\ell<j}p_\ell z^\ell$, form
$$
 a=a_j-\sum_{\ell<j}p_\ell B^{-(j-\ell)/2}\tilde a_\ell.
$$
Then $B^{j+1}\|a\|^2\to\rho^2d_j^2$ by the center limit: the perturbations of the coefficient of $a_j$ are $o(1)$ for each fixed choice of the $q_\ell$. The truncated sum minus $a b$ has range in the span of the $j$ modified vectors. Thus the rank approximation bound for $\sigma_{j+1}$ gives, optimizing only **after** the limit,
$$
 \limsup B^{j+2}\sigma_{j+1}(T)^2\le\rho^2d_j^2/(\pi g).
$$
By (2) this is the matching lower bound. For the unit disk the same computation has $g=1/2,\rho=1,\delta=1/4$, giving $2^{-j}/j!$ as in the radial case of [4] after field scaling.


## 4. Uniform control up to the square

Pointwise equivalents cannot compare rectangles arbitrarily close to the square. We need the following for a fixed small $t_0>0$, $|t|\le t_0$, $L=1+\log B$, $B\ge2$ sufficiently large:
$$
 \log\frac{\lambda_k(t,B)-B}{\lambda_k(0,B)-B}
 = 2B(m_0-m_t)+O_k(L^{p_k}t^2)\tag{3}
$$
for some finite $p_k$. For $k=1$ this is the estimate from [2]. Here is the extension, using exterior powers to avoid dividing derivative estimates by shrinking singular gaps.

We specify the input from [2, collar.md, inverse.md and projection.md]. Use the physical Cauchy transform on $R_t$ instead of the disk in (2), with $\psi=\phi_t$ and no $\sqrt J$ factor. Pull both $L^2$ spaces unitarily back to $Q$ by the maps $F_t$ of [2], writing $j_t=\sqrt{\det DF_t}$, $U_t=\phi_t\circ F_t$, $Z_t=m_t-U_t$. The resulting operator, with the same singular values as in (2), is $K_t P_t$ with
$$
 K_t(x,y)=
 \frac{j_t(x)j_t(y)e^{-B(Z_t(x)+U_t(y))}}{\pi(F_t(x)-F_t(y))}.
$$
Here $P_t$ projects onto the pulled-back input range, the orthogonal complement of $j_t e^{-B U_t}\overline{h\circ F_t}$ for all square-integrable holomorphic $h$ on $R_t$. This follows from the distributional adjoint of $\bar\partial$. Uniformly in the small interval, for $l=1,2$, [2] gives
$$
 Z_t\asymp|x|^2,\quad |\partial_t^l Z_t|\le C|x|^2,\quad
 U_t\asymp U_0,\quad |\partial_t^l U_t|\le C U_0,\quad
 \|\partial_t^l P_t\|\le C L^l .
$$
The maps are smooth, uniformly bi-Lipschitz, fixing zero, and conformal on a fixed boundary collar. Also $\int_Q e^{-cBU_t}\le C_c L/B$ since $U_0\ge(1/4-x_1^2)(1/4-x_2^2)$.


For clarity, the projection estimate in the cited argument uses a deformation conformal near the walls so that the change of holomorphic functions has source in a fixed compact interior set. With $\mu=\bar\partial F_t/\partial F_t$ small, pullbacks of holomorphic functions are parameterized on holomorphic $h_0$ on $Q$ by
$$
 h_0+C(I-\mu\partial C)^{-1}\mu\partial h_0 ,
$$
using plane $C$ on compactly supported inputs. This solves the pullback equation, and subtracting $C\bar\partial$ of a solution gives the converse. Parameter derivatives are bounded in $L^2$ and pointwise on a smaller collar by $C\|h_0\|_2$, by interior holomorphic estimates and separation. For $A_t h_0$ equal to this parametrization times $j_t e^{-BU_t}$, one has $\|h_0\|\le C\sqrt B\|A_t h_0\|$: integrate Green's inequality
$\int_{\phi_t>s}|h|^2\le\int_{\phi_t=s}|h|^2|\nabla\phi_t|$
for the physical holomorphic function over $0<s<1/B$ and use the gradient bound. Thus a differentiated parametrization after weighting costs at most $C\sqrt L\|A_t h_0\|$, by collar mass. Derivatives only on the weight cost $CL^l$ relatively, splitting at $BU_t=4L$. Normalizing $A_t$ by the inverse square root of its Gram operator at a fixed base parameter makes it isometric there; differentiating the range projection via this normalized Gram inverse gives the estimates above.


Set $T_t=B K_t P_t$. For any fixed $q\ge1$ we have
$$
 T_t=\sum_{i=0}^{q-1} A_i(t)+R_q(t),\quad
 \operatorname{rank} A_i\le1,\quad
 \|\partial_t^l A_i\|\le C_q L^{l+1/2}B^{-i/2},\quad
 \|\partial_t^l R_q\|\le C_q L^{l+1/2}B^{-q/2}
 \quad(0\le l\le2).
$$
Indeed restrict to a fixed small center disk in $x$ and separated narrow collar in $y$ with $|F_t(x)/F_t(y)|\le1/2$. Off the product before projecting, two derivatives still cost only $O(e^{-c B}/|x-y|)$ pointwise, hence exponentially little in norm. On the product expand the denominator geometrically through degree $q-1$ in $F_t(x)$. Each power gives a separated kernel and remains rank at most one after projection. Its $l$-th derivative before projection is bounded apart from the factor $B$ by
$$
 C_q|x|^i e^{-B(Z_t(x)+U_t(y))/2}
$$
and similarly for the error with $i=q$. Indeed shape derivatives of $F_t(x)$ vanish at zero, denominator factors are bounded away from zero here, and derivatives of exponentials are absorbed by half the decay. Integrate the squares, then apply the projection bounds. Operator differentiation at fixed $B$ is legitimate also off the product by uniform truncation of the integrable diagonal majorant.

Consider the operator on the antisymmetric tensor power
$$
 V_q=B^{q(q-1)/4}\bigwedge^q T_t,\qquad V_0=1.
$$
Expanding the tensor product and antisymmetrizing, any repeated $A_i$ gives zero identically (differentiate **after** this cancellation). The remaining terms have total index at least $0+\cdots+(q-1)$, counting $R_q$ with index $q$ and allowing its repetition. Thus $\|V_q\|$ and the first two derivative norms are bounded by powers of $L$. The terms without $R_q$ together have rank at most one; the others cost $O_q(B^{-1/2} L^{q/2})$ in norm.

There is a uniform lower bound $\|V_q\|\ge c_q>0$. In the physical rectangle use the trials $(1-e^{-2B\phi_t})p(z)$ after gauge removal of $e^{B\phi_t}$, with $p$ of degree below $i$, coefficient norm one. Their shifted numerators are $O_i(B)$ by the integration by parts of Section 3 (for the constant test the total boundary flux is one; equivalently test $-\Delta\phi_t=1$ with $1-e^{-2B\phi_t}$ and use boundedness of $p$). Denominators are at least $c_i e^{2Bm_t}B^{-i}$ by integrating in a central disk of radius $B^{-1/2}$ using orthogonality of monomials there and $m_t-\phi_t\le C|z|^2$. Thus $\sigma_i(T_t)\ge c_i B^{-(i-1)/2}$. Multiply for $1\le i\le q$, since the top exterior norm is the product of the largest singular values times the scaling factor.

Consequently $V_q^*V_q$ has a simple top eigenvalue uniformly separated from the rest. Its log has first two derivatives bounded by powers of $L$: the derivative of a local unit eigenvector in perpendicular phase is bounded by the norm of the operator derivative divided by the gap, by differentiating the eigenvector equation on its orthogonal complement. Apply this to the derivative of the eigenvalue expectation (local smoothness follows by the spectral projection around the isolated eigenvalue). Taking differences for $q=k,k-1$ and using (2) gives the same second derivative control for $\log(\lambda_k(t,B)-B)+2Bm_t$. Evenness and Taylor's theorem give (3).


## 5. A torsion inequality and the optimizing scale

We strengthen the shape bound of [3, Theorem 5] to
$$
 m_t\le m_0 r-c\, r(1-r) \qquad(t\ge0) \tag{4}
$$
for some $c>0$. Let $S(v)$ be the value at zero of the interval Dirichlet heat evolution of $1$ on $(-1/2,1/2)$, with generator $\partial_x^2$. Integrating the product heat semigroup in time gives
$$
 m_t=\int_0^\infty S(e^{2t}v)S(e^{-2t}v)\,dv .
$$

The function $S$ is log concave. To see this, the exit time from the interval started at zero for this generator has survival $S$; its Laplace transform at $p>0$ is $1/\cosh(\sqrt p/2)$ by solving $u''=pu$ with endpoint values 1 (also by the heat resolvent). By the Euler product for cosine this is the transform of a sum of independent exponentials of rates $\pi^2(2j+1)^2$, $j\ge0$. The sum is finite almost surely by summable expectations. For finite sums the survival is log concave, starting with one exponential and extending survivals to be 1 on negative arguments. Indeed adding a rate $\nu$ gives
$$
 \nu e^{-\nu v}\int_{-\infty}^v e^{\nu x}S_{\rm old}(x)\,dx .
$$
For positive log concave $f$, the ratio $\int_{-\infty}^v f/f(v)$ (integral divided by $f(v)$) increases because $f(v-u)/f(v)$ increases for each $u>0$. Thus the log derivative of the integral decreases. Pass to the pointwise limit.

Substitute $v=r x$ in the product integral. Then
$$
 m_t/r=\int_0^\infty S((1+s)x)S((1-s)x)\,dx\le m_0 .
$$
There is strict curvature of $\log S$ on some closed interval in $(0,\infty)$: it is smooth there and cannot be affine everywhere since the transform is not that of a single exponential. On a smaller interval this gives a loss of at least $c_1 s^2$ after integration for small $s$. The product at each $x$ is nonincreasing in $s\ge0$ by even log concavity, so a uniform positive loss persists beyond this range. This proves (4), as $s^2\ge1-r$. The coefficient $m_0$ in $m_0-m_t\ge m_0(1-r)$ is sharp by the thin-wall bound $m_t\le e^{-2t}/8$ as $t\to\infty$.


Write $w=B e^{-2t}$. Scaling lengths by $\sqrt B$ gives field one on a rectangle of length $B/\sqrt w$ and width $\sqrt w$. Then
$$
 \mu(w)\le \lambda_k(t,B)/B\le\mu(w)+k^2\pi^2 w/B^2 . \tag{5}
$$
Use the gauge $(-y,0)$ and extend by zero in the longitudinal direction. Fourier transformation gives the transverse forms with potential $(y+\xi)^2$. Centered decreasing rearrangement of the modulus can only decrease the kinetic energy in one dimension (equivalently, apply coarea and Cauchy–Schwarz at each level with at least two endpoints) and minimizes the potential integral when centered at the well by the layer cake formula. The rearrangement fits the centered interval of the same length. This proves the lower bound; for the upper take the even centered oscillator ground state times the first $k$ longitudinal Dirichlet modes, so all mixed terms vanish. The shifted strip gap $F(w)=\mu(w)-1$ is positive: substitute $e^{-y^2/2}v(y)$ and integrate by parts, giving the weighted Dirichlet quotient with weight $e^{-y^2}$ and hence
$$
 F(w)\ge\pi^2 w^{-1}e^{-w/4}.
$$
The strip eigenvalue is continuous by scaling to a fixed interval. Since $m_0>1/16$ by strict comparison with the inscribed disk, $D$ is coercive at both ends.


Denote the quotient inside the infimum defining $S_k$ by $P_B(t)$. For $w$ in any compact positive interval, $r=2w/B+O(B^{-3})$. Combining (5) with the square equivalent of Section 3 gives, uniformly there,
$$
 P_B(t)=2Bm_0-k\log B-\log C_k(0)+D(w)+o(1). \tag{6}
$$
In particular there are competitors at this scale. For $0<t\le t_0$, (3) and (4) give $P_B(t)\ge2Bm_0+c'B-O_k(L^{p_k})$ since $1-r\asymp t^2$ and $r$ is bounded below there. For $t\ge t_0$, combine (1), (4) and the square upper estimate:
$$
 P_B(t)-(2Bm_0-k\log B)
 \ \ge\ 2cBr-\frac{\log w+C+k r\log B}{1-r}.
$$
In fact the numerator of $P_B$ before division is at least
$2B(m_0-m_t)-k\log B-\log w-C$.
Here $w\le Br\le2w$ and $1-r$ is bounded below. Thus the right hand side tends to infinity along any sequence $B\to\infty$ with $w\to0$ or $w\to\infty$: the term with $r\log B$ is absorbed into $cBr$. Every sequence within bounded additive distance of the infimum therefore stays in a compact positive $w$-interval. At fixed sufficiently large field the infimum is attained by continuity (linear pullback and min-max), exclusion of $0<t\le t_0$, and divergence at infinite aspect by (1). Now (6) proves the expansion and the statement about optimizing sequences once uniqueness is shown.

## 6. Certifying the strip minimum

Two different convexity facts suffice. First scale to $(-1/2,1/2)$ and let $E(w)=w\mu(w)$ be the first eigenvalue of $-d^2/dx^2+w^2 x^2$, $c_w=\langle x^2\rangle$ in its normalized ground state. Thus $G(w)=E(w)-w=wF(w)>0$. On $0<w\le6.5$ we show $D''>0$.

The trial first cosine and concavity of $E$ as a function of $w^2$ give
$$
 E\le\pi^2+c_0w^2,\qquad  c_w\le c_0=1/12-1/(2\pi^2)<1/30.
$$
Also the kinetic expectation is $E-w^2 c_w$, at most $E$ but not necessarily at most $\pi^2$. Use instead the following lower bound on $c_w$. In the even subspace the gap is at least $g_w=8\pi^2-c_0w^2$. Differentiation in $v=w^2$ gives
$$
 \frac{dc_w}{dv}\ge -\frac{2\operatorname{Var}(x^2)}{g_w}
 \ge -\frac{c_w}{2g_w}.
$$
Indeed the derivative of the ground state is the negative reduced resolvent on $(x^2-c_w)$ times the state, and $x^4\le x^2/4$. It follows on this interval that
$c_w\ge c_0\exp(-6.5^2/(2g_{6.5}))$.


This exceeds $.0248$ since $c_0>.03267$, $g_{6.5}>77.5$ and $e^{-.273}>.760$ by the cubic Taylor lower bound. Therefore
$$
 G''\ge 2c_w(1-w^2/g_w)>0,\quad G'=2wc_w-1<0,\quad
 G+wG'\ge\pi^2-2w+3(.0248)w^2>0,
$$
using integration of $dE/dv=c_w$ and checking the decreasing quadratic at $6.5$. Hence $D''=1/w^2+G''/G-(G'/G)^2>0$.

Second, $L(w)=-\log(w F(w))$ is convex on the entire positive axis and $L'(w)\le1/4$. Indeed in the ground state transform for $F$ use the even sector on the half interval and rescale it to $[0,1]$. Inverting the derivative from the Dirichlet end gives
$$
 L(w)=2\log\|T_w\|-\log4,\qquad
 T_w h(x)=\int_x^1 e^{w(y^2-x^2)/8}h(y)\,dy .
$$
No constraint at zero is needed in the form domain. The operator norm is a supremum of positive pairings with nonnegative unit vectors. Each such nonzero pairing is log convex by Hölder, and increasing $w$ by $s>0$ increases it by at most the factor $e^{s/8}$. This proves both properties. In particular $D'=4m_0-1/w-L'(w)>0$ for $w\ge23$.


The remaining small scalar checks are in **strip.py**. For consecutive $a,b$ in $(6.5,8,11,15,23)$, it verifies
$$
 \inf_{[a,b]}D'\ge 4m_0-1/a-4[L(b+1/4)-L(b)]>.008
$$
by the forward secant bound. At $a=5.841700$ the backward secant of $L$ of step $10^{-8}$ gives a negative upper bound on $D'(a)$; at $b=5.841701$ the forward one gives a positive lower bound on $D'(b)$. Together these prove uniqueness. Since $F$ decreases by domain inclusion, $4m_0a+\log F(b)$ and $4m_0b+\log F(a)$ bracket the minimum, proving the stated enclosure.

The code uses the alternating series
$$
 m_0=1/8-\frac4{\pi^3}\sum_{j\ {\rm odd}>0}
 \frac{(-1)^{(j-1)/2}}{j^3\cosh(j\pi/2)} .
$$
Indeed subtract from $1/8-y^2/2$ the harmonic function with these same vertical-side data and zero horizontal-side data; expand in $\cos(j\pi y)$ with horizontal factor $\cosh(j\pi x)/\cosh(j\pi/2)$. The first omitted term at 41 bounds the error.


For a proposed gap $f$, substitution into the ODE gives the even solution normalized at zero,
$e^{-y^2/2}\,{}_1F_1(-f/4;1/2;y^2)$, so use the sign of the hypergeometric factor at $y^2=w/4$. Bracket by $0$ and $\pi^2/w+w/24-1$ (the first cosine trial has smaller quotient after shifting). The upper energy is checked below $9\pi^2/w$, a lower bound on the second even energy. Thus there is exactly one zero, and all bisection signs, including endpoint signs, are checked by Arb. This completes Theorem 2.


## Sources

1. D. Krejčiřík, [Is the optimal magnetic rectangle a square?](https://arxiv.org/pdf/2508.16152v1), Conjecture 1 and Sections 2–3.
2. X. Zhang and Z. Cui, [PC-90239 proposal #2388](https://github.com/OpenRSI-Foundation/physics-commons/issues/2388), [fixed prior proof and code](https://github.com/DelicateNorman/magnetic-rectangles/tree/d74a3248dd02b5730115c4dae19b0c41bd8d3701). Sections 1–2 adapt sectors.md, finite.md and check.py; Sections 3–4 use collar.md, inverse.md, projection.md and gap.md.
3. V. Lotoreichik and L. Morin, [On shape optimization with large magnetic fields in two dimensions](https://arxiv.org/pdf/2509.08412v1), Theorems 2, 5 and Section 3.
4. J.-M. Barbaroux, L. Le Treust, N. Raymond and E. Stockmeyer, [On the semiclassical spectrum of the Dirichlet-Pauli operator](https://arxiv.org/pdf/1810.03344v2), Theorem 1.3, Remarks 1.7 and 1.10 and Sections 3, 5.
5. B. Helffer and M. Persson Sundqvist, [On the semi-classical analysis of the groundstate energy of the Dirichlet Pauli operator](https://arxiv.org/pdf/1605.04193v2), torsion gauge and exit time background.
