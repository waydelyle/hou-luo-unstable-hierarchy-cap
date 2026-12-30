# Unstable Smooth Self-Similar Blow-Up Profiles of the 1D Hou-Luo Model

**Computer-assisted existence of three profiles and linear instability of each of them**

**How to read this document.** Sections 1 and 2 state the results. Sections 3 to 9 prove everything analytic. The remaining input is a finite list of numerical inequalities (Section 10), proved by the `flint.arb` ball arithmetic programs named there. Section 11 combines them. Section 12 summarizes complementary verification checks, and Section 13 states explicitly what is not claimed. Prior work is described in Section 1.6, and references are listed at the end.

---

## 1. Setting

### 1.1 The model and its profiles

On the real line consider

$$\omega_t+u\,\omega_x=\theta_x,\qquad \theta_t+u\,\theta_x=0,\qquad u_x=H\omega,\quad u(0,t)=0,$$

with $\omega$ odd and $\theta$ even in $x$, and $Hf(x)=\frac1\pi\,\mathrm{p.v.}\!\int \frac{f(y)}{x-y}\,dy$. Put $\tau=T-t$, $X=x/\tau^{c}$ and

$$\omega=\tau^{-1}W(X),\qquad \theta=\tau^{c-2}\Theta(X),\qquad u=\tau^{c-1}U(X).$$

A **profile** is a triple $(W,\Theta,c)$ with

$$W+(cX+U)W_X=\Theta_X,\qquad (cX+U)\Theta_X=(c-2)\Theta,\qquad U_X=HW,\ U(0)=0, \tag{1.1}$$

normalized by $\Theta(X)=X^2+O(X^4)$.

### 1.2 The linearized operator

Let $\sigma=-\log\tau$. Perturbing by $\omega=\tau^{-1}w(X,\sigma)$, $\theta=\tau^{c-2}\vartheta(X,\sigma)$ at fixed $c$ gives $\partial_\sigma(f,\Phi)=\mathcal L_W(f,\Phi)$ with

$$\mathcal L_W(f,\Phi)=\Big(-f-(cX+U)f_X-U_f\,W_X+\Phi_X,\ \ (c-2)\Phi-(cX+U)\Phi_X-U_f\,\Theta_X\Big), \tag{1.2}$$

where $(U_f)_X=Hf$, $U_f(0)=0$. An eigenvalue $\mu$ gives the exact solution $\tau^{-1-\mu}f(x/\tau^c)$ of the linearized equation, which grows relative to the profile when $\operatorname{Re}\mu>0$.

### 1.3 Notation and spaces

Write $X=e^s$ and $'=d/ds$. Fix $\beta=\frac14$, $k=\frac2\pi$ and

$$\omega_0(s)=X(1+4X^2)^{-5/8},\qquad \|h\|=\operatorname*{ess\,sup}_{s\in\mathbb R}\frac{|h(s)|}{\omega_0(s)},\qquad \mathbf X=\{h:\|h\|<\infty\}.$$

$\mathbf X_{\mathbb C}$ is the complexification. For $h\in\mathbf X_{\mathbb C}$ set

$$\ell(h)=\tfrac4\pi\int_{\mathbb R}h\,ds,\quad K(r)=-\frac{e^r}{\pi}\log\Big|\frac{1+e^r}{1-e^r}\Big|,\quad D=K+k,\quad (K*h)(s)=\int K(r)h(s+r)\,dr .$$

Then $U_h/X=K*h=D*h-\frac12\ell(h)$. For $W\in\mathbf X$ define

$$c=-2+\ell(W),\quad a=c-2,\quad V=c+K*W=\tfrac a2+Z,\quad Z=D*W,$$
$$P(s)=\exp\Big(s+\int_{-\infty}^s\big(\tfrac aV-2\big)dt\Big),\qquad Q=\frac{aP}{V}. \tag{1.3}$$

With $\Theta=XP$ and $U=X(V-c)$, equations (1.1) for $X>0$ become $W+VW'=Q$ together with (1.3).

**Naming.** $U_f$ is the physical velocity and $u=K*f=U_f/X$ is the velocity ratio, with $u(-\infty)=-\frac12\ell(f)$. The two are never denoted by the same letter.

### 1.4 The spectral class

$$\mathcal E=\big\{(f,\Phi):\ f \text{ odd},\ f|_{X>0}\in\mathbf X_{\mathbb C},\ \Phi\text{ even},\ \Phi/(XP^*)\text{ bounded as }X\to0\big\}, \tag{1.4}$$

with $f,\Phi$ locally absolutely continuous on $(0,\infty)$ and (1.2) read almost everywhere there. The class contains every pair with $f|_{X>0}\in\mathbf X_{\mathbb C}$ and $\Phi$ even, $C^{1,1}$ near $0$, $\Phi(0)=0$. Lemma 10 shows that the last condition in (1.4) is automatic for the eigenvalues treated here.

An eigenvalue $\mu$ is **algebraically simple in** $\mathcal E$ if its eigenspace in $\mathcal E$ is one-dimensional and $(\mathcal L-\mu)(f_2,\Phi_2)=(f,\Phi)$ has no solution in $\mathcal E$ for the eigenvector $(f,\Phi)$.

### 1.5 Symmetry modes and the index

| $\mu$ | Mode $(f,\Phi)$ | Origin |
|---|---|---|
| $0$ | $(XW_X,\ X\Theta_X-\Theta)=(W',X(Q-P))$ | spatial dilation |
| $c/2-1$ | $(W_X,\Theta_X)$, velocity anchored at $0$ | translation in $x$ (opposite parity) |
| $c-2$ | $(0,1)$ | constant shift of $\theta$ |
| $1$ | $(W+cXW_X,\ cX\Theta_X-(c-2)\Theta)$ | translation in $t$ |
| $c$ | $(W_X,\Theta_X)$, velocity not anchored | translation in $x$ (opposite parity) |

$\operatorname{ind}(B)$ denotes the number of eigenvalues of $\mathcal L_{W^*}$ in $\mathcal E$ with $\operatorname{Re}\mu>0$, counted with algebraic multiplicity, other than the five values in the table. This is the Morse index of non-symmetry unstable modes.

### 1.6 Prior work

Finite-time blow-up from smooth data for the Hou-Luo model was proved in [1]. Asymptotically self-similar blow-up, with reference exponent $2.99870$ within $6\cdot10^{-5}$ (called $B_0$ in this repository), was proved with computer assistance in [2]. Existence of smooth exact self-similar profiles was proved in [3], without locating the unstable branches studied here. Unstable self-similar solutions of three other model families (CCF, IPM and Boussinesq) were computed numerically in [4].

Two earlier releases by the author are used and have different status.

- **Numerical precursor [5].** It computes the branches $B_1$ to $B_8$ and their approximate growth rates. It contains no existence or spectral proof. The branches and approximate eigenvalues considered here were first found there.
- **Rigorous $B_1$ companion [6].** It is a computer-assisted proof of existence, smoothness, positivity and local uniqueness of $B_1$. The $B_1$ part of Theorem 2 is imported from it. It leaves the unstable eigenvalue of $B_1$ numerical.

What is new here is the certification of the profiles $B_2$ and $B_3$ and of the four eigenvalues in Theorems 1, 3 and 4.

---

## 2. Results

All decimal intervals are outward rounded.

> **Theorem 1 (instability of $B_1$).** Let $W^*_1$ be the profile of Theorem 2 for $B_1$. The operator $\mathcal L_{W_1^*}$ has a real eigenvalue
> $$\lambda_1(B_1)\in[0.373846860274966,\ 0.373846860278541]\subset(0,1).$$
> It is algebraically simple in $\mathcal E$. Its eigenfunction $(f,\Phi)$ is nontrivial, $f$ is odd, $\Phi$ is even, both are in $C^\infty(\mathbb R)$, and $\Phi=X^2+O(X^4)$. Its distance from each of $0,\ c/2-1,\ c-2,\ 1,\ c$ is at least $0.0738$. Hence $\operatorname{ind}(B_1)\ge1$. In the fixed-point formulation (4.2), $f$ is the only solution within distance $10^{-7}$ of $\bar f$ in $\mathbf X$.

> **Theorem 2 (whole-line profiles).** For $j=1,2,3$ there are explicit piecewise polynomial functions $\bar W_j$, supported in $[0,e^{U_j}]$, and a solution $W^*_j$ of (1.1) on all of $\mathbb R$ with
>
> | | norm | radius: $\|W_j^*-\bar W_j\|\le$ | $c_j\in$ | unique in radius |
> |---|---|---:|---|---:|
> | $B_1$ | $\mathbf X$ | $1.3\cdot10^{-16}$ | $[2.447674694067242,\ 2.447674694067244]$ | $10^{-6}$ |
> | $B_2$ | $\mathbf X$ | $1.41595\cdot10^{-12}$ | $[2.286764842246528,\ 2.286764842254920]$ | $10^{-7}$ |
> | $B_3$ | $\mathbf X_\alpha$ (Section 7.2) | $6.3328\cdot10^{-11}$ | $[2.210916421721171,\ 2.210916422096460]$ | $10^{-8}$ |
>
> Each $W^*_j$ is positive for $X>0$, its odd extension is in $C^\infty(\mathbb R)$, and $\Theta^*_j$ is even, in $C^\infty(\mathbb R)$, with $\Theta_j^*=X^2+O(X^4)$. "Unique" means the only zero of $W-G(W)$ in the closed ball about $\bar W_j$ of the stated radius. The three profiles are distinct.

> **Theorem 3 (double instability of $B_2$).** The operator $\mathcal L_{W_2^*}$ has two real eigenvalues
> $$\lambda_1(B_2)\in[0.573931882722404,\ 0.573931954972756],\qquad \lambda_2(B_2)\in[0.226765605619888,\ 0.226765637766138].$$
> Then $1>\lambda_1(B_2)>\lambda_2(B_2)>0$ and $\lambda_1-\lambda_2>0.347166$. Each is algebraically simple in $\mathcal E$, has a nontrivial $C^\infty$ eigenfunction as in Theorem 1, and has distance at least $0.0599$ from each of the five symmetry values. Hence $\operatorname{ind}(B_2)\ge2$. The uniqueness radii in (4.2) are $10^{-7}$ in $\mathbf X$ for the first and $10^{-4}$ in the norm of Section 7.3 for the second.

> **Theorem 4 (instability of $B_3$).** Let $W_3^*$ be the profile of Theorem 2 for $B_3$. The operator $\mathcal L_{W_3^*}$ has a real eigenvalue
> $$\lambda_1(B_3)\in[0.662118739234480,\ 0.662143376655012]\subset(0,1).$$
> It is algebraically simple in $\mathcal E$. Its eigenfunction $(f,\Phi)$ is nontrivial, $f$ is odd, $\Phi$ is even, both are in $C^\infty(\mathbb R)$, and $\Phi=X^2+O(X^4)$. Its distance from each of $0,\ c/2-1,\ c-2,\ 1,\ c$ is at least $0.337856$. Hence $\operatorname{ind}(B_3)\ge1$. In (4.2), $f$ is the only solution within distance $9.999999\cdot10^{-6}$ of $\bar f$ in $\mathbf X$.

The index 1 in $\lambda_1(B_j)$ is a label. No theorem says that it is the largest eigenvalue.

---

## 3. The kernel

Let $x_*\in(0,1)$ solve $x_*\operatorname{artanh}x_*=1$, and let $A_K(x)=-\frac1\pi[(1+x)\log(1+x)+(1-x)\log|1-x|]$, so that $K(r)=\frac{d}{dr}A_K(e^r)$. Define

$$L=\frac{\Gamma(\beta/2)}{\sqrt\pi\,\Gamma((1+\beta)/2)},\quad C_D=\frac{k}{x_*},\quad K_\beta=\frac{\cot(\pi\beta/2)}{1-\beta},\quad \varepsilon_D=\int D^-,\quad \kappa=\tfrac L2+\varepsilon_D\sup\omega_0 .$$

**Lemma 1.** For $h\in\mathbf X_{\mathbb C}$ with $\|h\|\le1$:

1. $|\ell(h)|\le L$.
2. $|D*h|\le\min(C_DX,\kappa)$.
3. $|K*h|\le\min(\kappa,\ K_\beta2^{-1-\beta}X^{-\beta})$.
4. $|\ell(h)+K*h|\le\min(\hat a,\ \frac L2+C_DX)$, where $\hat a=L+2\varepsilon_E\sup\omega_0$ and $\varepsilon_E=\int(K+2k)^-$.
5. $|(K*h)(s+\eta)-(K*h)(s)|\le\min\big(\sup\omega_0\,M_K(\eta),\ e^{s+\eta}M_{K,1}(\eta)\big)$ for $\eta>0$, where $M_K(\eta)=\int|K(r-\eta)-K(r)|dr$ and $M_{K,1}(\eta)=\int|K(r-\eta)-K(r)|e^rdr$. Both moduli increase with $\eta$, and $M_K$ is concave.

*Proof.*
(1) $\frac4\pi\int\omega_0\,ds=\frac4\pi\int_0^\infty(1+4X^2)^{-5/8}dX=L$.

(2) With $y=e^r$, a primitive of $D(r)e^r\,dr$ is $\frac1\pi G_D(y)$, $G_D(y)=y-\frac{y^2-1}2\log\left|\frac{1+y}{1-y}\right|$. It vanishes at $0$ and $\infty$, increases up to $x_*$ and then decreases, and $G_D(x_*)=1/x_*$. So $\int|D|e^rdr=\frac{2}{\pi x_*}=C_D$, and $\omega_0(s+r)\le Xe^r$ gives the first bound. For the second, $K\le0$ gives $|D|\le k1_{r<0}+D^-$, because $D\le 0$ for $r>0$ and $D^+\le k$. Hence $|D*h|\le k\int\omega_0+\varepsilon_D\sup\omega_0=\kappa$.

(3) $|K*h|\le\int|K(r)|\omega_0(s+r)dr=k\int\omega_0-D*\omega_0\le\kappa$. Also $\omega_0\le2^{-1-\beta}X^{-\beta}$, and expanding the logarithm on both half lines,
$$\int|K|e^{-\beta r}dr=\frac4\pi\sum_{j\ \mathrm{odd}}\frac1{j^2-(1-\beta)^2}=\frac{\tan(\pi(1-\beta)/2)}{1-\beta}=K_\beta .$$

(4) $\ell(h)+K*h=\frac12\ell(h)+D*h$ gives the second bound. Also $\ell(h)+K*h=E*h$ with $E=K+2k$, and $\int|E|\omega_0(s+r)dr=\int E\,\omega_0+2\int E^-\omega_0\le L+2\varepsilon_E\sup\omega_0$, since $\int K\omega_0\le0$.

(5) $(K*h)(s+\eta)-(K*h)(s)=\int[K(r-\eta)-K(r)]h(s+r)dr$. Bound $\omega_0(s+r)$ by its supremum, or by $e^{s+r}$. For the properties of the moduli: $K$ decreases on $r<0$ and increases on $r>0$, so $K(r-\eta)-K(r)$ changes sign once in $(0,\eta)$, at $r_c(\eta)$, with $0<r_c'<1$. Then $M_K'=-2K(r_c)-k$ is positive, because $K(r_c)<-k$, and decreasing. Similarly $M_{K,1}'=ke^\eta G_D(e^{r_c-\eta})-2e^{r_c}D(r_c)>0$, because $D(r_c)<0$. $\square$

The numbers $x_*$, $r_c$ and the zeros of $E$ are enclosed by sign changes in Arb.

---

## 4. Fixed-point formulation

### 4.1 Profiles

On the set where $a>0$, $\inf V>0$ and $1/c>\beta$, let $G(W)$ be the solution, bounded in $\mathbf X$, of
$$VG'+G=Q . \tag{4.1}$$

**Lemma 2.** $G$ maps this set into $\mathbf X$. If $W=G(W)$, then $W$ and $\Theta=XP$ satisfy (1.1) for $X>0$, with $W>0$.

*Proof.* The integrand in (1.3) is $-2Z/V=O(X)$ by Lemma 1(2), so $P=X(1+O(X))$ and $Q=O(X)$. Hence $G=\int_{-\infty}^s e^{-\int_t^s1/V}Q/V\,dt=O(X)$. At $+\infty$, $V-c=O(X^{-\beta})$ by Lemma 1(3), so $P=O(X^{-2/c})$ and $e^{-\int1/V}=O(X^{-1/c})$ with $1/c>\beta$. So $G\in\mathbf X$. If $W=G(W)$, then (4.1) and (1.3) are (1.1). $W>0$ because $Q>0$. $\square$

### 4.2 Eigenpairs

Fix $W$ as above. For $f\in\mathbf X_{\mathbb C}$ with $\operatorname{Re}\mu>0$, $\mu=\ell(f)$, $u=K*f$, let $z$ and $\mathcal G$ be the solutions bounded at $-\infty$ of
$$Vz'+\mu z=-\frac{a u}{V},\qquad V\mathcal G'+(1+\mu)\mathcal G=(a-\mu)\frac PV z-\frac{2Q-W}{V}u . \tag{4.2}$$
Write $\mathcal G=\mathcal G(f;W)$ and $\mathcal F(f;W)=f-\mathcal G(f;W)$. No derivative of $W$, $f$ or $z$ appears.

**Lemma 3.** (i) $z$ is bounded, $z=1+O(X)$ at the origin, and $\mathcal G(f;W)\in\mathbf X_{\mathbb C}$. (ii) Let $W=W^*$ be a fixed point of $G$. If $f=\mathcal G(f;W^*)$, then $f\ne0$ and $(f,\Phi)$ with $\Phi=XP^*z$ satisfies $\mathcal L_{W^*}(f,\Phi)=\mu(f,\Phi)$ for $X>0$.

*Proof.* (i) Put $\zeta=z-1$. Since $u=D*f-\mu/2$ and $V=a/2+Z$,
$$V\zeta'+\mu\zeta=-\frac{\mu Z+a\,D*f}{V}=O(X). \tag{4.3}$$
So $\zeta=O(X)$. The source of the second equation in (4.2) is $O(X)$, hence $\mathcal G=O(X)$. At $+\infty$ the source is $O(X^{-2\beta})$ and the homogeneous factor decays like $X^{-(1+\operatorname{Re}\mu)/c}$ with $(1+\operatorname{Re}\mu)/c>\beta$.

(ii) $\ell(f)=\mu\ne0$, so $f\ne0$. By the first equation and $P^{*\prime}=Q^*-P^*$,
$$P^*z'=-\frac{\mu P^*}{V^*}z-\frac{Q^*}{V^*}u,\qquad (a-\mu)\frac{P^*}{V^*}z=Q^*z-\frac{\mu P^*}{V^*}z .$$
At the fixed point $W^{*\prime}=(Q^*-W^*)/V^*$. Inserting both in (4.2) gives $V^*f'+(1+\mu)f=Q^*z+P^*z'-W^{*\prime}u$. Since $\Phi_X=P^*z+(P^*z)'=Q^*z+P^*z'$ and $U_fW_X=uW'$, this is the first component of $\mathcal L(f,\Phi)=\mu(f,\Phi)$. Multiplying the first equation of (4.2) by $XP^*$ gives the second component. $\square$

The identity $W'=(Q-W)/V$ is used at $W^*$ only. It fails at the numerical center.

---

## 5. The contraction argument

Let $\mathbf Y$ be $\mathbf X$ with an equivalent norm. Let $\Pi$ be interpolation, affine in $X$, at $0$ and at nodes $s_1<\dots<s_N$, extended by zero for $s>s_N$. Let $T_0$ be bounded on $\mathbf Y$ with continuous range, $M=\Pi T_0|_{\operatorname{ran}\Pi}$, and $B$ any $N\times N$ matrix. Put
$$A=I+B\Pi T_0,\qquad E_0=I-B(I-M).$$

**Lemma 4.** (i) $I-A(I-T_0)=E_0\Pi T_0+A(I-\Pi)T_0$.
(ii) *(Neumann)* If $\|E_0\|\le\delta<1$ in the nodal maximum norm, then $B_*=(I-M)^{-1}=(I-E_0)^{-1}B$ exists. With $A_*=I+B_*\Pi T_0$ one has $I-A_*(I-T_0)=A_*(I-\Pi)T_0$, and $\|(B_*-B)x\|\le\frac{\delta}{1-\delta}\|Bx\|$ in the nodal norm. If $E_0$ has norm at most $\delta$ from the nodal norm to $\mathbf X$, the same bound holds with the left side measured in $\mathbf X$.

*Proof.* (i) Expand and use $\Pi T_0\Pi T_0=M\Pi T_0$. (ii) $B(I-M)=I-E_0$ is invertible, and the matrices are square, so $B$ and $I-M$ are invertible and the formula for $B_*$ follows. Then use (i) with $E_0=0$. Finally $B_*-B=E_0(I-E_0)^{-1}B$. $\square$

**Proposition 5.** Let $F(f)=f-\Gamma(f)$ on the closed ball $\bar B(\bar f,r_*)\subset\mathbf Y$, with $\Gamma$ continuously differentiable. Suppose that for all $f$ in the ball
$$\|AF(\bar f)\|\le Y_0,\qquad \|I-A(I-D\Gamma(\bar f))\|\le Z_0+Z_1,\qquad \|A(D\Gamma(f)-D\Gamma(\bar f))\|\le Z_2\|f-\bar f\| .$$
If $0<r_0\le r_*$ and $p(r_0)=Y_0+(Z_0+Z_1-1)r_0+Z_2r_0^2<0$, then $F$ has exactly one zero $f^*$ in $\bar B(\bar f,r_0)$, and $I-D\Gamma(f^*)$ is invertible. If $r_0\le\rho\le r_*$ and $Z_0+Z_1+Z_2\rho<1$, then $f^*$ is the only zero in $\bar B(\bar f,\rho)$. For $\rho<r_0$ the last inequality alone gives at most one zero in $\bar B(\bar f,\rho)$, and does not assert that $f^*$ lies there.

*Proof.* $N(f)=f-AF(f)$ has $\|DN(f)\|\le Z_0+Z_1+Z_2\|f-\bar f\|$. By $p(r_0)<0$ it maps the $r_0$ ball into itself and contracts, since $Z_0+Z_1+Z_2r_0<1$. So $AF$ has one zero there. The bound $\|I-A(I-D\Gamma(\bar f))\|<1$ makes $A$ surjective. $A$ is the identity plus a finite rank operator, hence Fredholm of index $0$, so $A$ is bijective and $F(f^*)=0$. Next, $\|I-A(I-D\Gamma(f^*))\|<1$ and the bijectivity of $A$ give the invertibility. For the last claims, zeros of $F$ are fixed points of $N$, and $N$ is Lipschitz with constant less than $1$ on the convex ball of radius $\rho$, so that ball contains at most one zero. If $\rho\ge r_0$, it contains $\bar B(\bar f,r_0)$ and hence $f^*$. $\square$

$T_0$ is $D\Gamma$ at the center. For eigenpairs $T_0=D_f\mathcal G(\bar f;\bar W)$ while $\Gamma=\mathcal G(\cdot;W^*)$. The difference is an additional part of $Z_1$ (Section 8).

---

## 6. Structure of the derivative and the interpolation error

For a direction $h$ write $\nu=\ell(h)$, $v=K*h=v_D-\frac\nu2$, $v_D=D*h$. Lower case $p,q,w,g,\gamma$ are $P,Q,W,G(W),\mathcal G$ divided by $X$.

**Lemma 6 (triangular form).** (i) *Eigenpairs.* Let $y=D_fz[h]$, $g_h=D_f\mathcal G[h]$, $T=(1-\frac\mu a)G(W)$, and $g_h=X(ty+\delta)$ with $t=T/X$. Then
$$y'=-\frac\mu Vy-\frac{Z/V+\zeta}{V}\,\nu-\frac a{V^2}v_D,\qquad
\delta'=-\Big(1+\frac{1+\mu}V\Big)\delta+\Big[\frac{tz-pz/V-\gamma}{V}-\frac b2\Big]\nu+b\,v_D,$$
$$b=\frac{at-2q+w}{V^2}. \tag{6.1}$$
(ii) *Profiles.* Here $c$ varies with $W$, so the variation of $V$ is $\nu+K*h=v+\nu=v_D+\frac\nu2$. Let $m=D\log P[h]$, $DG[h]=X(gm+\delta)$. Then
$$m'=\frac{\nu Z}{V^2}-\frac{a}{V^2}v_D,\qquad
\delta'=-\Big(1+\frac1V\Big)\delta+\Big[\frac{q/a-g}V+\frac b2\Big]\nu+b\,v_D,\qquad b=\frac{(1+a)g-2q}{V^2}. \tag{6.2}$$

*Proof.* (i) Differentiating (4.2) gives
$$Vy'+\mu y=-\frac{av}V-\nu z,\qquad Vg_h'+(1+\mu)g_h=(a-\mu)\frac PVy-\nu\Big(\frac PVz+\mathcal G\Big)-\frac{2Q-W}Vv .$$
Because $VT'+T=(a-\mu)P/V$, one has $V(Ty)'+(1+\mu)Ty=(a-\mu)\frac PVy+T(Vy'+\mu y)$. Subtract, then insert $v=v_D-\nu/2$ and $V=a/2+Z$. (ii) is the same computation for (4.1), with $m'=\nu/V-a(v+\nu)/V^2$. $\square$

The $y$ and $\delta$ equations in (6.1) and the $\delta$ equation in (6.2) are scalar transport equations $x'=-r(x-\hat x)$ with positive damping $r$ and target $\hat x$. On each short cell, $r$ and $\hat x$ are enclosed by intervals valid on the whole cell. With $E$ enclosing $\exp(-\int r)$ over the cell, the end interval is $E\,x_{\mathrm{in}}+(1-E)\,\hat x$, computed with these whole-cell coefficient ranges and not with coefficient values at the endpoint. Every intermediate value then lies in the convex hull of the initial interval and this end interval. The $m$ equation in (6.2) has no damping and is treated separately, by an additive update: the end interval is the initial interval plus the cell length times the whole-cell range of $m'$, and the same hull contains all intermediate values. Exact limits at the origin are
$$\gamma(-\infty)=\frac{4(c+\mu)}{c(c+2\mu)},\qquad \frac{g_h}X(-\infty)=-\frac{4\nu}{(c+2\mu)^2},\qquad \frac{DG[h]}{X}(-\infty)=-\frac{4\nu}{c^2}. \tag{6.3}$$

**Lemma 7 (interpolation error).** Let $F$ denote $g_h$ or $DG[h]$. Then $F_X=R-c_bv$ with $c_b=(2q-w)/V^2$ (for profiles, $w$ is replaced by $g$ and $v$ by $v+\nu$, which has the same oscillation), where $R$ is linear in $(y,\delta,\nu)$ or $(m,\delta,\nu)$. Set $S=R'-c_b'v$, which by (6.1) or (6.2) contains no derivative of $v$. On a panel of physical width $\Delta X$ and logarithmic width $H$, at fractional position $t\in[0,1]$,
$$|F-\Pi F|\le4t(1-t)\,\frac{\Delta X}4\Big\{\bar H\sup|S|+\big(\sup|c_b|+H\sup|c_b'|\big)\,\mathrm{osc}\Big\},\qquad \bar H=\min\Big(H,\frac{e^H-1}2\Big),$$
$$\mathrm{osc}=\min\big(\sup\omega_0\,M_K(\bar H),\ X_rM_{K,1}(H),\ 2C_DX_r\big)\|h\| .$$

*Proof.* With $X=X_l+t\Delta X$ and $\xi$ uniform on $[0,1]$, the linear interpolation error equals $t(1-t)\Delta X$ times the mean of $F_X(X_l+\xi t\Delta X)-F_X(X+\xi(1-t)\Delta X)$. The paired points have mean physical distance $\Delta X/2$, so mean logarithmic distance at most $\bar H$. For a pair $s_1<s_2$, freeze $v$ at $s_1$:
$$F_X(s_2)-F_X(s_1)=\int_{s_1}^{s_2}S\,ds+\int_{s_1}^{s_2}c_b'\,(v-v(s_1))\,ds-c_b(s_2)\,(v(s_2)-v(s_1)),$$
where $S$ is evaluated with the true $v$. The last two terms are bounded by $(\sup|c_b|+H\sup|c_b'|)$ times the oscillation. Jensen's inequality for the concave $M_K$ gives the first entry of the minimum. The others are uniform. $\square$

For eigenpairs the coefficients are, with $r_d=1+(1+\mu)/V$,
$$R=c_yy+c_d\delta+c_\nu\nu,\quad c_y=\frac{(a-\mu)p/V-(1+\mu)t}V,\quad c_d=-\frac{1+\mu}V,\quad c_\nu=-\frac{pz}{V^2}-\frac\gamma V,$$
$$S=\Big(c_y'-\frac\mu Vc_y\Big)y+(c_d'-r_dc_d)\delta+\Big(c_\nu'-c_y\tfrac{Z/V+\zeta}V+c_d\Big[\tfrac{tz-pz/V-\gamma}V-\tfrac b2\Big]+\tfrac{c_b'}2\Big)\nu+\Big(c_db-\tfrac{a c_y}{V^2}-c_b'\Big)v_D .$$
The signed $\nu$ coefficient, including the $\nu$ parts of $y$ and $\delta$, is formed before absolute values are taken. These identities are verified symbolically in `verification/symbolic_check.py`.

**The two unbounded ends.** On $(0,X_1]$ the error is at most $2X\sup_{X\le X_1}|F/X-\lim|$, which (6.3) and the stationary form of (6.1) make $O(X_1^2)$. On $(s_N,\infty)$, $\Pi F=0$, and the error is $|F|$. It is bounded by comparison, with damping at least $(1+\mu)/V-\beta>0$, respectively $1/V-\beta>0$. There $P/\omega_0$ decays at least like $e^{-(s-s_N)/2}$.

---

## 7. Composition with $A$

### 7.1 Hat averages

Let $\phi_j$ be the hats of $\Pi$, $m_j=\int\phi_jds$, and let $h$ be supported in $[s_1,s_N]$ with $|h|\le e_i\,\omega_0$ on panel $i$. Put $b_j=m_j^{-1}\int\phi_jh\,ds$ for $j\ge2$, $b_1=0$, and $\rho=h-\sum_jb_j\phi_j$. Then
$$Ah=h+(B-I)b+E_0b+B\Pi T_0\rho . \tag{7.1}$$
Indeed $BMb=b-B(I-M)b-(I-B)b$. Absolute values are taken after subtracting $I$. That is the gain over the direct bound.

**Lemma 8.** (i) If $|h|$ on a panel of logarithmic width $H$ has the form $4t(1-t)e$, then $\int\phi_j|h|ds\le\frac{e^H-1}3e$ on that panel.
(ii) $\ell(\rho)=\ell(\phi_1h)$.
(iii) For $j\ge2$, $\left|\int\phi_j(h-b_j)D(\cdot-s)\right|\le\sup_{\operatorname{supp}\phi_j}|h|\cdot\Delta_j(s)$, where $\Delta_j(s)=\int\phi_j|D(\cdot-s)-D_j|$ and $D_j$ is the $\phi_j$-mean. If $s$ is separated from the support, $\Delta_j\le\frac{m_j}2\operatorname{osc}D$. In general, with $H$ the length of the support, $0<H\le2$,
$$\Delta_j\le\frac{4H}\pi\Big[e^H\Big(1+\frac H2\Big)+(e^H-1)\log\frac2H\Big],$$
and for $H<0.6$ also
$$\Delta_j\le\frac1\pi\Big[\sqrt{2Hm_j}+m_je^HH\Big(\log\frac2H+\frac12\Big)\Big].$$

*Proof.* (i) $ds\le(e^H-1)dt$ and $\int_0^14t^2(1-t)dt=\frac13$. (ii) $\ell(\phi_j(h-b_j))=0$ for $j\ge2$.

(iii) Since $\int\phi_j(D-D_j)=0$, the left side is $|\int\phi_jh(D-D_j)|$. For separated sets, the mean absolute deviation is at most the standard deviation, which is at most half the oscillation. For the rest use $\pi(D(r)-k)=e^r\log\tanh(|r|/2)$ and write it as $\Lambda+\mathcal R$ with $\Lambda=\log(|r|/2)$.

*Second bound, $s$ in the support.* Let $c_0$ be the mean of $\Lambda$ under the uniform law on the support. If $s$ divides it in fractions $p,1-p$, the uniform variance of $\Lambda$ is $1+p(1-p)\log^2\frac p{1-p}\le2$, because $|\log t|\le|t-1|/\sqrt t$. As $0\le\phi_j\le1$, the $\phi_j$-variance satisfies $m_j\operatorname{Var}_j\Lambda\le\int\phi_j(\Lambda-c_0)^2\le2H$, so $\int\phi_j|\Lambda-\Lambda_j|\le\sqrt{m_j\cdot2H}$. Next, $e^{-\eta}\le\tanh(\eta)/\eta\le1$ gives $|\mathcal R|\le e^HH(\log\frac2H+\frac12)$ for $|r|\le H<2/e$, and the mean absolute deviation of $\mathcal R$ is at most $\sup|\mathcal R|$.

*First bound, $s$ in the support.* Subtract the constant $k+\frac1\pi\log\frac H2$, integrate absolute values on both sides of $s$, and double for centering.

*$s$ outside the support.* On $r>0$, $D(r)=-k\sum_{i\ge1}\frac{e^{-2ir}}{2i+1}$, and on $r<0$, $D(r)=k-k\sum_{i\ge0}\frac{e^{(2i+2)r}}{2i+1}$. So for two points of the support, $|D(s_1'-s)-D(s_2'-s)|$ decreases as $s$ moves away. Variance and mean absolute pair difference are averages of such quantities. The bounds at the nearer endpoint therefore hold. $\square$

The response of $B\Pi T_0$ to $\rho$ is propagated through (6.1) or (6.2) by the signed matrices $B\,\mathrm{El}$, $B\,C$ and $B\,\mathcal T$ (nodal responses to $\nu$, and to unit increments of the first and second unknown). Absolute values are taken after these products. Contributions of $h$ on the two open rays use the direct bound: $|D|\le k1_{r<0}+D^-$ integrated panel by panel.

### 7.2 Localized weights

Let $\alpha:\mathbb R\to[\alpha_0,1]$ be a step function, $\alpha=\alpha_0+\sum_l\eta_l1_{[l_l,r_l]}$ with $\eta_l>0$ and $\alpha_0+\sum\eta_l=1$, and let $\|h\|_\alpha=\operatorname{ess\,sup}|h|/(\omega_0\alpha)$. Then $\|h\|\le\|h\|_\alpha\le\alpha_0^{-1}\|h\|$.

**Lemma 9.** Let $\|h\|_\alpha\le1$ and let $h_l$ be a function with $|h_l|\le\omega_01_{[l_l,r_l]}$. Then $h$ is a combination of one function of the unit ball of $\mathbf X$ with coefficient $\alpha_0$ and functions $h_l$ with coefficients $\eta_l$. For $s\le b<l_l$, with $\Lambda_l=r_l-l_l$,
$$|D*h_l(s)|\le\sup\omega_0\,\Lambda_l\,|D(l_l-b)|,\qquad |D*h_l(s_1)-D*h_l(s_2)|\le\sup\omega_0\,|s_1-s_2|\,|D(l_l-b)|\quad(s_1,s_2\le b),$$
and for all $s$, $|D*h_l(s)|\le\sup\omega_0(k\Lambda_l+\varepsilon_D)$.

*Proof.* Multiply $h$ by $\alpha_0/\alpha$ and $\eta_l1_{[l_l,r_l]}/\alpha$. $|D|$ decreases on $r>0$, which gives the first bound. For the second let $s_1<s_2$. Then $D(s'-s_2)<D(s'-s_1)<0$ on the layer, and the integral of the difference telescopes to at most $\int_{l_l-s_2}^{l_l-s_1}|D|$. The third uses $|D|\le k1_{r<0}+D^-$. $\square$

Outputs are divided by the minimum of $\alpha$ on each panel.

- **$B_3$** uses $\alpha_0=0.15$ and heights $0.08,0.12,0.23,0.42$ on $[-1.4,3]$, $[-1.08,-0.2]$, $[-0.93,-0.32]$, $[-0.845,-0.43]$, with the exact inverse $B_*$ of Lemma 4(ii). There $\delta=0.00164<1$.
- **The second mode of $B_2$** uses $\alpha_0=0.02$ and 49 nested layers of height $0.02$ (listed in the certificate), in the norm of Section 7.3.

### 7.3 The moment norm

For the second mode of $B_2$ let
$$\|h\|_{\mathrm{mom}}=\max\Big(\|h\|_\alpha,\ 512\,|\ell(h)|\Big).$$
Since $\alpha_0^{-1}=50<512L<1518$, one has $\|h\|\le\|h\|_{\mathrm{mom}}\le512L\|h\|$. So this is an equivalent norm on $\mathbf X$. On its unit ball $|\nu|\le\frac1{512}$, which replaces $|\nu|\le L$ in Sections 6 and 9. The bounds on $v$ keep the full unit ball of $\mathbf X$ or use Lemma 9.

An output $Ah$ needs one more scalar estimate. Let $\ell_{\mathbf N}$ be the row vector $\ell(\phi_j)$. By (7.1) and $\ell(\rho)=\ell(\phi_1h)$,
$$512\,\ell(Ah)=512\Big[\ell_{\mathbf N}Bb+\ell(\phi_1h)+\ell(E_0b)+\ell_{\mathbf N}B\Pi T_0\rho\Big]. \tag{7.2}$$
The term $-Ib$ of $(B-I)b$ cancels against $\ell(\sum b_j\phi_j)$. Each remaining term is bounded as before, and $|\ell(E_0b)|\le L\|E_0b\|$. A bound $\|f^*-\bar f\|_{\mathrm{mom}}\le r_0$ gives $|\ell(f^*)-\ell(\bar f)|\le r_0/512$.

---

## 8. From the numerical center to the true profile

Let $\|W-\bar W\|\le r_p$. Bars denote values at $\bar W$. Put $\Delta V=V-\bar V$ and $d_V=\min(\hat a,\frac L2+\min(C_DX,\kappa))$, so that $|\Delta V|\le r_pd_V$ by Lemma 1(4). The direction $f$ is fixed, so $\mu=\ell(f)$, $u=K*f$, $\nu$ and $v$ **do not change** with $W$. With
$$e_1=\min\Big(2\Big[\frac{\min(C_DX,\kappa)}V+\frac{|\bar Z|d_V}{V\bar V}\Big],\ \frac LV+\frac{\bar ad_V}{V\bar V}\Big),\qquad m_b(s)=\int_{-\infty}^se_1,\qquad \bar C=\frac{\bar P}{\bar V\omega_0},\quad \bar{\mathsf H}=\frac{2\bar Q-\bar W}{\bar V\omega_0}$$
one has
$$|\Delta(a/V)|\le r_pe_1,\qquad \frac{|\Delta(P/V)|}{\omega_0}\le r_pd_C,\quad d_C=\bar C\Big(m_b+\frac{d_V}V\Big)e^{r_pm_b},$$
$$\frac1{\omega_0}\Big|\Delta\frac{2Q-W}V\Big|\le\frac{r_p}V\Big(2(L\bar C+a\,d_C)+1+|\bar{\mathsf H}|d_V\Big). \tag{8.1}$$

*Proof.* Use $a/V=2-2Z/V$ for the first form of $e_1$. This form is $O(X)$, so $m_b$ converges at $-\infty$. $|\Delta\log P|\le r_pm_b$ by integration. The rest is algebra with $1/V-1/\bar V=-\Delta V/(V\bar V)$. $\square$

Subtracting (4.2) and its derivative at $W$ and $\bar W$ gives four exact linear equations. For example
$$V(\Delta z)'+\mu\Delta z=-u\,\Delta(a/V)-\Delta V\,\bar z',\qquad
V(\Delta\mathcal G)'+(1+\mu)\Delta\mathcal G=\Delta\Big[(a-\mu)\frac PVz\Big]-u\,\Delta\frac{2Q-W}V-\Delta V\,\bar{\mathcal G}' .$$
No Taylor remainder is dropped, and $\bar z',\bar{\mathcal G}'$ are bounded from (4.2) at $\bar W$, so no identity for $\bar W'$ is needed. The comparison principle, with (8.1), gives scalar bounds
$$|\Delta\mathcal G(\bar f)|\le r_p\Gamma_1\omega_0,\qquad|\Delta D_f\mathcal G(\bar f)[h]|\le r_p\Gamma_2\omega_0 .$$
- On $(-\infty,-30]$ all sources are dominated by their values at $-30$, so the stationary solution bounds the whole tail.
- On $[s_N,\infty)$, $m_b(s)\le m_b(s_N)+2(s-s_N)$ and $\bar C$ decays like $e^{-(s-s_N)/2}$. The product stays below $\bar C(s_N)(m_b(s_N)+4)$ up to the factors shown.

Composing with $A$ gives $C_W$ and $C_{Wf}$, and
$$Y_0=\|A\|\,\|\bar{\mathcal F}\|+C_Wr_p,\qquad Z_1^{\mathrm{profile}}=C_{Wf}r_p . \tag{8.2}$$

---

## 9. Second derivative

**Eigenpairs.** $z$ and $\mathcal G$ are affine in $f$ at frozen $\mu$. So every second variation carries a factor $\nu$ or $\tilde\nu$. With $z_2,g_2$ the second derivatives in directions $h,\tilde h$,
$$Vz_2'+\mu z_2=-\tilde\nu y-\nu\tilde y,\qquad Vg_2'+(1+\mu)g_2=(a-\mu)\frac PVz_2-\frac PV(\tilde\nu y+\nu\tilde y)-\tilde\nu g_h-\nu g_{\tilde h}. \tag{9.1}$$
The bound is computed for every $f$ in the $r_*$ ball and every $W$ in the $r_p$ ball. On the $r_*$ ball $|z|$ and $|\mathcal G|$ are bounded by their values at $\bar f$ plus $r_*$ times the solution of the difference equation, and $\mu$ is replaced by $\bar\mu-r_*\sup|\nu|>0$ in the damping.

**Profiles.** Differentiating $G'+G/V=Q/V$ twice and taking absolute values gives, for majorants $g_0,g_1,g_2$ of $G,DG,D^2G$ in units of $\omega_0$, the sources
$$\frac{Q}{\omega_0V},\qquad \frac{g_0a_1}{V^2}+\frac{Qc_1}{\omega_0V},\qquad \frac{2g_1a_1}{V^2}+\frac{2g_0a_1^2}{V^3}+\frac Q{\omega_0V}\Big(c_1^2+\frac{L^2}{a^2}+\frac{2a_1^2}{V^2}+m_2\Big)$$
with damping $\frac1V+(\log\omega_0)'$. Here $a_1=\min(\hat a,\frac L2+C_DX)$, $c_1$ bounds $|D\log(Q/V)|$ and $m_2$ bounds $|D^2\log P|$.

In both cases the bounds are uniform in $s$, and $O(\omega_0)$ at both ends. So the pointwise Taylor formula gives differentiability in norm, with Lipschitz derivative. Composition of the panelwise bound with $A$ gives $Z_2$.

---

## 10. The verified inequalities

### 10.1 The centers

$\bar W$, $\bar f$ and $\bar z$ are piecewise polynomials in $X$ on cells of logarithmic width $1/20$ ($1/40$ for $B_3$) covering $[-64,U]$, with $U=240$ for $B_1$ and $U=180$ for $B_2,B_3$. They are linear from $0$ below $e^{-64}$ ($\bar z=1$ there), linear to $0$ on the last cell ($\bar W$, $\bar f$), and $\bar W=\bar f=0$ beyond. Their coefficients are rounded from numerical data, and no accuracy of that data is assumed. $\bar c$ and $\bar\mu$ use exact moments.

**Velocity enclosure.** At the Lobatto points of each cell, $K*\bar W$ and $K*\bar f$ are computed from exact logarithmic moments in the neighbouring cells up to logarithmic distance $0.9$ on each side (18 cells of width $1/20$, or 36 of width $1/40$), and a truncated geometric series with explicit remainder elsewhere. For each ratio $\varrho>0$ the scaled cell $\varrho[X_0,qX_0]$ meets at most one knot. So $X\mapsto\bar W(\varrho X)$ is within `jump` of a polynomial of the degree of the center, and with $\mathrm{Lob}$ the norm of the Lobatto interpolation operator
$$|V-\hat V|\le\mathrm{Lob}\cdot(\text{nodal error})+(1+\mathrm{Lob})\cdot\texttt{jump}\cdot k(U+64+2).$$

**Slope of the velocity.** Section 6 needs $\bar V'$, the derivative at the numerical center only. For $0<\eta<$ half a cell,
$$|\bar V'-\hat V'|\le\frac{2\|\bar V-\hat V\|_\infty}\eta+\|\bar W'\|_\infty M_K(\eta)+\eta\,\|\hat V''\|_\infty , \tag{10.1}$$
by a one-sided secant inside the cell, since $\bar V'=K*\bar W'$. The profile proofs of $B_2$ and $B_3$ use $\eta=10^{-9}$ (`cap/profile/bounds.py`). The eigenpair proofs use $\eta=10^{-10}$ (`bounds.py` or `bounds_local.py` in the `cap/eigen_*` directories). For the eigenpairs, in `cap/eigen_audit.py`, an additional nonnegative correction (including both the interior residual `max_rw` and the `Pbar - Phat` mismatch term) is added to the right side of (10.1), so the exported `Vs_error` simultaneously bounds both $|\bar V'-\hat V'|$ and $|V^{*\prime}-\hat V'|$. For $\lambda_1(B_3)$ the correction is refined in `cap/eigen_b3_1/bonus_slope.py`, which bounds the profile variation cell by cell and uses the smaller of the cellwise and global bounds. The secant length is unchanged there.

**Residuals.** The defects of (4.1) or (4.2) are enclosed as polynomials on each cell. The comparison principle converts them to $\|\bar F\|$, with damping at least $(1+\mu)/V-\beta$ or $1/V-\beta$. The ramp and both rays are included.

### 10.2 Profiles

| | $B_1$ | $B_2$ | $B_3$ |
|---|---:|---:|---:|
| Nodes $N$ | 877 | 1120 | 1749 |
| $\inf V\ge$ on the $10^{-6}$ ball | 0.16713 | 0.08798 | 0.05826 |
| $Y_0$ | 1.0356e-16 | 5.3902e-13 | 2.2372e-11 |
| $Z_0$ | 1.7e-36 | 1.1e-35 | 1e-48 |
| $Z_1$ finite | 3.116e-4 | 7.016e-3 | 3.249e-3 |
| $Z_1$ smooth interpolation | 0.092187 | 0.135666 | 0.200903 |
| $Z_1$ nonlocal | 0.076642 | 0.095786 | 0.088157 |
| $Z_1$ two rays | 1.140e-3 | 1.875e-4 | 1.150e-3 |
| $Z_0+Z_1$ | **0.170280** | **0.238654** | **0.293457** |
| $Z_2$ | 1.6127e5 | 8.8918e5 | 4.9546e7 |
| $r_0$ | 1.3e-16 | 1.41595e-12 | 6.33277e-11 |
| $p(r_0)<$ | -4.30e-18 | -5.39e-13 | -2.21e-11 |

The bound $Z_2$ holds on the ball of radius $10^{-6}$. The certified uniqueness radii $r_*$ are $10^{-6}$, $10^{-7}$, $10^{-8}$, and $p(r_*)<0$ holds with $p(10^{-7})<-6.72\cdot10^{-8}$ for $B_2$ and $p(10^{-8})<-2.08\cdot10^{-9}$ for $B_3$. $B_1$ is imported from the companion $B_1$ existence CAP certificate. $Z_0$ for $B_3$ is a decimal placeholder for $0$ (Lemma 4(ii)).

### 10.3 Eigenpairs

| | $\lambda_1(B_1)$ | $\lambda_1(B_2)$ | $\lambda_2(B_2)$ | $\lambda_1(B_3)$ |
|---|---:|---:|---:|---:|
| Nodes $N$ | 877 | 1120 | 1120 | 1506 |
| Norm | $\mathbf X$ | $\mathbf X$ | $\|\cdot\|_{\mathrm{mom}}$ | $\mathbf X$ |
| $r_p$ | 1.3e-16 | 1.416e-12 | 1.416e-12 | 6.333e-11 |
| $\|\bar{\mathcal F}\|\le$ | 3.13e-17 | 7.08e-15 | 1.62e-13 | 2.14e-14 |
| $\|A\|\le$ | 33.19 | 34.43 | 897.97 | 69.01 |
| $C_W$ | 3825.9 | 6888.9 | 1.35631e6 | 37285.6 |
| $C_{Wf}$ | 67539 | 1.28077e5 | 1.99694e6 | 6.17841e5 |
| $Y_0$ | 4.9841e-13 | 9.7550e-9 | 1.92068e-6 | 2.36130e-6 |
| $Z_0$ | 1.9e-37 | 5.6e-37 | 3.7e-32 | 3.0e-36 |
| $Z_1$ finite | 2.26e-8 | 5.26e-6 | 1.611e-3 | 4.215e-5 |
| $Z_1$ smooth interpolation | 0.072952 | 0.117465 | 0.542281 | 0.258626 |
| $Z_1$ nonlocal | 0.033905 | 0.018398 | 0.204037 | 0.033599 |
| $Z_1$ two rays | 5.77e-4 | 5.54e-6 | 8.25e-6 | 1.194e-5 |
| $Z_1$ profile | 8.79e-12 | 1.82e-7 | 2.83e-6 | 3.913e-5 |
| $Z_0+Z_1$ | **0.107433** | **0.135873** | **0.747939** | **0.292317** |
| $Z_2$ | 7696.1 | 9178.8 | 92.847 | 28113.4 |
| $r_0$ | 6.0307e-13 | 1.21919e-8 | 8.22944e-6 | 4.15743e-6 |
| $p(r_0)<$ | -3.98e-14 | -7.79e-10 | -1.47e-7 | -9.49e-8 |
| $r_*$ | 1e-7 | 1e-7 | 1e-4 | 9.999999e-6 |
| $p(r_*)<$ | -8.91e-8 | -7.65e-8 | -2.23e-5 | -1.90e-6 |
| $Z_0+Z_1+Z_2r_*<$ | 0.10821 | 0.13680 | 0.75723 | 0.57346 |
| Half width of $\lambda$ | $Lr_0$ | $Lr_0$ | $r_0/512$ | $Lr_0$ |

For $\lambda_1(B_3)$ the certificate stores $r_*=0.000009999999999999999998<10^{-5}$, and its $Z_2$ is validated on the ball of radius $10^{-5}$. The table and Theorem 4 use the smaller value $9.999999\cdot10^{-6}$, at which the displayed bounds also hold.

The profile radii are those of 10.2: $1.3\cdot10^{-16}$, $1.41595\cdot10^{-12}\le1.416\cdot10^{-12}$, and $6.33277\cdot10^{-11}\le6.333\cdot10^{-11}$. For $B_3$ the profile ball is certified in $\|\cdot\|_\alpha$, and $\|\cdot\|\le\|\cdot\|_\alpha$ because $\alpha\le1$, so it lies in the $\mathbf X$ ball of radius $r_p$ used here.

### 10.4 Separation from the symmetry values

Lower bounds of $|\lambda-\cdot|$ over the whole enclosures of $\lambda$ and $c$:

| | $0$ | $c/2-1$ | $c-2$ | $1$ | $c$ |
|---|---:|---:|---:|---:|---:|
| $\lambda_1(B_1)$ | 0.373846 | 0.150009 | 0.073827 | 0.626153 | 2.073827 |
| $\lambda_1(B_2)$ | 0.573931 | 0.430549 | 0.287167 | 0.426068 | 1.712832 |
| $\lambda_2(B_2)$ | 0.226765 | 0.083383 | 0.059999 | 0.773234 | 2.059999 |
| $\lambda_1(B_3)$ | 0.662118 | 0.556660 | 0.451202 | 0.337856 | 1.548773 |

### 10.5 Programs

Profiles: the companion $B_1$ existence proof (`cap/b1/`) and `cap/profile/` ($B_2$, $B_3$). Eigenpairs: `cap/eigen_b1/`, `cap/eigen_b2_1/`, `cap/eigen_b2_2/`, `cap/eigen_b3_1/`, executed by `cap/prove_all.sh`, where `eigen_b2_2` uses the files with suffix `_local`, `transport_moment.py`, and `local.py`. The matrices $B$ enter through exact binary mantissas and exponents. The standalone certificate verifier `verification/verify_certificates.py` rechecks the exported decimals, the core radii polynomial at $r_0$, and the inclusion of each real eigenvalue interval in $(0,1)$. It does not recheck the polynomial at $r_*$ or the gaps in 10.4. All five gap checks for each eigenvalue are made by the clean-room verifier `verification/cleanroom_verify.py` and by the production check `extra_checks` in `cap/run.py`, which `cap/checks.py` applies to all certificates. `verification/independent_ode_eigen_check.py` repeats them. None of these scripts proves the entries of tables 10.2 and 10.3, which come from the production programs.

---

## 11. Proofs of the theorems

### 11.1 Smoothness

**Proof of regularity in Theorem 2.** By (4.1), $W^*$ is locally Lipschitz on $[0,\infty)$, and so is its odd extension. Suppose $W^*\in C^{j,\gamma}_{\mathrm{loc}}$, $0<\gamma<1$. Split $W^*$ with a cutoff. The compactly supported part of $HW^*$ is in $C^{j,\gamma}$, and the far part is smooth locally because $W^*=O(X^{-\beta})$. So $V=c+\int_0^1HW^*(\varsigma X)d\varsigma$ is even, positive and in $C^{j,\gamma}_{\mathrm{loc}}$. The function $\Psi=\Theta/X^2=\exp\int_0^1(\frac aV-2)(\varsigma X)\frac{d\varsigma}\varsigma$ is in $C^{j,\gamma}_{\mathrm{loc}}$ with $\Psi(0)=1$. Let $n(X)=\int_0^1(\frac1V-\frac2a)(\varsigma X)\frac{d\varsigma}\varsigma$. Solving (4.1) from the origin,
$$\frac{W^*(X)}X=\int_0^1\varsigma^{2/a}e^{-(n(X)-n(\varsigma X))}\Big(\frac{a\Psi}{V^2}\Big)(\varsigma X)\,d\varsigma ,$$
which is even and in $C^{j,\gamma}_{\mathrm{loc}}$. By (4.1) so is $X(W^*/X)_X$, hence $W^*_X$, and $W^*\in C^{j+1,\gamma}_{\mathrm{loc}}$. Induct on $j$. $\square$

**Regularity of eigenfunctions.** Let $f=\mathcal G(f;W^*)$ with $\mu=\ell(f)>0$. By (4.2) $f'=O(X)$ near the origin and $f'$ is locally bounded on $(0,\infty)$, so $f_X=f'/X$ is bounded on every compact subset of $[0,\infty)$. The odd extension of $f$ is locally Lipschitz on $\mathbb R$. If $f\in C^{j,\gamma}_{\mathrm{loc}}$, then $u=\int_0^1Hf(\varsigma X)d\varsigma$ is even and in $C^{j,\gamma}_{\mathrm{loc}}$. With $n$ as above, which is smooth,
$$z(X)=-\int_0^1\varsigma^{\frac{2\mu}a-1}e^{-\mu(n(X)-n(\varsigma X))}\Big(\frac{au}{V^2}\Big)(\varsigma X)\,d\varsigma,\quad
\frac{f(X)}X=\int_0^1\varsigma^{\frac{2(1+\mu)}a}e^{-(1+\mu)(n(X)-n(\varsigma X))}\Big(\frac{J}{XV}\Big)(\varsigma X)\,d\varsigma,$$
where $J$ is the right side of the second equation in (4.2), and $J/X$ is a smooth combination of $z$ and $u$. Both powers of $\varsigma$ are integrable because $\mu>0$, and $X$-derivatives only add powers of $\varsigma$. So $z$ and $f/X$ are in $C^{j,\gamma}_{\mathrm{loc}}$, and by (4.2) so is $X(f/X)_X$. Hence $f\in C^{j+1,\gamma}_{\mathrm{loc}}$. By induction $f$ and $z$ are smooth. Also $z(0)=1$ and $\Phi=X^2\Psi z=X^2+O(X^4)$. $\square$

### 11.2 Boundedness of $\Phi/(XP^*)$ is automatic

**Lemma 10.** Let $\mu>0$, $\mu\ne a^*$. Let $(f_2,\Phi_2)$ be locally absolutely continuous on $(0,\infty)$ with $f_2\in\mathbf X_{\mathbb C}$ and $(\mathcal L_{W^*}-\mu)(f_2,\Phi_2)=\epsilon(f,\Phi)$, where $\epsilon\in\{0,1\}$ and $(f,\Phi)$ is an eigenvector of the form of Lemma 3. Then $z_2=\Phi_2/(XP^*)$ is bounded as $X\to0$.

*Proof.* Let $u_2=K*f_2$. As in Lemma 3 the equations are, with $\Phi=XP^*z$,
$$V^*z_2'+\mu z_2=-\frac{a^*}{V^*}u_2-\epsilon z,\qquad V^*f_2'+(1+\mu)f_2=(a^*-\mu)\frac{P^*}{V^*}z_2-\frac{2Q^*-W^*}{V^*}u_2-\epsilon\Big(\frac{P^*}{V^*}z+f\Big). \tag{11.1}$$
Let $z_h=\exp(-\mu\int_0^s1/V^*)$ and $e_h=\exp(-(1+\mu)\int_0^s1/V^*)$. Then $z_2=z_b+Cz_h$ with $z_b$ bounded at $-\infty$. Put $T=(1-\frac\mu{a^*})W^*$. From $V^*T'+T=(a^*-\mu)P^*/V^*$ follows the identity
$$V^*(Tz_h)'+(1+\mu)Tz_h=(a^*-\mu)\frac{P^*}{V^*}z_h .$$
Therefore $f_2=f_b+C\,Tz_h+C'e_h$, where $f_b=O(X)$ is the bounded solution with $z_2$ replaced by $z_b$. As $X\to0$, $Tz_h$ is asymptotic to a nonzero multiple of $X^{1-2\mu/a^*}$, since $\mu\ne a^*$ and $W^*/X\to4/c^*$. Also $e_h$ is asymptotic to a nonzero multiple of $X^{-2(1+\mu)/a^*}$. These exponents are distinct and both less than $1$. As $f_2=O(X)$, $C=C'=0$. $\square$

For $\lambda_1(B_1)$ and $\lambda_2(B_2)$ the excluded $\Phi$ behaves like $|X|^{0.3298}$ and $|X|^{0.4185}$. It is continuous and vanishes at $0$, so it must be excluded by an argument and not by inspection. For $\lambda_1(B_2)$ and $\lambda_1(B_3)$ the exponents are $-2.003$ and $-4.279$. At $\mu=a^*$ the excluded mode is $(0,1)$, the shift of $\theta$. This is where the strict separation from $c-2$ is needed.

### 11.3 Algebraic simplicity

**Proposition 11.** Let $f=\mathcal G(f;W^*)$, $\mu=\ell(f)>0$, $\mu\ne a^*$, and suppose $I-D_f\mathcal G(f;W^*)$ is injective on $\mathbf X$. Then $\mu$ is an algebraically simple eigenvalue of $\mathcal L_{W^*}$ in $\mathcal E$.

*Proof.* The operators are real, so injectivity holds on $\mathbf X_{\mathbb C}$. For fixed $\mu$ let $L_\mu h=g$ be the linear map defined by the bounded solutions of
$$V^*\hat z'+\mu\hat z=-\frac{a^*}{V^*}K*h,\qquad V^*g'+(1+\mu)g=(a^*-\mu)\frac{P^*}{V^*}\hat z-\frac{2Q^*-W^*}{V^*}K*h .$$
Then $\mathcal G(h;W^*)=L_{\ell(h)}h$. Put $g_1=(\partial_\mu L_\mu)f$. By the chain rule
$$D_f\mathcal G(f;W^*)h=L_\mu h+\ell(h)\,g_1 . \tag{11.2}$$

*Eigenspace.* Let $(h,\Phi_h)\in\mathcal E$ be an eigenvector for $\mu$. By (11.1) with $\epsilon=0$ and the boundedness of $\Phi_h/(XP^*)$, $h=L_\mu h$ and $\Phi_h$ is determined by $h$. If $h=0$, then $\hat z=0$ and $\Phi_h=0$. Let $h_0=h-\frac{\ell(h)}\mu f$. Then $\ell(h_0)=0$, and (11.2) gives $D_f\mathcal G(f)h_0=L_\mu h_0=h_0$, so $h_0=0$. The eigenspace is a line.

*Jordan chains.* Suppose $(\mathcal L_{W^*}-\mu)(f_2,\Phi_2)=(f,\Phi)$ in $\mathcal E$. Differentiating the equations of $L_\mu f$ in $\mu$ gives, with $\dot z=\partial_\mu\hat z$,
$$V^*\dot z'+\mu\dot z=-z,\qquad V^*g_1'+(1+\mu)g_1=(a^*-\mu)\frac{P^*}{V^*}\dot z-\frac{P^*}{V^*}z-f .$$
Comparing with (11.1), $\epsilon=1$, and using uniqueness of bounded solutions, $z_2=\hat z[f_2]+\dot z$ and $f_2=L_\mu f_2+g_1$. Let $\tilde h=f_2+\varsigma f$ with $\varsigma$ chosen so that $\ell(\tilde h)=1$, possible since $\ell(f)=\mu\ne0$. As $L_\mu f=f$, $(I-L_\mu)\tilde h=g_1=\ell(\tilde h)g_1$. By (11.2) $(I-D_f\mathcal G(f))\tilde h=0$ with $\tilde h\ne0$. This contradicts injectivity. $\square$

By Lemma 10 the condition on $\Phi$ in (1.4) may be dropped from the statement.

### 11.4 Proof of Theorem 2

The table 10.2 and Proposition 5, with $\Gamma=G$, give a zero $W_j^*$ of $W-G(W)$, unique in the $r_0$ ball. For $B_3$ use $\mathbf Y=\mathbf X_\alpha$ and $A_*$. The $10^{-6}$ ball lies in the domain of Lemma 2 by the certified lower bounds of $V$, $a$ and $1/c-\beta$. For $B_3$ note that $\|h\|\le\|h\|_\alpha$. Lemma 2 gives the equations and positivity, and 11.1 the smoothness. The speed satisfies $|c_j-\bar c_j|\le Lr_0$, since $\|\cdot\|\le\|\cdot\|_\alpha$. The larger uniqueness radii follow from the last part of Proposition 5: $Z_0+Z_1+Z_2\rho<1$ holds for $B_1$ at $\rho=10^{-6}$, where the value is $0.3316$, and for $B_2$, $B_3$ at any $\rho$ with $r_0\le\rho<(1-Z_0-Z_1)/Z_2$, that is up to $8.562\cdot10^{-7}$ and $1.426\cdot10^{-8}$. These include the radii $10^{-7}$ and $10^{-8}$ of the theorem. The intervals for $c_j$ are disjoint, so the profiles are distinct. $\square$

### 11.5 Proof of Theorems 1, 3 and 4

Apply Proposition 5 with $\Gamma=\mathcal G(\cdot;W^*)$ and the numbers of 10.3. By Theorem 2, $W^*$ lies in the ball $\|W-\bar W\|\le r_p$ on which Section 8 and the bound $Z_2$ hold. The operator $A$ is built at $(\bar f,\bar W)$. Its error at $W^*$ is $Z_1^{\mathrm{profile}}$, and the residual at $W^*$ is included in $Y_0$ by (8.2). The result is a real $f^*$ with $f^*=\mathcal G(f^*;W^*)$, and $I-D_f\mathcal G(f^*;W^*)$ is invertible. The eigenvalue $\lambda=\ell(f^*)$ differs from $\ell(\bar f)$ by at most $Lr_0$, or $r_0/512$ in the moment norm. This gives the stated intervals, all inside $(0,1)$. The uniqueness radii follow from $r_0<r_*$, $Z_0+Z_1+Z_2r_*<1$ and the last part of Proposition 5.

Lemma 3 shows that $(f^*,XP^*z)$ is a nontrivial eigenvector on $X>0$. Parity extends it to $\mathbb R$, and 11.1 gives smoothness. Table 10.4 gives the separation, in particular $\lambda\ne a^*=c^*-2$. Proposition 11 gives algebraic simplicity.

For $B_2$ the two certificates hold for **every** $W$ in the same ball of radius $1.416\cdot10^{-12}$, hence both hold for the one profile $W_2^*$. Their intervals are disjoint with gap larger than $0.347166$. So $\mathcal L_{W_2^*}$ has two distinct simple eigenvalues in $(0,1)$ that are not symmetry values.

For $B_3$, Theorem 2 gives $\|W_3^*-\bar W_3\|\le\|W_3^*-\bar W_3\|_\alpha\le6.33277\cdot10^{-11}<r_p$, so the certificate applies to $W_3^*$. The eigenpair is computed in $\mathbf X$ without weight. $\square$

---

## 12. Complementary checks

The four scripts in `verification/` import no solver code. They cover different parts of the argument, and no single script checks everything.

- **Symbolic verification (`verification/symbolic_check.py`).** SymPy confirms selected identities with zero remainder: the triangular form of Lemma 6(i), the Lemma 7 formula `S = R' - c_b' v` for eigenpairs and for profiles (the latter taking (6.2) as input), and the identity for $Tz_h$ in the proof of Lemma 10. The Lemma 10 identity serves to exclude extra origin behavior of $\Phi$. Algebraic simplicity is a separate statement, proved analytically in Proposition 11 and not checked by this script.
- **Physical-space ODE and eigenpair verification (`verification/independent_ode_eigen_check.py`).** Evaluates the Hilbert-transform velocity integral $U_g(X) = -\frac1\pi \int_0^\infty g(y)\log|(X+y)/(X-y)|\,dy$, raw self-similar profile ODE residuals (1.1), and linearized eigenvalue residuals (1.2) at 20 off-node points per case, directly from `panels.json` and `center.json`. These residuals are sampled diagnostics: they are reported and tested for finiteness, not against a smallness threshold, and they are not part of the proof. The script also samples the angle between the two $B_2$ eigenfunctions, rechecks the exported radii polynomials and symmetry gaps, and runs 5 negative controls.
- **Clean-room verification (`verification/cleanroom_verify.py`).** Checks panel continuity, moments, sampled Hilbert convolutions and RK6 ODE transport, the radii polynomials at $r_0$ and $r_*$, cross-certificate linkage, and all five symmetry gaps. On a fresh checkout it runs 8 negative controls. After `cap/prove_all.sh` has regenerated the matrices it also checks matrix columns and runs a ninth control.
- **Byte-identical replay (`cap/prove_all.sh --replay` and `cap/checks.py`).** Full rebuild from bundled proposals and replay from hashed `matrix_data.json` produce byte-identical bounds, envelopes, and certificates, while `cap/checks.py` reports 58 rejected negative controls covering all six proofs, including `eigen_b3_1`, plus an optional digest check when the derived matrices are present.
- **Standalone certificate verifier (`verification/verify_certificates.py`).** Runs 9 self-tests and the core checks described in Section 10.5 on all 7 certificates.
- The $B_1$ profile certificate is imported unchanged from the rigorous $B_1$ companion [6].

## 13. What is not claimed

1. **No exact Morse index.** The theorems establish lower bounds only ($\operatorname{ind}(B_1)\ge1$, $\operatorname{ind}(B_2)\ge2$, $\operatorname{ind}(B_3)\ge1$). Excluding further eigenvalues with $\operatorname{Re}\mu>0$ requires a bound for large $|\mu|$ and a verified contour count, neither of which is proved here.
2. **No nonlinear instability.** The spectral theorems concern the linearized operator (1.2). Like the profiles, the eigenmodes have infinite energy.
3. **No global uniqueness or completeness of the hierarchy.** All uniqueness statements are strictly local within the certified balls.
4. **Dependence on software.** The numerical inequalities rely on Arb through `python-flint` 0.9.0 and on the executable programs in `cap/`. There is no second independent implementation in interval arithmetic; all programs were audited line by line and examined by the complementary scripts in `verification/`. This is a software-dependent computer-assisted proof, not a formal proof checked by a proof-assistant kernel.
5. **No rigorous claims on $B_4$ through $B_8$, or on uncertified eigenvalues of $B_3$.** Numerical eigenvalues near $0.4016$ and $0.1600$ for $B_3$ and all higher branches $B_4$ through $B_8$ are outside the scope of these certificates.

---

## References

1. K. Choi, T. Y. Hou, A. Kiselev, G. Luo, V. Sverak, and Y. Yao, *On the finite-time blowup of a 1D model for the 3D axisymmetric Euler equations*, [arXiv:1407.4776](https://arxiv.org/abs/1407.4776).
2. J. Chen, T. Y. Hou, and D. Huang, *Asymptotically self-similar blowup of the Hou-Luo model for the 3D Euler equations*, Ann. PDE 8 (2022), article 24, [arXiv:2106.05422](https://arxiv.org/abs/2106.05422).
3. D. Huang, X. Qin, X. Wang, and D. Wei, *Exact self-similar finite-time blowup of the Hou-Luo model with smooth profiles*, [arXiv:2308.01528](https://arxiv.org/abs/2308.01528).
4. Y. Wang et al., *Discovery of unstable singularities*, [arXiv:2509.14185](https://arxiv.org/abs/2509.14185). Numerical, for the Cordoba-Cordoba-Fontelos (CCF), incompressible porous media (IPM) and Boussinesq families.
5. W. Lyle, *Unstable self-similar blow-up hierarchy (B1-B8) in the 1D Hou-Luo model*, version v1.0.0 (2026), [doi:10.5281/zenodo.25756826](https://doi.org/10.5281/zenodo.25756826), [waydelyle/hou-luo-unstable-blowup-hierarchy](https://github.com/waydelyle/hou-luo-unstable-blowup-hierarchy/tree/v1.0.0). Numerical precursor.
6. W. Lyle, *Whole-line rigorous flint.arb computer-assisted proof of 1D Hou-Luo unstable blow-up profile B1*, version v1.0.0 (2026), [doi:10.5281/zenodo.25762145](https://doi.org/10.5281/zenodo.25762145), [waydelyle/hou-luo-b1-rigorous-cap](https://github.com/waydelyle/hou-luo-b1-rigorous-cap/tree/v1.0.0). Rigorous $B_1$ existence proof.
