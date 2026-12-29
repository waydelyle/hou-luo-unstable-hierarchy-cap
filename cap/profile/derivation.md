# Whole-line Arb certificate derivation

All numerical input from the collocation file is treated as a proposal. No estimates on its accuracy, on complex continuation of the physical solution, or on a spectral tail are used. Here X=exp(s), c=-2+4/pi int W, lambda=c-2, V=c+K*W=lambda/2+D*W, ell=4/pi int h, v=ell/2+z, z=D*h, D=K+2/pi. In kernel integrals the input is evaluated at s+r. The Banach norm is essential supremum of |W|/omega on R with omega=X/(1+4X^2)^(5/8), beta=1/4, b=1/2. Use lambda>0, inf V>0, 1/c>beta, and define

```
P(s) = exp(s + int_{-inf}^s (lambda/V-2) dt)
Q = lambda P/V
G(s) = int_{-inf}^s exp(-int_t^s 1/V) Q(t)/V(t) dt
F(W) = W-G(W).
```

The first integrand equals -2(D*W)/V and decays at the origin. The right ray estimates below control the opposite end. Write K(r)=-exp(r) log|(1+exp(r))/(1-exp(r))|/pi. These are whole-line integrals, with no periodic continuation.

## Constants

Write k=2/pi and x=exp(r). The primitive of K is Ak(x)=-[(1+x)log(1+x)+(1-x)log|1-x|]/pi. At x=1 use the continuous limit. K decreases for r<0 and increases for r>0. On the latter half-line, differentiating x log((x+1)/(x-1)) gives a negative derivative by the atanh series. The roots for D and E are bracketed by opposite signs. For eta>0 there is one crossing in (0,eta) of K(r-eta) and K(r). Integrating on its two sides gives M_K(eta)=2(Ak(exp(r_c-eta))-Ak(exp(r_c)))-k eta. Its derivative is -2K(r_c-eta)-k>0 by the crossing equation and K(r_c)<-k. Implicit differentiation gives 0<r_c'<1 because the two slopes have opposite signs. Therefore M_K is concave since its derivative equals -2K(r_c)-k and K is increasing there.

For the additional weighted modulus use the primitive G_D(x)/pi of D(r) exp(r), where
```
G_D(x) = x - (x^2-1) log|(1+x)/(1-x)|/2.
```
It vanishes at zero and infinity, and increases then decreases with maximum at xstar atanh(xstar)=1. In particular C_D=int |D| exp(r) dr=k/xstar. Split the translated difference at r_c to obtain the exact formula
```
M_{K,1}(eta) = k [ exp(eta) G_D(exp(r_c-eta)) - G_D(exp(r_c)) ].
```
The moving boundary terms cancel and the derivative is k exp(eta) G_D(exp(r_c-eta)) - 2 exp(r_c) D(r_c)>0. Both moduli use the same certified root bracket.

Expanding the log kernel on both half lines gives the positive series (4/pi) sum over positive odd j of 1/(j^2-(1-beta)^2). The tangent partial fraction identity gives Kbeta=cot(pi beta/2)/(1-beta). Substituting 4X^2 in the omega integral gives ell_hat=Gamma(beta/2)/(sqrt(pi) Gamma((1+beta)/2)). The maximum of omega occurs at X=1. For E=K+2k, integrate its negative part between its two bracketed zeros to obtain epsE. Since K<=0, int |E| omega(s+r) dr <= ell_hat+2 epsE sup omega = a_hat.

## Center

The exact center is specified by the dyadic ordinates selected in build(), Lobatto interpolation in z on each cell X=e^a(m+h z), q=exp(1/rate), with rate 20 on B2 and 40 on B3, h=(q-1)/2, m=1+h. Endpoints are shared. The first panel 0<=X<=exp(-64) is linear from zero, the last cell 180-1/rate<=s<=180 joins its left value linearly in X to zero, and the rest is zero. Phat equals X on the first panel and rescales the interpolated p by a single common factor on the other cells. Vhat is an auxiliary polynomial. Positivity of W and Phat before the ramp is checked by interval evaluation, and positivity on the open ramp follows from its endpoints. c uses the exact panel moments of monomials against dX/X, including the origin contribution W0. The saved panels enclose these polynomials, with serialization widening only.

For V at the Lobatto nodes, use source Y=e^b(m+h z). In a near block the measure is -log|(X+Y)/(X-Y)| dY/(pi X). Integration by parts for the moments of log|z-u| gives
```
F[-1]=log|1-u|-log|-1-u|
F[j]=u F[j-1]+int_{-1}^1 z^j dz
(j+1) L[j]=log|1-u|+(-1)^j log|-1-u|-F[j].
```
Endpoint logarithms may be replaced by zero at coincident endpoints because their combined coefficient vanishes, as is also seen by taking limits. Outside cut=18*rate/20 neighbor cells the geometric series for K is -k sum_{i>=1} (Y/X)^(2i)/(2i-1) on the left and -k sum_{i>=0} (X/Y)^(2i)/(2i+1) on the right. Each is summed through i=38 using exact moments and recurrences. With R=exp(-2*cut/rate), the omitted absolute contribution is at most k R^39/(1-R) int W ds. The omitted origin panel contributes at most W0 k log(2) for X>=exp(-64).

Uniform extension to the whole cell is essential. For each ratio u>0, the scaled cell [uX0,uqX0] crosses at most one interior knot Y. Its shorter side has length at most Y(q-1)/(q+1). Continue the polynomial from the longer side and enclose the mismatch on the shorter side by evaluating the difference polynomial centered at the knot. This is jumps(), including the linear first panel and zero exterior. Thus W(uX) differs uniformly from a degree 46 polynomial by at most jump. The Lobatto interpolant has operator norm <=Lob by the discrete cosine formula, n=47. Consequently
```
|V-Vhat| <= Lob (node_error+node_analytic_error)
             +(1+Lob) jump k (180+64+2).
```
For degree d=n-1 let w_i=1 except w_0=w_d=1/2. Since |T_i|<=1, the DCT-I coefficient formula gives Lob=(2/d) sum_{i,j} w_i w_j |cos(pi i j/d)|, evaluated directly with Arb and checked below 2n. Reversing node order only changes signs.

Indeed u above exp(244) contributes nothing, and the primitive bounds the remaining K mass. This argument commutes interpolation and integration and is valid at every one-sided endpoint.

At the origin |V-lambda/2|<=C_D ||W|| X. Thus the logarithmic P error is bounded by 2 C_D ||W|| X / Vmin. The first-panel error for W follows by substituting the linear formula in W+V W_s-Q. Elsewhere bound the relative P error by exp(p)-1, where p accumulates the integral of the absolute log defect. Form the numerator polynomials (lambda-Vhat)Phat-Vhat Phat_s and Vhat(W+Vhat W_s)-lambda Phat before any range evaluation, and add the V error by triangle inequalities. If the weighted forcing on a cell is R and F=W-G, then the equation V F_s+F=forcing implies
```
(|F|/omega)' <= -(1/V-beta) |F|/omega + R/V.
```
Use the stationary bound R/(1-beta Vmax) and fastest permitted decay toward it from below. The maximum so far may be retained if already higher. The same comparison bounds the first panel since omega is increasing there. On the right V<=c and V>=c-Kbeta ||W|| b^(1+beta) exp(-beta*180), so the normalized P upper envelope decreases. The ramp is continuous and no delta forcing occurs.

For s in the projection range, V_s=K*W_s by weak differentiation, with W_s bounded even at the finite jumps of W_s. The log modulus gives |V_s(s+t)-V_s(s)|<=||W_s||_infty M_K(|t|). Taking a one-sided secant of length 1e-9 inside the same center cell proves the Vs_error formula using twice the V error and the polynomial second derivative bound.

## Matrix

Write m=D log P[h] with m(-inf)=0 and m'=ell/V-lambda v/V^2, f=DG[h], d=f-Gm. Exact triangularization gives
```
d'=-d/V+(Q/lambda-G)ell/V+((1+lambda)G-2Q)v/V^2.
```
On a subcell X=e^a u, u=1+l+l z, primes above are in s. With H=exp(-int_s^end 1/V), the m,d forcing integrals are of the form l int (b ell + u w v) dz. Their weights are
```
b1=1/(u V)                 w1=-lambda/(u V)^2
b2=H(Q/lambda-G)/(u V)     w2=H((1+lambda)G-2Q)/(u V)^2.
```
At the right endpoint d also receives H(-1)d_left. The auxiliary polynomial algebra permits coefficient intervals varying pointwise in z. Truncation wraps the discarded terms as a constant interval on [-1,1]. Inversion is validated by dividing the product residual by the minimum denominator. The exponential is validated by H(1)=1 and the defect of H_z=l H/(u V), with backward propagator <=1. For integration the midpoint polynomial is separated from the time-dependent errors. The latter are bounded in absolute value with |v_j|<=ell_j+2 eps_E for each unscaled hat, since K<=0 and phi_j<=1. The b integral includes its midpoint, with its pointwise remainder also explicitly added.

With source variable y=Y/e^a use primitives
```
C0=(u+y)log(u+y)+(u-y)log|u-y|-2u log u
C1=(y^2-u^2)log|(u+y)/(u-y)|/2+uy.
```
Their y derivatives are the log kernel and y times it. Integrating w times C0,C1/y uses the same log moments, with 890 bits to control cancellation. For y/u<exp(-16) both divided by u are <2 exp(-32)/(1-exp(-32)) in magnitude by series, and for u/y<exp(-16) their leading terms divided by u are 2(log(y/u)+1) and 2 with the same remainder bound (in fact <=exp(-32)/(1-exp(-32)) for each of the four cases). To see the sharper bound, put t=min(y/u,u/y). For small y/u the series for C0/u and C1/(yu) have coefficients 2/((2j-1)2j) and 2/((2j-1)(2j+1)) at t^(2j), j>=1. For large y/u, after subtracting the leading terms the coefficients are -2/(2j(2j+1)) and -2/((2j-1)(2j+1)). Each absolute coefficient is at most one. Thus the implemented integrated errors of 4e-14 sup|wu| are sufficient using the sharper series bound. Substitution of the two hat slopes gives combine(). All comparisons of coincident endpoint indices use integer millilog coordinates.

Define Pi by linear interpolation in physical X at the nodes and the origin, extended by zero beyond the last node. Its basis consists of the ordinary affine hats cut off at that last node. Coordinates are values divided by omega_i. The matrix acts on sum_j u_j omega_j phi_j. The embedded norm of a nodal matrix is bounded by taking row sums, multiplying by omega_i, then the larger adjacent product divided by the smaller adjacent omega. The origin uses omega_1 phi_1/omega<=1, and projection is zero on the right. Values at nodes are meaningful for DG outputs, and one-sided limits for elements of the finite subspace. For an arbitrary X input apply Pi only after DG. These coordinates are a diagonal change of basis from unweighted nodal values. The lifting explicitly restores omega_i at each node, including in the matrix defect. B is stored as exact binary integer pairs. Mt is the binary midpoint of the matrix ball and dM is its radius.

## Origin bounds including initialization

Use X<=1e-7. For the entire radius 1e-6 ball, 0.09<lambda<0.29, |Z|=|V-lambda/2|<=16 X and V>0.044. In the following bounds margins.py simply plugs in the sharper certified C_D(||Wbar||+rstar) for 16. Set q=Q/X, g=G/X, gs=G_s/X. The logarithm of P/X has magnitude at most 2 sup(|Z|/X) X /0.044. With t=2 sup(|Z|/X)/0.044 and a=1e-7, the q error coefficient is bounded by t+(2+t a)t exp(t a). Substituting this in Q, then using V g'+(1+V)g=q, then gs=(q-g)/V gives
```
|q-2|<=2300 X,   |g-4/c|<=2300 X,   |gs-4/c|<=110000 X.
```
At the center, |m|<=26000 X follows by integrating |ell Z-lambda z|/V^2 for unit h. In V f_s+f=Q(m+ell/lambda-v/V)-G_s v add the forcing (4 ell/c^2)(1+V)X. The order X terms cancel. The remaining bound divided by X^2 is below 300000 as checked in margins.py. Here |ell/lambda-v/V|=|ell Z-lambda z|/(lambda V), and the remaining constant part uses (1+lambda/2) 4/c^2=(4/c)/2. Thus |f/X+4 ell/c^2|<=300000 X, giving the left interpolation bound by comparing with the first node. In particular |d|<=1000 X even for inputs of norm 3, including every individual weighted hat since neighboring log gaps are at most 1. The same inputs have |m|<=80000 X. These initialize matrix.py at -40.

For the separate full-space propagation define delta=d/X and write m=M ell+mz, delta=D0 ell+dz. Their equations are
```
M'=Z/V^2,   mz'=-lambda z/V^2
D0'=-(1+1/V)D0+a,   dz'=-(1+1/V)dz+b z
b=((1+lambda)g-2q)/V^2,    a=(q/lambda-g)/V+b/2.
```
The first two give |M|<=9000 X, |mz|<=130 X. After multiplying the third by V, subtraction of the limiting constant -4/c^2 leaves forcing bounded by 150000 X. Indeed only q,g,V vary, and the numerator |(1+lambda)4/c-4| is below 4. In the fourth |V b z|<=200 X. This initializes bounds.py at -30. At the same point the whole-ball bounds below satisfy mb<=26000 X, m2<=2000000 X and (G,Fb,Nb)/omega<=(3,500,100000) by substitution in the transport inequalities using increasing omega. Here Fb and Nb denote positive first and second variation majorants, distinct from the residual F.

## Interior interpolation

The linear interpolation error on a physical panel is at most DeltaX/4 times the oscillation of f_X, by comparing the two average derivatives on the subintervals. In origin-normalized variables
```
f_X = gs m + q ell/(lambda V) - delta/V - cb v,   cb=(2q-g)/V^2.
```
Differentiate all terms except v with respect to s. With dm=Z/V^2 and rateD=1+1/V this regular expression is S=cm m+cd0 delta+cl ell+cz z, where
```
cm=gs',      cd0=rateD/V+V_s/V^2
cl=gs dm+(q'-q V_s/V)/(lambda V)-a/V-cb'/2
cz=-gs lambda/V^2-b/V-cb'.
```
Combine the signed ell coefficient cm M+cd0 D0+cl before taking absolute values. The other terms are handled by the scalar majorants above, with |z|<=min(C_D X,ell_hat/2+epsD sup omega).

Freezing v at the left of any pair of points, then integrating the smooth terms, yields
```
osc(f_X) <= H sup|S| + (sup|cb|+H sup|cb'|) osc(v).
```
The additional H sup|cb'| pays for integrating cb'(v-v_left). No derivative of v is used. For a pair with log separation eta<=H, the right side can use eta sup|S| and (sup|cb|+H sup|cb'|) times
```
min(sup omega M_K(eta), X_right M_{K,1}(H), 2 C_D X_right).
```

The implementation further averages this pair bound. For panel [a,b] in X and interpolation point y, pair u=a+t(y-a), v=y+t(b-y) with uniform 0<=t<=1. The signed error equals (y-a)(b-y)/(b-a) times the average derivative difference. The mean physical separation is (b-a)/2, hence mean log separation <=min(H,(exp(H)-1)/2). Use this last quantity for the smooth part and inside M_K by concavity and Jensen's inequality. The two other bounds are uniform. Each average bound holds separately, so the minimum remains valid. This gives the separate smooth and logarithmic columns.

The scalar transport enclosures are by comparison. An equation y'=-a(y-u), a>0, propagates by E y_left+(1-E) u_eff for E=exp(-int a), with u_eff in the range hull of u. Thus intermediate values are enclosed by the hull of the initial interval and the interval endpoint update using the whole-cell range of u and a. This remains true if u varies within the cell. The analogous additive update uses the range of the derivative times the step. Subdivision is at every center boundary as well as every projection node.

## Composing with A on the full space

Each input envelope u_j bounds |h|/omega on the j-th panel including both tails. Bound |ell| by 4/pi times the weighted panel sum, or ell_hat max u. For z, |D(r)|<=k 1_{r<0}+D^-(r). The nonnegative D^- rises up to zero in log coordinate and then falls. Its primitive is zero before log xstar, subsequently Ak(xstar)+k log xstar-Ak(exp(s))-k s, and its total is epsD=Ak(xstar)+k log xstar+k. Above 30 the remaining mass is below 1e-24 by the K series. For any target panel use the nearer target endpoint to maximize the integral of D^- over each disjoint source panel, and its total mass on the same panel. Multiply by panel upper bounds on omega and u. Intersect the resulting upper bound with C_D X_right max u. This yields zval, including the origin and right tail contributions.

Jm and Jd bound the endpoint responses in mz and dz for unit |z| on a given target panel, with zero incoming data. C and T propagate these responses to later f/omega nodes via G_i/omega_i and X_i/omega_i times accumulated homogeneous decay, respectively. El is the signed node response to ell. Hence the nodal majorant for B Pi DG applied to any such input is
```
|B El| ell_bound + |B C| (Jm zval) + |B T| (Jd zval)
```
with pointwise products inside parentheses. The initial mz,dz enclosures at -30 are included in column zero. For dz the omitted first homogeneous decay factor is <=1. Embed using the panel norm above and add max u for the identity in A. This is used with u=1, the two interpolation profiles, the two exterior profiles, the second variation profile, and the residual. For the latter, all panels through the last node use the pre-ramp bound, while the open right ray uses the full residual bound. Taking the smaller of this result and ||A|| ||F|| gives Y0. It avoids taking absolute values of B before the time propagation.

Write T0=DG(Wbar), M=Pi T0 restricted to the subspace, A=I+B Pi T0, and R=I-B(I-M). Here B acts within the finite space using the weighted coordinates above. Expanding gives I-A(I-T0)=R Pi T0+A(I-Pi)T0. The nodal-to-space bounds for I-B(I-Mt) and |B|dM are multiplied by a bound on ||Pi T0||, which also dominates the nodal norm. The remaining interpolation components are summed by triangle inequality. If the total is below one then A(I-T0) is invertible, so A is surjective. The identity plus finite rank is then injective as well.

## Signed hat averages and the projection remainder

Here T0 denotes DG and K remains the log kernel. The preceding full-space calculation remains available on all columns. For the two interior interpolation errors take a second upper bound. Their respective pointwise envelopes on each source panel in physical X are 4t(1-t) times the constant estimates, where t is fractional distance along the panel. This follows directly from the paired-average argument. If their sum bounds an error, split that error proportionally between the two envelopes.

For one column h put m_j=int phi_j ds, b_j=int phi_j h ds / m_j for j>0, b_0=0, and write h=sum phi_j b_j + r. In this paragraph hats are unscaled. Multiplication by the node weights is undone inside the finite-space action. For a physical panel ratio q, int phi_j 4t(1-t) ds <= (q-1)/3 by ds <= (q-1)dt. Intersect with the exact panel hat mass. These give lim in normalized coordinates. The finite contribution B M b equals (B-I)b + [I-B(I-M)]b. The factor in brackets has embedding bound delta=R_embedded+BdM_embedded. Take entrywise absolute values only after subtracting I. The identity part h of A h remains bounded by its own panel envelope.

The residual r has moment ell only from phi_0 h. Its D convolution for j>0 equals int phi_j h (D-mean_j D) ds, with the mean taken under phi_j ds/m_j. For separated source and target intervals, the mean absolute deviation is at most half the oscillation by the variance inequality. The largest oscillation occurs at the nearer target endpoint by the exponential series on either side. Beyond gap 16 use the same geometric bound as for the matrix.

When the target meets the hat support of log length H, use |r_log|<=H for the log separation. Write pi(D-k)=exp(r_log) log(tanh(|r_log|/2)). Subtract log(H/2). Since exp(-u)<=tanh(u)/u<=1, integrating the absolute error on both sides and doubling for centering gives the rough near bound in averaging.py. For H<0.6 instead subtract the uniform mean of log(|r_log|/2). Its variance on any interval of length H containing zero is 1+p(1-p)log^2(p/(1-p)) <= 2, where p and 1-p are the two length fractions. The inequality follows from |log t| <= |t-1|/sqrt(t). The remaining sup error is <= exp(H) H (log(2/H)+1/2), since u log(2/u) increases up to 2/e. Dropping the hat from the squared log integral and applying Cauchy-Schwarz with its actual mass gives the sharper bound. The target panel may overlap the support without each target point lying inside it. For a target outside, the distance runs over [a,a+H]. The log variance can only decrease by the pairwise-difference formula, but the remainder needs the actual distance. The same numerical bound handles such points by monotonicity of the entire D variance under outward translation on either half-ray.

For that last step, at an exterior target, every absolute pairwise difference of D on the support decreases as the target recedes by the exponential series. Thus the variance bound at the limiting support endpoint suffices. For the rough L1 estimate one may instead bound each pair difference by that at the limiting endpoint and then use the triangle inequality around the same fixed constant. This also handles endpoints with integrable singularities. Finally bound phi_0 h by its own absolute integral against the D majorant. Intersect the total with C_D X times the residual norm bound. Propagate these quantities through the same signed B C and B T matrices, including the two initial data at -30.

## B3 equivalent norm and true finite inverse

For B3 use omega times alpha, with alpha=0.15 plus increments 0.08 on [-1.4,3], 0.12 on [-1.08,-0.2], 0.23 on [-0.93,-0.32] and 0.42 on [-0.845,-0.43]. Its maximum is one. For the interpolated T0 input superpose the base 0.15 and four supported pieces. Bound ell for each piece by its length times sup omega times 2k and its height. Before a piece begins, distance d>0, bound its z by the same length times sup omega times |D(d)| and its height. Use the unrestricted z bound if smaller. For oscillation use H sup omega |D(d)| by monotonicity and integration over translated rays, intersected with the original modulus. The smooth part uses these z envelopes and the improved ell bound. Initial data at -30 still use the original unit ball. In lifting use the minimum alpha on each full panel. All second-variation inputs and center estimates remain valid in the original weight and conversion to the new output norm costs at most 1/0.15.

If delta<1, Bstar=(I-M)^(-1)=(B(I-M))^(-1) B exists. Use Astar=I+Bstar Pi T0. For each embedded B response its correction is at most delta/(1-delta) times its unweighted-coordinate nodal norm, followed by conversion of the output weight. Here the nodal coordinates are divided by omega without alpha. More explicitly the first left error has nodal-to-space norm <=delta and the remaining powers have nodal norm <=delta per factor. Products thus incur only one lifting. For interpolation columns the computed alpha-lift already bounds the original nodal response because alpha<=1. For other columns use the old identity-plus-response bound divided by 0.15(1-delta). In particular Z0 can be zero and the finite uncertainty is now charged against the interpolation responses. The Neumann argument treats the exact finite inverse as a mathematical object. Only its bounds require computation. The speed functional still has norm <=ell_hat, and the new ball lies inside the original ball at equal radius.

## Whole-ball second variation and right ray

Use bars for center quantities. Uniformly in the ball, |V-Vbar|<=a_hat rstar, |lambda-lambda_bar|<=ell_hat rstar, |Z-Zbar|<=C_D X rstar. Take aa>=||v||, bb>=||m'|| via both the raw and origin-subtracted formula, mb=int bb, m2=int 2 aa bb/V. Then cc>=||D log(Q/V)|| is mb plus a bound for ell/lambda-2v/V. The ball value of Q/omega is bounded by the center one times (lambda/lambda_bar)(Vbar/V) exp(rstar mb), integrating the first variation along the line segment. The mixed second variation of log P is bounded by m2 from differentiating m'. The two remaining log terms give ell_hat^2/lambda^2+2aa^2/V^2.

Differentiate G'+G/V=Q/V twice. For weighted positive majorants gg,ff,nn of G,DG,D2G divided by omega, the common decay is 1/V+(log omega)' and bounding sources are
```
gg   (Q/omega)/V
ff   gg aa/V^2 + (Q/omega) cc/V
nn   2 ff aa/V^2 + 2 gg aa^2/V^3
     + (Q/omega) (cc^2+ell_hat^2/lambda^2+2 aa^2/V^2+m2)/V.
```
This includes both mixed terms and the second derivative of the integrating factor. Whole-cell interval comparison from left to right gives the per-panel Nb envelope. The code bounds ||A D2G|| by applying the preceding composition to that envelope.

Beyond the last node the weighted K bound gives V>=2.08 on the entire ball, while V<=cbar+a_hat rstar<2.30 since Wbar>=0. The decay is >0.18. With t the distance past the node, Q/omega is bounded by its last upper envelope times exp(-0.55 t), using P evolution and V>=2.08. More precisely the last envelope in the code contains a factor 1/Vb at the node. For a uniform continuation one must allow V(node)/2.08 as an additional factor, as accounted for in the tail calculation. Also bb<=2, m2'<=6, cc<=mb(node)+36+2t. Bound t and t^2 times this exponential by 1 and 2. The stationary majorants with the incoming bounds give the infinite-ray results. For the first variation at the center start with the sharper Kn instead of Fb. The projection is zero on this open ray, so this gives the right interpolation error directly.

These derivative formulas follow by differentiation of the absolutely convergent scalar integrals at each finite s. Uniform control in X follows from the same majorants. In particular near the origin the subtracted terms are O(X), and on the right any polynomial in t from parameter differentiation is absorbed by the exponential gap. Pointwise Taylor remainders with the uniform second bound therefore give the Banach-space differentiability and Lipschitz derivative estimates needed by the contraction argument.

## Contraction, normalization and regularity

Let T0=DG(Wbar). On the closed ball of radius r0 around Wbar the derivative of W-AF(W) has norm at most Z0+sum Z1_j+Z2 r0. Its displacement of the center is at most Y0. Thus the strict polynomial inequality yields a self-map and strict contraction. The injectivity argument above converts the unique fixed point there to the unique zero in that ball. The moment functional then encloses the speed by cbar +/- ell_hat r0.

The zero has a continuous representative W=G, positive on X>0. Put Theta=XP and U=X(V-c). Then Theta'=Q, W+V W_s=Q and VX Theta'=lambda Theta. Extend W and U oddly and Theta evenly. Changing variables Y=exp(s+r) gives
```
U(X)=-(1/pi) int_0^infty W(Y) log|(X+Y)/(X-Y)| dY.
```
This vanishes at zero. Differentiation in distributions gives U'=H(W) with kernel 1/(pi (X-Y)). The local regularity below gives the classical principal value. Since V-c=O(exp(-beta s)) on the right, P exp(2s/c) tends to a positive finite limit by integrating its log equation. Likewise, multiplying W_s+W/V=Q/V by the integrating factor from s=0 gives a convergent positive limit for W exp(s/c).

The transport equation and Q,W=O(X) imply bounded physical W' near zero. Thus the odd extension is locally Lipschitz. If W is locally C^{k,g} for integer k>=0 and 0<g<1, localization of the Hilbert transform gives H(W) locally C^{k,g}. Indeed the cutoff part uses boundedness on Holder spaces and the separated far part is smooth by the weight. Hence V=c+int_0^1 H(W)(tX) dt is even, positive and locally C^{k,g}. For any such function b with b(0)=0, the integral int_0^1 b(tX) dt/t preserves this regularity by the Holder bound at order zero and the factors t^{j-1} after j differentiations. Apply it to lambda/V-2 to get the regular even factor Psi=Theta/X^2 with Psi(0)=1.

Write w=W/X, a=1+1/V, a0=a(0)>0, and Phi(X)=exp int_0^1 (a(tX)-a0) dt/t. The bounded solution of X w'+a w=lambda Psi/V^2 is
```
w(X)=Phi(X)^(-1) int_0^1 t^(a0-1) Phi(tX) lambda Psi(tX)/V(tX)^2 dt.
```
This is even and locally C^{k,g}. The equation gives W'=w+X w' with the same regularity through zero, where w(0)=4/c. Induction proves smoothness and Theta=X^2+O(X^4). These identities yield the normalized whole-line Hou-Luo similarity profile.
