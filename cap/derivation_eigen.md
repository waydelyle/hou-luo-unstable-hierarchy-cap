# Whole-line eigenpair proof

All norms below are essential suprema in s on the real line with weight
omega = X (1+4X^2)^(-5/8), X=exp(s), beta=1/4. Primes denote s derivatives.
Write Phi for the even temperature perturbation and U_p=X u for the
anchored physical velocity perturbation, with u=K*f. The physical
perturbation f is odd. For the simplicity statement the admissible
eigenvectors and generalized eigenvectors must have f in the complex
weighted space and Phi/(X P*) bounded at zero. This excludes the
homogeneous origin solution Phi proportional at leading order to
X^(2-2mu/a). Smooth even Phi with Phi(0)=0 satisfy this condition. We use real Banach
spaces for the contraction. The same linear estimates apply to complex inputs.

## Inputs and operator

The B1 case imports the companion B1 existence proof theorem and its bundled center data.
The B2 case uses the profile proved here. The common kernel estimates and
signed averaging arguments are given in profile/derivation.md.
Write k=2/pi, K(r)=-exp(r) log|(1+exp(r))/(1-exp(r))|/pi, D=K+k.
Convolution means integration against h(s+r). Let ell(h)=2k int h,
L=||ell||, a=c-2, c=-2+ell(W), V=c+K*W=a/2+Z, Z=D*W,
P=X exp int_{-infty}^s (-2Z/V), Q=aP/V, and V G_A'+G_A=Q with bounded left data.
For a unit input h write nu=ell(h), v=K*h=v_D-nu/2. We use

    |v_D| <= min(C_D X, kap)
    |v|   <= min(kap, Kbeta 2^(-1-beta) X^(-beta))
    kap = L/2 + sup(omega) int D^-
    |nu+v| <= min(ahat,L/2+C_D X).

These follow from the kernel lemmas and K<=0. The D^- mass is
Ak(xstar)+k log xstar+k with xstar atanh(xstar)=1 and Ak the K primitive.
The certified base profile has ||W*-Wbar||<=pr. In particular
|c*-cbar|<=L pr. All appearances of W in the operator below are algebraic
or integral, so it is defined throughout this profile ball.

Set mu=ell(f), u=K*f. Take the bounded left solutions

    V z' + mu z = -a u/V
    V G' + (1+mu)G = (a-mu)(P/V) z - ((2Q-W)/V) u.

For positive mu the Volterra solution of V b'+t b=j integrates j/V from
the left with factor exp(-t int 1/V). The source for z-1 is
-(mu Z+a D*f)/V, hence z=1+O(X) at zero. The second source is O(X).
On the right V tends to c, u=O(X^-beta), P=O(X^(-2/c)), z is bounded,
and the weighted decay rate (1+mu)/V-beta stays positive. Thus G belongs
to the space. At W*, substitution of W*'=(Q-W*)/V recovers the original
linearized equations for f=G, temperature perturbation XPz. No such
substitution is made at the center Wbar.

## Center residual

center.py interpolates the supplied numerical proposal to shared dyadic
ordinates in physical X on the frozen grid. Its f is linear from zero on
the left, linear to zero on the last cell, and zero thereafter. Its auxiliary
z is shifted by a single constant to equal one at the left endpoint.
The computed mu uses exact polynomial moments with the origin segment.
No numerical eigenvalue or collocation accuracy is assumed.

For u the companion B1 center lemma applies by linearity with two changes.
There is no additive c, and the far geometric error uses int |f| <=
L ||f||/(2k) because f can change sign. The origin omission costs
k log(2) |f(exp(-64))|. Near cells integrate polynomial log moments exactly
with endpoint limits. The bound on the whole interval follows by scaling
the target cell by each source ratio, continuing the polynomial from the
longer side of the one possible knot, then bounding its mismatch on the
shorter side by jumps(). The resulting error is the Lobatto operator norm
times the nodal error plus (1+that norm) times the jump and the kernel mass
bound. The frozen data provide both grid-dependent constants.
On the finite cells the code evaluates polynomial enclosures of

    V rho_z = V(V zhat'+mu zhat)+a u
    V^2 rho_f = V^2(V fbar'+(1+mu)fbar)-(a-mu)PV z + (2aP-WV)u.

Here z in the second expression includes the first error. The stationary
bounds |rho_z|/mu and |rho_f|/(omega (1+mu-beta Vmax)) bound the errors
together with their incoming values, by scalar comparison. At the left use
|Z|<=C_D ||W|| X, |u+mu/2|<=C_D ||f|| X, the exponential bound for P/X
and the stationary equation for G/X with coefficient 1+mu+V.
Beyond the cutoff Wbar=fbar=0, V>=right_Vmin, V<=c, and P/omega has a
decreasing exponential envelope since a/right_Vmin<1-beta. Use the
weighted K estimate for u and the incoming z bound. This includes both
unbounded rays and the final ramp.

## Derivative and finite matrix

At the center put y=D_f z[h], g=D_f G[h]. Differentiating gives

    V y'+mu y = -a v/V - nu z
    V g'+(1+mu)g = (a-mu)(P/V)y - nu((P/V)z+G) - ((2Q-W)/V)v.

Put T=(1-mu/a)G_A. At W* this equals (1-mu/a)W*.
At Wbar we enclose G_A by Wbar plus the frozen residual, using only
the pre-ramp bound on the mesh. Because VT'+T=(a-mu)P/V, d=g-Ty obeys

    V d'+(1+mu)d = nu(Tz-Pz/V-G)+(aT-2Q+W)v/V.

Pi interpolates in X at the origin and the mesh nodes, extending by zero
on the open right ray. It acts on continuous derivative outputs. Weighted
nodal coordinates divide by omega_i. matrix.py uses the same exact
hat log primitives, log moments and adjacent-node lifting. On a subcell
X=Xleft b, b=1+l+l t, define H_j=exp(-j int_s^end 1/V). The two integrals
have the form l int(B nu+b Wt v)dt with rows

    B=-H_mu z/(b V)                    Wt=-a H_mu/(b V)^2
    B=H_(1+mu)(Tz-Pz/V-G)/(b V)        Wt=H_(1+mu)(aT-2Q+W)/(b V)^2.

Both incoming states are multiplied by their own H_j. This uses K*h
directly. Reciprocal approximants are enclosed by product defects divided
by positive minima. The terminal ODE for H_j has backward propagation
at most one, so its terminal error plus twice the maximum differential
defect encloses it. Midpoint polynomials are integrated exactly. The
remainders use suprema times length and |v_j|<=ell(phi_j)+2 epsE for
an unscaled hat. The frozen far primitive series bound at log gap 16 is
4e-14 times the indicated polynomial supremum. Matrix arithmetic encloses
M=Pi K0 on the finite space for K0=D_f G(fbar,Wbar). Let B be the exact
binary midpoint inverse proposal, R=I-B(I-mid M). The computed inverse is
checked by the product itself. For A=I+B Pi K0,

    I-A(I-K0) = (I-B(I-M)) Pi K0 + A(I-Pi)K0.

Thus the lifted R and |B| rad(M) bounds times ||Pi K0|| give Z0 and
Z1_finite. Every lift uses the larger adjacent absolute node value divided
by the smaller weight. At zero X/omega is increasing. The stored inverse
is transferred by exact binary mantissas and exponents.

## Interpolation, initialization and composition

In bounds.py use lower case p,q,w,tau,gam for P,Q,W,T,G divided by X,
delta=d/X, b=(a tau-2q+w)/V^2. Split y=M nu+yD and delta=D0 nu+dD.

    y' = -mu y/V + yd nu - a v_D/V^2
    delta' = -rd delta + dd nu + b v_D
    yd=-(Z/V+z-1)/V, rd=1+(1+mu)/V
    dd=(tau z-p z/V-gam)/V-b/2.

Every update of x'=-r(x-target) uses the interval for exp(-int r)
and a convex average of target. Intermediate values lie in the hull
of the incoming bound and this whole-cell endpoint enclosure. At the
origin use stationary intervals for G_A/X, G/X, D0, dD. For z-1, M
and yD first divide by X, adding V to the undivided damping. This gives
the factors V+mu in origin(). The normalized g limit is
-4 nu/(c+2mu)^2 by inserting V=a/2,p=z=1,w=4/c,q=2 and
gam=4(c+mu)/(c(c+2mu)). Comparing both g/X and its first node to this
constant yields the left error. The same routine bounds the two matrix
initial values at -32 for weighted hats of norm <=3, and the signed
transport initialization at -30. On the last ray bound Wbar/omega
cellwise through the ramp. P/omega decreases in upper envelope and v
uses Kbeta. Stationary bounds combined with incoming values successively
bound z,G/omega,y,g/omega, the last giving the right error.

The physical derivative is cy y+cd0 delta+cn nu-cb v, where

    cy=((a-mu)p/V-(1+mu)tau)/V, cd0=-(1+mu)/V
    cn=-p z/V^2-gam/V, cb=(2q-w)/V^2.

Differentiate all but v and substitute the ODEs. The regular expression has
coefficients cy'-mu cy/V, cd0'-rd cd0, cn'+cy yd+cd0 dd+cb'/2 and
-a cy/V^2+cd0 b-cb' on y,delta,nu,v_D respectively. Combine the signed
nu terms before taking absolute values. The exact polynomial derivative
of Wbar enters cb'. A one-sided secant of length 1e-10 controls V' with
error 2 ve/length + ||Wbar'||_infty M_K(length) + length ||Vhat''||_infty.

For a panel of log width H use the paired physical subinterval slopes
from profile/derivation.md. Their mean log separation is <=Hm=min(H,(exp(H)-1)/2).
The kernel crossing r lies in (0,H) and has derivative strictly between
zero and one by opposite slopes of K at the crossing. Thus
M_K'=-2K(r)-k>0 is strictly decreasing. Jensen gives the bound
sup(omega) M_K(Hm), intersected with Xright M_K,1(H) and 2 C_D Xright
by Lemma 1(g). Freezing v at one endpoint costs the additional
H sup|cb'| times this oscillation. Multiply the regular supremum times
Hm and the oscillation times (sup|cb|+H sup|cb'|) separately by
DeltaX/(4 min omega). These are the smooth and nonlocal columns.

For each input envelope U the full-space response uses the same
D^- mass matrix and |ell| bound. Write C and Tmat for propagation
of unit yD,dD endpoint increments to the weighted output nodes. Their
decays are exp(-int mu/V) and exp(-int rd), respectively, followed by
T/omega and X/omega. Jm and Jd majorize the increments for |v_D|<=1.
The resulting nodal bound is

    |B El| ell_bound + |B C| (Jm zval) + |B Tmat| (Jd zval),

where El is the signed response to nu and zval bounds D*h panelwise.
Add the initial yD,dD bounds in column zero, dropping the first decay.
Then lift and add the identity. This works for arbitrary measurable inputs.
## Profile uncertainty and the product ball

transport.py uses exact profile differences with no dropped Taylor
remainders. For clarity use bars for Wbar, and subscript p
for a variable profile in its ball. Vp,ap in the code are intervals.
Let dv bound |Delta V|/pr. The log P variation integrand per unit pr is

    e1=min(2(vD_bound/Vp+|Zbar| dv/(Vp Vbar)), L/Vp+abar dv/(Vp Vbar)).

This follows by subtracting a/V in two forms, one using 2-2Z/V.
Integrate e1 from the left to obtain mb including the entire current cell.
Write C=P/(V omega), H=(2Q-W)/(V omega), J=(a-mu)C. Then

    |Delta C|/pr <= dc = Cbar (mb+dv/Vp) exp(pr mb)
    |Delta J|/pr <= da = |abar-mu| dc + L Cp_bound
    |Delta H|/pr <= dh = (2(L Cbar+ap dc)+1+|Hbar|dv)/Vp.

These are inequalities between nonnegative bounds. Put amp >= |Jp|
including the eigenfunction ball by allowing L rst variation in mu.
Use hp=|Hbar|+pr dh. On the left e1=O(X) and its linear majorant
integrates to the same value at the endpoint. Beyond the last node
Cbar is bounded by cr exp(-t/2), t distance from that node, while
mb grows by at most 2t. The code uses mb(node)+4 in the dc formula
since exp(-(1/2-2pr)t)<=1 and 2t exp(-(1/2-2pr)t)<=4. The cr
coefficient uses the ray minimum V, allowing for changes of V.

At fixed fbar both mu and u are independent of the profile. The exact
difference equations have the same left sides with Vp. Per unit pr,
the absolute sources are bounded by

    dz       |u| e1 + dv |zbar'|
    dG       da |zbar| + amp dz + dh |u| + dv |Gbar'|/omega
    dy       |v| e1 + |nu| dz + dv |ybar'|
    dg       da |ybar| + amp dy + |nu|(dc |zbar| + Cp_bound dz + dG)
             + dh |v| + dv |gbar'|/omega.

G and g errors are divided by omega, adding Vp (log omega)' to
the damping. Derivative bounds come from the center equations.
The y,g upper solutions below cover the center and so may also be
used for these derivatives. After composing dG,dg with A the resulting
bounds are CW,CWf. Thus Y0 <= ||A|| ||Fbar|| + pr CW and the extra
Z1 column is pr CWf. The operator norm here maps the original
weighted space into the chosen contraction space.

For fixed Wp subtract the equations at f and fbar. Divide by rst
and leave the new mu on the left. Sources for zf,gf are bounded by

    ap vbound/Vp + n zbase
    amp zf + n (Cp_bound zbase + gbase) + hp vbound,

where n bounds |nu|, zbase,gbase bound the solutions at fbar,Wp.
Use |z|<=zbase+rst zf, |G|/omega<=gbase+rst gf. Bound y,g with the
same two source formulas using these new bounds and y in place of zf.
For y also intersect with the origin-cancelled formula using v_D
and z-1. The mixed second derivative sources are bounded by 2n y
and amp y2+2n(Cp_bound y+g), from differentiating the first derivative
system. Composing g2 with A gives Z2 on the entire product ball.
All these comparisons use lower damping mu-n rst or 1+mu-n rst
with the weight correction where appropriate. They are stationary on
the two exterior rays. Differentiation of the Volterra equations at
each finite point is justified by exponential damping. The same uniform
majorants bound the Taylor remainders in the Banach norm.

## Explicit safeguards on both rays

For the Hessian at s<=-30 let n bound the moment of a unit input in
the contraction norm. Use stationary comparisons on the whole ray
where (log omega)' is nonnegative. In particular dG/omega and dg/omega
use positive stationary targets with the full analytic origin envelopes.
Neither is assumed to vanish. Let yb and gb bound |y| and |g|/omega.
With p=P/X and tau bounding |T|/X, db=gb+tau yb bounds |d|/X.
Since V G_A'+G_A=Q, a valid tau is the upper endpoint of
|1-mu/a| a p/(V(1+V)) with ball coefficients and p bounded by the
integrated origin formula. For two directions, subtract T times the
mixed z equation from the mixed G equation. This gives

    V (g2-T y2)' + (1+mu)(g2-T y2)
        = -nu1 ((P/V)y_2+d_2) -nu2 ((P/V)y_1+d_1).

Here subscripts on the right denote first variations. Dividing by X
adds V to the damping. Use the upper endpoint of

    Del_2 = (p yb/V + db)/(V+1+mu)

over the entire ray and both balls. The initial g2/omega is bounded
by (2 n Del_2 + tau |y2|) times X0/omega(X0). This replaces the first
direct Hessian target and feeds all subsequent comparisons. The last
ray independently checks a/Vmin-1+beta+pr C1<0 with C1=2 and
C1/(e |exponent|)<4 before using the constant 4 in the envelope.

The projection is for the center derivative. The separate CWf column
accounts for the full derivative change at W*. As an additional guard
the interpolation code widens gam to include the true profile value,
using fbar/X plus a ball of radius (ferr+pr dG_bound) omega/X.
The transport supplying dG uses the center enclosure, avoiding a
circular dependency. The global pad also covers both exterior rays.

The additional slope enclosure in eigen_audit.py uses

    |W*'-Wbar'| <= |Delta((Q-W)/V)| + |Rbar/Vbar|.

All bounds on this line are measured relative to omega. On the left
use Wbar'=Wbar with Wbar/X=W0/exp(L), V=a/2+O(exp(L)) and the
integrated origin enclosure for P/X. In the interior use (max_rw + a maxP expm1(p_error)/Vmin)/Vmin,
which includes both the Phat residual max_rw and the Pbar - Phat mismatch.
On the last affine ramp bound Wbar' directly and add the absolute flow.
After U only Qbar/Vbar remains, with a decreasing exponential envelope.
To bound the other term write v for the global lower bound on Vbar,
v'=v-pr ahat and C1=L/v'+a ahat/(v v') where L here is the moment
norm. Through U the integral of the first variation of log P per
unit profile perturbation is bounded by

    m0 = 2 C_D (1 + ||Wbar|| ahat/v)/v' + U C1.

This integrates the exp(s) bound up to zero and C1 thereafter.
Past U add C1 t and absorb the linear term against the exponential
decay of Pbar/omega with residual rate gap=1-beta-a/right_Vmin-pr C1.
Hence the uniform P difference is bounded by pr times the maximum
Pbar/omega times exp(pr m0)(m0+C1/(e gap)). The product rule for
differences of Q=aP/V and (Q-W)/V gives delta_flow in the code.
Convolution with K multiplies the sum by at most kap and differentiation
commutes with this convolution since the profile is continuous across
knots with weighted bounded piecewise derivative. Adding the resulting
correction to the secant error encloses both Vbar' and V*' on the mesh.

## Additional B2 estimates

For both B2 modes a second composition bound uses signed hat
averages. First restrict the input to
the finite interior. For j>0 set b_j=int phi_j h / int phi_j in
unscaled coordinates, b_0=0. For the two interpolation columns use
the known additional factor 4t(1-t) at fractional position t. Its
integral against a hat in log measure is at most (exp(H)-1)/3 by
direct integration. For general columns use the full hat masses.
In normalized coordinates the projected part of B Pi K0 applied to
the hat approximation is (B-I)b plus the finite defect times b.
The residual moment comes solely from phi_0 h. The D response is
controlled by the mean deviation against each hat, at most half
the oscillation for separated intervals. For touching intervals
the logarithmic variance estimate uses support length H and mass m,
giving for H<0.6 the bound

    (sqrt(2 H m)+m exp(H) H (log(2/H)+1/2))/pi.

Indeed the uniform log-distance variance across the singularity is
at most two. Remove its mean, drop the hat in the squared log integral
and apply Cauchy-Schwarz. The remaining smooth error follows from
exp(-u)<=tanh(u)/u<=1. The rough bound uses the integrated absolute
log after subtracting log(H/2), doubled for centering. Exterior points
are covered by monotonicity of pairwise differences under translation
away from the singularity. The original D column method treats the
two omitted rays separately. The smaller of the two complete estimates
is valid for each column.

For the second mode alone use

    ||h||new=max(ess sup |h|/(omega alpha),512 |ell(h)|).

The exact alpha in local.py is 0.02 plus 49 layers of height 0.02
on the listed millilog intervals. Thus 0.02<=alpha<=1. The inverse
row sums were used only to propose the layers. For the derivative
input put n=1/512. Each layer bounds D*h by the original estimate
intersected with sup(omega)(k length + int D^-). Before the layer
starts, distance d>0, also use sup(omega) length |D(d)| and bound
the oscillation by sup(omega) H |D(d)| by monotonicity and integration
of the translated kernel. Superpose the layers. All profile errors
continue using the original unit ball. For the output divide each
lift by the panel minimum alpha. Append the signed row
512 ell_nodes B to the propagations. In the averaged moment row
the identity on the hat part cancels the -I in B-I, leaving
512 ell_nodes B b plus the residual moment, residual propagated
row and finite defect. The finite uncertainty conversion costs at
most 512 L, larger than 1/0.02. The eigenvalue radius in this norm
is r0/512.

## Conclusions

The strict polynomial test gives a self-map and contraction for
f mapped to f-A(f-G). The derivative estimate below one implies
A D_f F is invertible, so A is onto. It differs from identity by
finite rank, hence is injective as well. This gives a zero of F
and invertibility of D_f F there. Positive ell(f) excludes the
trivial solution. radius.py checks separation from all five specified
values allowing the entire uncertainty in c.

For frozen positive mu the bounded Volterra equations define a
linear operator L_mu on f with z(0)=ell(f)/mu in physical coordinates.
At the zero D_f G h=L_mu h+ell(h) (partial_mu L_mu) f.
A second eigenvector can be adjusted by f to have zero moment,
contradicting injectivity of D_f F. A Jordan vector would satisfy
(I-L_mu)h=(partial_mu L_mu)f by differentiating the frozen equations
with the inhomogeneous eigenvector source. Adding a multiple of f to
make ell(h)=1 again contradicts injectivity. This proves algebraic
simplicity only in the stated class with bounded Phi/(X P*) at zero.
Indeed the homogeneous solution for the z equation behaves as
X^(-2mu/a) near zero. The boundedness condition selects the unique
Volterra solution even in the presence of an inhomogeneous source.
For a Jordan vector the forcing in z is -z* and the additional forcing
in f is -P*z*/V*-f*, exactly the derivative at fixed input f*.
The limiting z value is (ell(h)-1)/mu. In physical coordinates the
dilation generator is (W*', X(Q*-P*)), with the prime denoting d/ds.

The equations imply f'=O(X) at the origin. On each compact subset
of the positive half-line the right sides and 1/V are bounded.
Thus f'/X is bounded on every compact interval up to zero and f has a
locally Lipschitz odd extension. Local Holder regularity of f implies the same regularity
for the anchored even velocity ratio int_0^1 Hf(tX)dt by localization
and the weighted tail. In the two Volterra formulas change the source
point to tX. Extract the powers t^(2mu/a-1) for z and t^(2(1+mu)/a)
for f/X. Remaining kernel factors use the smooth primitive of
(1/V-2/a)/X and smooth profile coefficients. Both powers are integrable
and physical differentiation of scaled functions introduces powers
of t. Thus z and f/X retain the local Holder order, and the f equation
gives that order for the physical derivative of f. Induction yields
smooth parity extensions and XPz=X^2+O(X^4). This establishes linear
instability and lower bounds on the number of unstable modes only.

## B3 first unstable mode

Use the same ordinary weighted space and signed composition as for
the first B2 mode. This time the center grid has rate 40, degree 46,
and 36 near cells in each direction, so the near cutoff remains 0.9.
Subcells split at every multiple of 25 millilog units. The projection
uses 1506 nodes. Caching the signed logarithmic primitives by integer
gap, subcell width and degree is exact because these quantities determine
both arguments and the removable endpoint cases. The precision is fixed
at 712 bits during these evaluations.

For B3 the profile input is rounded up to pr=6.333e-11. The slope
comparison also has a cellwise version. Let v be a center lower bound,
b=v-pr dv, p and w upper bounds on Pbar/omega and |Wbar|/omega, E the
bound on |Delta(a/V)|/pr, and M the cumulative bound on |Delta log P|/pr
including this cell. Then

    |Delta Q|/(pr omega) <= dq = p (E+(a+pr L) M exp(pr M)/b)
    |Delta((Q-W)/V)|/omega <= pr ((dq+1)/b+(a p/v+w) dv/(v b)).

Here L is the moment norm. At X<=exp(-64) use dv=L/2+C_D exp(-64)
and E=M=2 C_D exp(-64)(1+||Wbar|| dv/v)/b. On finite cells use the
smaller raw and origin-subtracted bounds for E given above, bounding
|Z| by C_D ||Wbar|| X. Beyond U use E=L/b+a ahat/(vb), dv=ahat,
w=0, p=Pbar(U)/omega(U), and effective M=M(U)+E/(e gap), where
gap=1-beta-a/v-pr E>0. The same decaying envelope argument pays
for this effective value even though the unweighted M is unbounded.
The smaller whole-line bound on the flow variation is added to the
maximum of the four residual estimates before convolution.

The second derivative bound covers radius 1e-5. The reported r_star
is rounded down from the smaller of the validation radius and the
polynomial vertex. The code selects r0 above the smaller root and
independently rechecks both strict polynomial inequalities after
outward conversion. The mode number refers only to the numerical
target. The proof does not order the rest of the spectrum.
