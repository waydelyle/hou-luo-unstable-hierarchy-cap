#!/usr/bin/env python3
"""Independent SymPy symbolic audit of:
1. Lemma 6(i) (triangular form for eigenpairs),
2. Lemma 7 (eigenpair and profile S-coefficients: sy, sd, sn, sv and cm, cd0, cl, cz;
   the profile case takes the variation equations (6.2) as input),
3. Lemma 10 (homogeneous-solution identity for T * z_h). Algebraic simplicity is
   Proposition 11, which is proved analytically and not checked here.
"""
import sympy as sp

s = sp.Symbol('s', real=True)
a, mu, nu = sp.symbols('a mu nu', real=True)
V = sp.Function('V')(s)
W = sp.Function('W')(s)
P = sp.Function('P')(s)
z = sp.Function('z')(s)
u = sp.Function('u')(s)
gam = sp.Function('gam')(s)  # G / X
T = sp.Function('T')(s)      # (1 - mu/a) * G_prof / X
y = sp.Function('y')(s)
delta = sp.Function('delta')(s)
vD = sp.Function('vD')(s)

Vs = sp.diff(V, s)
X = sp.exp(s)
p = sp.Function('p')(s)
w = sp.Function('w')(s)
q = a * p / V
v = vD - nu / 2
Z = V - a / 2

# 1. Check Lemma 6(i): eigenpair triangular form
tp_expr = ((a - mu) * p / V - T) / V - T
yp_expr = (-mu * y - a * v / V - nu * z) / V
yp_61 = -mu / V * y - (Z / V + (z - 1)) / V * nu - a / V**2 * vD
assert sp.simplify(yp_expr - yp_61) == 0, f"Lemma 6(i) y' mismatch: {sp.simplify(yp_expr - yp_61)}"
print("PASS: Lemma 6(i) y' identity exact")

g_h = X * (T * y + delta)
gh_lhs = V * sp.diff(g_h, s) + (1 + mu) * g_h
gh_rhs = (a - mu) * (X * p / V) * y - nu * (X * p / V * z + X * gam) - (2 * X * q - X * w) / V * v
eq_delta = sp.simplify((gh_lhs - gh_rhs) / X).subs({sp.diff(T, s): tp_expr, sp.diff(y, s): yp_expr})
deltap_true = sp.solve(eq_delta, sp.diff(delta, s))[0]
b_61 = (a * T - 2 * q + w) / V**2
deltap_61 = -(1 + (1 + mu) / V) * delta + ((T * z - p * z / V - gam) / V - b_61 / 2) * nu + b_61 * vD
assert sp.simplify(deltap_true - deltap_61) == 0, f"Lemma 6(i) delta' mismatch: {sp.simplify(deltap_true - deltap_61)}"
print("PASS: Lemma 6(i) delta' identity exact")

# 2. Check Lemma 7 (eigenpair R, c_b, and S = R' - c_b'*v)
Fx_true = ((a - mu) * p / V * y - (1 + mu) * (T * y + delta) - nu * (p / V * z + gam) - (2 * q - w) / V * v) / V
cy = ((a - mu) * p / V - (1 + mu) * T) / V
cd0 = -(1 + mu) / V
cnu = -p * z / V**2 - gam / V
cb = (2 * q - w) / V**2
R_expr = cy * y + cd0 * delta + cnu * nu
assert sp.simplify(Fx_true - (R_expr - cb * v)) == 0
print("PASS: Lemma 7 F_X = R - c_b*v exact")

ps_expr = p * (a / V - 2)
qp_expr = sp.diff(a * p / V, s).subs(sp.diff(p, s), ps_expr)
ws_sym = sp.Symbol('ws')  # ws = W'/X, so w' = (W/X)' = ws - w
wp_expr = ws_sym - w
rd = 1 + (1 + mu) / V
zs_expr = -(mu * z + a * u / V) / V
gp_expr = ((a - mu) * p * z - (2 * q - w) * u) / V**2 - rd * gam

subs_all = {
    sp.diff(p, s): ps_expr,
    sp.diff(w, s): wp_expr,
    sp.diff(T, s): tp_expr,
    sp.diff(z, s): zs_expr,
    sp.diff(gam, s): gp_expr,
    sp.diff(y, s): yp_61,
    sp.diff(delta, s): deltap_61,
}
S_true = sp.diff(R_expr, s) - sp.diff(cb, s) * v
S_true = sp.simplify(S_true.subs(subs_all))

ps_code = p * (a / V - 2)
qp_code = q * (a / V - 2 - Vs / V)
tp_code = ((a - mu) * p / V - T) / V - T
gp_code = ((a - mu) * p * z - (2 * q - w) * u) / V**2 - rd * gam
cy_code = ((a - mu) * p / V - (1 + mu) * T) / V
cyp_code = ((a - mu) * (ps_code - p * Vs / V) / V - (1 + mu) * tp_code) / V - cy_code * Vs / V
cd0_code = -(1 + mu) / V
cnp_code = -(ps_code * z + p * zs_expr - 2 * p * z * Vs / V) / V**2 - (gp_code - gam * Vs / V) / V
cb_code = (2 * q - w) / V**2
cp_code = (2 * qp_code - ws_sym + w) / V**2 - 2 * cb_code * Vs / V
yd_code = -(Z / V + z - 1) / V
dd_code = (T * z - p * z / V - gam) / V - b_61 / 2
ry_code = mu / V
sy_code = cyp_code - ry_code * cy_code
sd_code = -cd0_code * (Vs / V + rd)
sn_code = cnp_code + cy_code * yd_code + cd0_code * dd_code + cp_code / 2
sv_code = -a * cy_code / V**2 + cd0_code * b_61 - cp_code

S_code = sy_code * y + sd_code * delta + sn_code * nu + sv_code * vD
diff_S = sp.simplify(S_true - S_code)
assert diff_S == 0, f"bounds.py S mismatch: {diff_S}"
print("PASS: eigenpair bounds.py S (sy, sd, sn, sv) matches exact symbolic derivation identically (0 remainder)")

# 3. Check Lemma 10 identity: V*(T_star * z_h)' + (1+mu)*(T_star * z_h) = (a - mu)*(P/V)*z_h
Wstar = sp.Function('Wstar')(s)
zh = sp.Function('zh')(s)
Tstar = (1 - mu / a) * Wstar
lhs_L10 = V * sp.diff(Tstar * zh, s) + (1 + mu) * Tstar * zh
lhs_L10 = lhs_L10.subs({
    sp.diff(Wstar, s): (a * P / V - Wstar) / V,
    sp.diff(zh, s): -mu * zh / V,
})
assert sp.simplify(lhs_L10 - (a - mu) * (P / V) * zh) == 0
print("PASS: Lemma 10 identity V*(T*z_h)' + (1+mu)*T*z_h == (a-mu)*(P/V)*z_h exact")

# 4. Check profile/bounds.py S-coefficients
g = sp.Function('g')(s)  # G/X
m_var = sp.Function('m')(s)
dm = Z / V**2
b_prof = ((1 + a) * g - 2 * q) / V**2
a_prof = (q / a - g) / V + b_prof / 2
rateD = 1 + 1 / V
mp_62 = nu * Z / V**2 - a / V**2 * vD
dp_62 = -rateD * delta + a_prof * nu + b_prof * vD
v_prof = vD + nu / 2
Fx_prof = (q * m_var - (g * m_var + delta) + (q / a) * nu - (2 * q - g) / V * v_prof) / V
gp_prof = (q - g) / V - g
subs_prof = {
    sp.diff(p, s): ps_expr,
    sp.diff(g, s): gp_prof,
    sp.diff(m_var, s): mp_62,
    sp.diff(delta, s): dp_62,
}
cb_prof = (2 * q - g) / V**2
R_prof = Fx_prof + cb_prof * v_prof
S_prof_true = sp.simplify((sp.diff(R_prof, s) - sp.diff(cb_prof, s) * v_prof).subs(subs_prof))

gs_code = (q - g) / V
cm_code = (qp_code - gp_prof - gs_code * Vs) / V
cp_prof_code = (2 * qp_code - gp_prof) / V**2 - 2 * cb_prof * Vs / V
cd0_prof_code = rateD / V + Vs / V**2
cl_code = gs_code * dm + (qp_code - q * Vs / V) / (a * V) - a_prof / V - cp_prof_code / 2
cz_code = -gs_code * a / V**2 - b_prof / V - cp_prof_code
S_prof_code = cm_code * m_var + cd0_prof_code * delta + cl_code * nu + cz_code * vD
diff_Sp = sp.simplify(S_prof_true - S_prof_code)
assert diff_Sp == 0, f"profile/bounds.py S mismatch: {diff_Sp}"
print("PASS: profile/bounds.py S (cm, cd0, cl, cz) matches exact symbolic derivation identically (0 remainder)")
