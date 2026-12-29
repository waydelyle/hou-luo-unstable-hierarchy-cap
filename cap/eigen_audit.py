"""Independent validation of the left ray, profile slope and right decay."""
if not __debug__: raise RuntimeError("Enable Python assertions")
from matrix import *

def left_hessian(state, V, a, mu, pr, rst, nbound, p_over_x, x0):
    # On the entire ray X<=x0. y,g are unit first variations, state[5]
    # controls g/omega and hence g/X. z2 and g2 are mixed variations.
    vp=V+big(pr*ah)
    ap=a+big(pr*lh)
    mu_ball=mu+big(nbound*rst)
    assert vp>0 and ap>0 and mu_ball>0 and len(state)==10
    # P*/X via the same integrated origin estimate, independent of Pbar.
    p=p_over_x
    # G_A/X is bounded by the stationary target for the full profile ball.
    tau=up(ab(1-mu_ball/ap)*ap*p/(vp*(1+vp)))
    yb=state[4]
    db=up(state[5]+tau*yb)
    # Per moment factor, Del_2=(g_2-T y_2)/X. Never divide db by 2.
    Del_2=up((p/vp*yb+db)/(vp+1+mu_ball))
    assert Del_2>0
    # The symmetric Hessian has two moment factors, one for each source.
    bound=up((2*nbound*Del_2+tau*state[8])*x0/omega(x0))
    state[9]=bound
    return dict(Del_2=Del_2,db=db,yb=yb,g2_over_omega=bound,
                dG_over_omega=state[1],dg_over_omega=state[7])

def slope_error(doc, panels, pr, kap, secant):
    """Bound both |Vbar' - Vhat'| (bounded directly by `secant`, which is all that
    the interpolation error at the center requires) and |V*' - Vhat'| on the entire
    profile ball ||W - Wbar|| <= pr.

    Specifically:
      |W*' - Wbar'| / omega <= |Delta((Q - W)/V)| / omega + |Rbar| / (Vbar * omega),
    where the interior residual |Rbar| includes both `max_rw` (residual evaluated
    with the polynomial Phat) and the exact Pbar - Phat mismatch term
    `a * maxP * expm1(p_error) / Vmin`. Applying K to this weighted difference
    costs at most `kap`, so `Vs_error = secant + correction` encloses both
    |Vbar' - Vhat'| and |V*' - Vhat'|.
    """
    c,wn,ve,pe,scale=[R(doc[key]) for key in ('c','Wnorm','V_error','p_error','Pscale')]
    a=c-2
    vl=R(doc['Vmin']).lower()
    vp=(vl-pr*ah).lower()
    assert vp>0 and len(panels)==J and a>pr*lh
    x0=R(L).exp()
    V=a/2+big(cd*wn*x0)
    P=(2*cd*wn*x0/V).exp()
    wo=R(doc['W0'])/x0
    # Wbar'=Wbar on the linear origin extension.
    origin=up(ab((V+1)*wo-a*(big(2*cd*wn*x0/V)).exp()/V)*x0/(V*omega(x0)))
    assert V>0 and wo>0
    maxP=up(P*x0/omega(x0))
    for j,(w,p,v,*_) in enumerate(panels):
        x=(L+R(j)/rate).exp()
        om=min(omega(x).lower(),omega(q*x).lower())
        maxP=max(maxP,up(scale*mag(p)*pe.exp()/om))
    # Last interval, including the derivative of its affine ramp.
    V=v(unit)+big(ve)
    ramp=up((mag(arg*w.derivative())+(mag(w)+a*scale*mag(p)*pe.exp()/V)/V)/om)
    vr=R(doc['right_Vmin'])
    pu=up(scale*ab(p(1))*pe.exp()/omega(R(U).exp()))
    # Past U, Wbar and its derivative vanish, Pbar/omega <= pu exp(-dec*t).
    dec=1-be-a/vr
    C1=lh/vp+a*ah/(vl*vp)
    assert V>0 and dec>pr*C1 and vr>=vl and vr>0
    ray=up(a*pu/vr**2)
    # Include both the Phat interior residual (max_rw) and the Pbar - Phat mismatch.
    interior=up((R(doc['max_rw'])+a*maxP*pe.expm1()/vl)/vl)
    residual=max(origin,interior,ramp,ray)
    # Uniform bound for |Delta log P|/pr up to U. Integrate exp(s) on s<=0.
    m0=2*cd*(1+wn*ah/vl)/vp+U*C1
    # For t>0 past U, (m0+C1*t) exp(-(dec-pr*C1)*t) <= m0+C1/(e*gap).
    maxP=max(maxP,pu)
    deltaP=up(pr*maxP*(pr*m0).exp()*(m0+C1/(one.exp()*(dec-pr*C1))))
    Q=up(a*maxP/vl)
    deltaQ=up((a+pr*lh)*deltaP/vp+pr*maxP*C1)
    deltaFlow=up((deltaQ+pr)/vp+(Q+wn)*pr*ah/(vl*vp))
    correction=up(kap*(deltaFlow+residual))
    vse=up(secant+correction)
    assert all(v>0 for v in (origin,interior,ramp,ray,correction)) and vse>secant
    return vse,dict(residual_over_V_omega=dict(origin=origin,interior=interior,ramp=ramp,tail=ray),
                    delta_flow=deltaFlow,K_correction=correction,secant=secant,Vs_error=vse)

def right_decay(vl, a, pr):
    C1=R(2)
    assert vl>pr*ah and lh/(vl-pr*ah)+a*ah/(vl*(vl-pr*ah))<C1
    exponent=up(a/vl-1+be+pr*C1)
    assert exponent<0 and C1/(-exponent*one.exp())<4
    return exponent
