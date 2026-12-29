"""Positive ODE comparisons, both profile differences and the full product ball."""
from matrix import *
def mx(*v): return max(up(t) for t in v)
def mn(*v): return min(up(t) for t in v)
epsD=Ak(xs)+k*xs.log()+k
assert epsD>0
kap=lh/2+epsD*supom
rst=R('1e-4')
Lmom=R(512)
nl=1/Lmom
def propagate(state,dt,V,a,mu,slope,Za,du,vs,Z,Zeta,G,U,C,H,mb,e1,pr):
    # |Zbar| (here Z means eigen z), |Zbar-1|, |Gbar|/omega, |u|
    # C=Pbar/(Vbar omega), H=(2Qbar-Wbar)/(Vbar omega)
    # mb bounds integral of the profile log derivative, or its
    # effective value after multiplying by P on the open right ray.
    vp=V+big(pr*du)
    ap=a+big(pr*lh)
    assert vp>0 and ap>0 and mu>2*lh*rst and C>=0
    rel=(mb+du/vp)*(pr*mb).exp()
    cp=up(C*(1+pr*rel))
    dc=up(C*rel)
    da=up(ab(a-mu)*dc+lh*cp)
    dh=up((2*(lh*C+ap*dc)+1+H*du)/vp)
    hp=up(H+pr*dh)
    amp=up((ab(ap-mu)+lh*rst)*cp)
    new=[]
    def solve(source,rate,vel=vp):
        assert rate>0 and source>=0
        target=source/rate
        old=state[len(new)]
        if dt is None: end=up(target)
        else:
            e=(-dt*rate/vel).exp()
            assert 0<e<1
            end=up(e*old+(1-e)*target)
        new.append(end)
        return max(old,end)
    # Differences per unit profile error at fixed fbar.
    dz=solve(U*e1+du*vs,mu)
    gp=(ab(a-mu)*C*Z+H*U+(1+mu)*G)/V
    dG=solve(da*Z+amp*dz+dh*U+du*gp,1+mu+slope*vp)
    # For all f,W use z-z(fbar,W)=O(rst*y), similarly G.
    # Bound y and g by solving at fbar,W then extending via
    # differential inequalities for z and G on the f-radius.
    zbase=up(Z+pr*dz)
    gbase=up(G+pr*dG)
    vbar,vd=Za
    mu0=mu-nl*rst
    zf=solve(ap*vbar/vp+nl*zbase,mu0)
    gf=solve(amp*zf+nl*(cp*zbase+gbase)+hp*vbar,1+mu0+slope*vp)
    zball=zbase+rst*zf
    gball=gbase+rst*gf
    yz=mn(ap*vbar/vp+nl*zball,(ap*vd+nl*(ab(V-a/2)+pr*vd))/vp+nl*(Zeta+pr*dz+rst*zf))
    y=solve(yz,mu0)
    g=solve(amp*y+nl*(cp*zball+gball)+hp*vbar,1+mu0+slope*vp)
    # Mixed first differences for the derivative at fbar.
    yp=(a*vbar/V+nl*Z+mu*y)/V
    dy=solve(vbar*e1+nl*dz+du*yp,mu)
    gprime=(ab(a-mu)*C*y+nl*(C*Z+G)+H*vbar+(1+mu)*g)/V
    dg=solve(da*y+amp*dy+nl*(dc*Z+cp*dz+dG)+dh*vbar+du*gprime,1+mu+slope*vp)
    y2=solve(2*nl*y,mu0)
    g2=solve(amp*y2+2*nl*(cp*y+g),1+mu0+slope*vp)
    return new,(dG,dg,g2)
