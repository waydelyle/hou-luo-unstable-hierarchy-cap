"""Refine the global slope error using the same differences on shorter panels."""
from eigen_audit import *
from eigen_audit import slope_error as global_slope

def slope_error(doc, panels, pr, kap, secant):
    coarse,details=global_slope(doc,panels,pr,kap,secant)
    c,wn,ve,pe,scale=[R(doc[key]) for key in ('c','Wnorm','V_error','p_error','Pscale')]
    a=c-2
    def variation(v,dv,x):
        # Upper bound on |Delta(a/V)|/pr on the whole cell.
        b=v-pr*dv
        assert b>0
        return min(up(lh/b+a*dv/(b*v)),up(2*cd*x*(1+wn*dv/v)/b))
    def flow(v,dv,p,w,E,M):
        # p and w majorize the center profiles divided by omega.
        b=v-pr*dv
        assert b>0
        dq=p*(E+(a+pr*lh)/b*M*(pr*M).exp())
        return up(pr*((dq+1)/b+(a*p/v+w)*dv/(v*b)))
    x=R(L).exp()
    v=(a/2-cd*wn*x).lower()
    dv=up(lh/2+cd*x)
    M=up(2*cd*x*(1+wn*dv/v)/(v-pr*dv))
    p=up((2*cd*wn*x/v).exp()*x/omega(x))
    bound=flow(v,dv,p,wn,M,M)
    for j,(w,p,v,*_) in enumerate(panels):
        x=(L+R(j)/rate).exp()
        om=min(omega(x).lower(),omega(q*x).lower())
        v=(v(unit)-ve).lower()
        dv=min(up(ah),up(lh/2+cd*q*x))
        E=variation(v,dv,q*x)
        M=up(M+step*E)
        bound=max(bound,flow(v,dv,scale*mag(p)*pe.exp()/om,mag(w)/om,E,M))
    v=R(doc['right_Vmin']).lower()
    E=up(lh/(v-pr*ah)+a*ah/(v*(v-pr*ah)))
    gap=1-be-a/v-pr*E
    assert gap>0
    pu=up(scale*ab(p(1))*pe.exp()/omega(R(U).exp()))
    bound=max(bound,flow(v,ah,pu,zero,E,M+E/(gap*one.exp())))
    details['global_delta_flow']=details['delta_flow']
    details['delta_flow']=min(details['delta_flow'],bound)
    details['K_correction']=up(kap*(details['delta_flow']+max(details['residual_over_V_omega'].values())))
    details['Vs_error']=up(secant+details['K_correction'])
    assert secant<details['Vs_error']<=coarse
    return details['Vs_error'],details
