"""Rigorous interpolation, exterior, second variation and functional majorants."""
from local import *
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from eigen_audit import left_hessian, slope_error, right_decay
ctx.prec=128

def maximum(*args):return max(t.upper() for t in args)
def minimum(*args):return min(t.lower() for t in args)
def small(*args):return min(t.upper() for t in args)
def up(t):return t.upper()
def ab(t):return t.abs_upper()
def big(t):return R(0,t)
def read_binary(rows):
    # Restore every stored bit of the binary B.
    with ctx.workprec(180):
        B=Mat([[R(a)*R(2)**b for a,b in row] for row in rows])
        assert all(x.is_exact() for x in B)
        return B
def secant(doc,panels):
    ws=max(mag(w.derivative()*arg) for w,p,v,*_ in panels)
    vss=max(mag((v.derivative()*arg).derivative()*arg) for w,p,v,*_ in panels)
    assert ws>R(doc['W0'])
    delta=R('1e-10')
    assert 0<delta<step/2 and ws>0 and vss>0
    return up(2*R(doc['V_error'])/delta+ws*MK(delta)+vss*delta)
def advance(old,target,decay):
    # Convex interval update, with a signed target if needed.
    return old*decay+(1-decay)*target
def raise_to(old,target,decay):
    # Positive upper solution; use a safe upper endpoint regardless of monotonicity.
    return advance(old,target,decay).upper()
def epD():
    return Ak(xs)+k*xs.log()+k
def dminus(s):
    # Integral of D^- from -infty to s.
    if s<xs.log():return zero
    if s>30:return epD() + big(R('1e-24'))
    x=s.exp()
    val=(-2*R(2).log()/pi if s.is_zero() else Ak(x))+k*s
    assert s>xs.log()
    return Ak(xs)+k*xs.log()-val
@lru_cache(None)
def panel_moduli(ms):
    H=R(ms)/1000
    # Average log separation of two uniformly paired points on either
    # side of an interpolation point. M_K is concave, M_K,1 increasing.
    assert 0<H<=1
    mean=small(H,H.expm1()/2)
    m0,m1=moduli(H,76)
    mavg=MK(mean)
    assert mavg>0 and mean>0
    return mean,small(m0,mavg),m1
def sbounds(ed,info,panels):
    c,a,ve,pe,fe,scale,mu,ze,ge,shift=info
    vse,slopes=slope_error(doc,panels,pr,kap,secant(doc,panels))
    ss=[R(j)/1000 for j in ed]
    ex=[s.exp() for s in ss]
    om=[omega(x) for x in ex]
    wn=R(doc['Wnorm'])
    fn=R(eig['fn'])
    ue=R(eig['u_error'])
    init=-30000
    x0=(R(init)/1000).exp()
    assert x0<ex[0]<R('1e-5') and mu>0 and a>0
    def origin(x):
        Z=big(cd*wn*x)
        V=a/2+Z
        p=big(2*cd*wn*x/V).exp()
        q=a*p/V
        ga=q/(1+V)
        w=ga+big(fe)
        T=(1-mu/a)*ga
        u=-mu/2+big(cd*fn*x)
        zz=big(x*(mu*cd*wn+a*cd*fn)/(V*(V+mu)))
        z=1+zz
        gae=((a-mu)*p*z-(2*q-w)*u)/(V*(1+mu+V))
        b=(a*T-2*q+w)/V**2
        D=((T*z-p*z/V-gae)/V-b/2)/(1+(1+mu)/V)
        M=-(Z/V+zz)/(mu+V)
        my=up(a*cd*x/((mu+V)*V))
        dd=up(ab(b)*cd*x/(1+(1+mu)/V))
        assert V>0 and p>0 and q>0
        return V,p,q,w,u,z,gae,T,M,D,my,dd
    *_,T,M,D,my,dd=origin(ex[0])
    d0=-4/(c+2*mu)**2
    left=up(2*ex[0]/om[0]*(nl*ab(T*M+D-d0)+ab(T)*my+dd))
    assert D.overlaps(d0)
    V,p,q,w,u,z,gae,T,M,D,my,dd=origin(x0)
    yinit,dinit=my,dd; dz=dd
    *_,Ts,Ms,Ds,ys,ds=origin(R(-32).exp())
    assert 3*(lh*ab(Ms)+ys)<100000*R(-32).exp() and 3*(lh*ab(Ds)+ds)<1000
    vp=V+big(pr*ah)
    mb=up(2*(cd*x0/vp+cd*wn*x0*ah/(vp*V)))
    vs=ab((mu*z+a*u/V)/V)
    state,base=propagate([zero]*10,None,V,a,mu,zero,(kap,up(cd*x0)),ah,vs,ab(z),ab(z-1),up(ab(gae)*x0/omega(x0)),ab(u),up(ab(p/V)*x0/omega(x0)),up(ab((2*q-w)/V)*x0/omega(x0)),mb,mb,pr)
    # The first comparison uses stationary targets on the whole negative ray.
    # The weight slope is nonnegative there and X/omega increases with X.
    assert x0<1 and vp>0
    pleft=up((2*cd*(wn+pr)*x0/vp).exp())
    left_data=left_hessian(state,V,a,mu,pr,rst,nl,pleft,x0)
    base=state[1],state[7],state[9]
    gamma_pad=zero
    Jm=[];Jd=[];El=[];Tr=[];Yr=[];Gnodes=[]
    Es=[];Ek=[];Nvals=[];Kn=[];CW=[];CF=[]
    for i,end in enumerate(ed):
        start=ed[i-1] if i else init
        dr=1 if -2000<=start<=500 else (5 if -5000<=start<=3000 else 25)
        cells=sorted(set([start,end]+list(range((start//dr+1)*dr,end,dr))+list(range((start//50+1)*50,end,50))))
        sr=lr=cr=J=F=zero
        E=Y=one
        wc,fc,nc=base if i==0 else (zero,zero,zero)
        for A,B in zip(cells,cells[1:]):
            assert A<B<=50*(A//50+1) and 0<=A//50-L*rate<len(panels)-1
            W,P,Vh,f,zh,uh=panels[A//50-L*rate]
            x=(R(A)/1000).exp()
            dt=R(B-A)/1000
            xx=x.union(x*dt.exp())
            t=((R(A%50)/1000).union(R(B-A+A%50)/1000).exp()-m)/h
            V=Vh(t)+big(ve)
            Vs=(Vh.derivative()*arg)(t)+big(vse)
            r=(1+4*xx**2)**(R(5)/8)
            assert V>0 and r>0
            def div(poly):
                b=poly(0)/m
                return (b+(poly-b*Poly([m,h]))(t)/(m+h*t))/((R(A//50)/rate).exp())
            w=div(W)
            ws=div(arg*W.derivative())
            p=scale*div(P)*(1+big(pe.expm1()))
            q=a*p/V
            T=(1-mu/a)*(w+big(fe/r))
            z=zh(t)+shift+big(ze)
            u=uh(t)+big(ue)
            gam_bar=div(f)+big(ge/r)
            Z=V-a/2
            yd=-(Z/V+z-1)/V
            b=(a*T-2*q+w)/V**2
            vd=small(cd*xx,kap)
            vd0=vd
            vd=zlocal(B,vd)
            zs=-(mu*z+a*u/V)/V
            slope=(1-(1+be)*4*xx**2/(1+4*xx**2)).intersection((-be).union(one))
            dv=small(ah,lh/2+vd0)
            vp=V+big(pr*dv)
            e1=small(2*(vd0/vp+ab(Z)*dv/(vp*V)),lh/vp+a*dv/(vp*V))
            mb=up(mb+dt*e1)
            vs=small(kap,kbeta*R(2)**(-1-be)*xx**(-be))
            state,(wc1,fc1,nc1)=propagate(state,dt,V,a,mu,slope,(vs,vd0),dv,ab(zs),ab(z),ab(z-1),ab(gam_bar*r),ab(u),ab(p*r/V),ab((2*q-w)*r/V),mb,e1,pr)
            wc=max(wc,wc1);fc=max(fc,fc1);nc=max(nc,nc1)
            # Include the true profile shift after computing its independent bound.
            # Both Gbar/X and G(fbar,W*)/X lie in this interval.
            gam=div(f)+big((ge+pr*wc1)/r)
            gamma_pad=max(gamma_pad,up(ge+pr*wc1))
            dd=(T*z-p*z/V-gam)/V-b/2
            ry=mu/V
            rd=1+(1+mu)/V
            ey=(-dt*ry).exp()
            edd=(-dt*rd).exp()
            assert 0<ey<1 and 0<edd<1
            Mn=advance(M,yd/ry,ey)
            Dn=advance(D,dd/rd,edd)
            myn=raise_to(my,a*vd/V**2/ry,ey)
            ddn=raise_to(dz,ab(b)*vd/rd,edd)
            J=raise_to(J,a/V**2/ry,ey)
            F=raise_to(F,ab(b)/rd,edd)
            Y*=ey
            E*=edd
            if i:
                ps=p*(a/V-2)
                qp=q*(a/V-2-Vs/V)
                tp=((a-mu)*p/V-T)/V-T
                gp=((a-mu)*p*z-(2*q-w)*u)/V**2-rd*gam
                cy=((a-mu)*p/V-(1+mu)*T)/V
                cyp=((a-mu)*(ps-p*Vs/V)/V-(1+mu)*tp)/V-cy*Vs/V
                cd0=-(1+mu)/V
                cnp=-(ps*z+p*zs-2*p*z*Vs/V)/V**2-(gp-gam*Vs/V)/V
                cb=(2*q-w)/V**2
                cp=(2*qp-ws+w)/V**2-2*cb*Vs/V
                sy=cyp-ry*cy
                sd=-cd0*(Vs/V+rd)
                sn=cnp+cy*yd+cd0*dd+cp/2
                sv=-a*cy/V**2+cd0*b-cp
                S=nl*ab(sy*M.union(Mn)+sd*D.union(Dn)+sn)+ab(sy)*max(my,myn)+ab(sd)*max(dz,ddn)+ab(sv)*vd
                sr=max(sr,up(S));lr=max(lr,ab(cb));cr=max(cr,ab(cp))
            M,D,my,dz=Mn,Dn,myn,ddn
        if i:
            width=(ex[i]-ex[i-1])/(4*minimum(om[i-1],om[i]))
            H=R(end-start)/1000
            mean,mavg,m1=panel_moduli(end-start)
            Es.append(up(width*mean*sr))
            Ek.append(up(width*(lr+H*cr)*osclocal(end,H,small(supom*mavg,2*cd*ex[i],ex[i]*m1))))
        ratio=ex[i]/om[i]
        Gn=T*ratio
        El.append(Gn*M+D*ratio)
        Kn.append(up(nl*ab(El[-1])+ab(Gn)*my+ratio*dz))
        Gnodes.append(Gn);Jm.append(J);Jd.append(F);Tr.append(E);Yr.append(Y)
        Nvals.append(nc);CW.append(wc);CF.append(fc)
    # Infinite right ray, exact center and two ball estimates.
    vr=up(kbeta*R(2)**(-1-be)*ex[-1]**(-be))
    V0=c+big(wn*vr)
    vl=V0.lower()
    assert vl>2 and 1-be-a/vl>R('.5') and 1+mu>be*V0
    assert lh/(vl-pr*ah)+a*ah/(vl*(vl-pr*ah))<2 and pr<R('1e-6')
    exponent=right_decay(vl,a,pr)
    wt=max(up(mag(panels[j][0])/omega((L+R(j+1)/rate).exp())) for j in range(ed[-1]//50-L*rate,len(panels)))
    cr=up(ab(p*r)/vl)
    hr=up((2*a*cr+wt)/vl)
    ur=up(vr*fn)
    zr=maximum(ab(z),a*ur/(mu*vl))
    gr=maximum(ab(gam*r),(ab(a-mu)*cr*zr+hr*ur)/(1+mu-be*V0))
    yr=maximum(nl*ab(M)+my,(a*vr/vl+nl*zr)/mu)
    rt=maximum(Kn[-1],(ab(a-mu)*cr*yr+nl*(cr*zr+gr)+hr*vr)/(1+mu-be*V0))
    _,(wc,fc,nc)=propagate(state,None,V0,a,mu,-be,(vr,kap),ah,up((mu*zr+a*ur/vl)/vl),zr,zr+1,gr,ur,cr,hr,mb+4,R(2),pr)
    # Extend the finite gamma pad to both infinite rays using the global residual.
    gamma_pad=max(gamma_pad,up(ge+pr*max(CW+[wc])))
    def transfer(scale,decay):
        rows=[]
        for i,v in enumerate(scale):
            row=[zero]*len(ed)
            for j in reversed(range(i+1)):
                row[j]=v
                v=v*decay[j]
            rows.append(row)
        return Mat(rows)
    st=dict(Es=Es,Ek=Ek,left=left,right=rt,Nvals=Nvals+[nc],Kn=Kn,CW=CW+[wc],CF=CF+[fc],
        El=El,Jm=Jm,Jd=Jd,yinit=yinit,dinit=dinit,Vs_error=vse,profile_slope=slopes,left_stationary=left_data,
        right_exponent=exponent,gamma_error_omega=gamma_pad)
    print('raw max',show({key:max(val) if isinstance(val,list) else val for key,val in st.items() if key not in ['El']}),flush=True)
    return st,transfer(Gnodes,Yr),transfer([x/w for x,w in zip(ex,om)],Tr)
def assemble(ed,doc,info,panels,B,md):
    def tick(s):
        times[s]=time.perf_counter()-tstart
        print(s,times[s],flush=True)
    tick('loaded')
    state,C,T=sbounds(ed,info,panels)
    tick('transport')
    ss=[R(t)/1000 for t in ed]
    ex=[t.exp() for t in ss]
    om=[omega(x) for x in ex]
    N=len(ed)
    def emb(v):
        return max([ab(v[0])]+[up(max(ab(v[i]*om[i]),ab(v[i+1]*om[i+1]))/minimum(om[i],om[i+1])) for i in range(N-1)])
    # Input vector one coefficient on each interval, including both tails.
    Es=[zero]+state['Es']+[zero]
    Ek=[zero]+state['Ek']+[zero]
    left=[state['left']]+[zero]*N
    right=[zero]*N+[state['right']]
    inputs=[[one]*(N+1),Es,Ek,left,right,state['Nvals'],state['CW'],state['CF']]
    assert all(len(u)==N+1 and all(z>=0 and z.is_exact() for z in u) for u in inputs)
    # integral and sup weight per panel, with exact tails majorized analytically
    oo=[ex[0]];ii=[ex[0]]
    for i in range(1,N):
        o=supom if ed[i-1]<=0<=ed[i] else maximum(om[i-1],om[i])
        oo.append(o);ii.append(o*(ss[i]-ss[i-1]))
    oo.append(R(2)**(-1-be)*ex[-1]**(-be));ii.append(oo[-1]/be)
    # |D| <= k 1_{r<0} + D^-; D^- rises then falls around zero.
    zmat=[]
    @lru_cache(None)
    def dm(s):return dminus(R(s)/1000)
    for i in range(N):
        row=[]
        for j in range(N+1):
            if i==j:v=epD()
            elif j<i:v=dm(ed[j]-ed[i-1])-(dm(ed[j-1]-ed[i-1]) if j else zero)
            else:v=(dm(ed[j]-ed[i]) if j<N else epD())-dm(ed[j-1]-ed[i])
            cost=up(oo[j]*v+(k*ii[j] if j<=i else zero))
            assert cost>=0
            row.append(cost)
        zmat.append(row)
    zval=(Mat(zmat)*Mat(inputs).transpose()).transpose().tolist()
    zval=[[small(z,cd*x*max(u)) for z,x in zip(row,ex)] for row,u in zip(zval,inputs)]
    ells=[small(lh*max(u),2*k*dot(u,ii)) for u in inputs]
    Bmom=Mat([[Lmom*e*w for e,w in zip(coeffs(ed)[3],om)]])*B
    Bplus=Mat(B.tolist()+Bmom.tolist())
    E=absmat(Bplus*Mat([state['El']]).transpose())
    CM=absmat(Bplus*C)
    TD=absmat(Bplus*T)
    zm=Mat([[a*z for a,z in zip(state['Jm'],row)] for row in zval]).transpose()
    zd=Mat([[a*z for a,z in zip(state['Jd'],row)] for row in zval]).transpose()
    out=E*Mat([ells])+CM*zm+TD*zd

    for i in range(N+1):
        for j,u in enumerate(inputs):
            out[i,j]+=max(u)*(state['yinit']*CM[i,0]+state['dinit']*TD[i,0])

    from averaging_local import improve
    core=[[zero]+u[1:-1]+[zero] for u in inputs]
    al=[floor.lower()]+[alpha(a,b) for a,b in zip(ed,ed[1:])]+[floor.lower()]
    def normlift(v,u):
        vec=[up((ab(v[0])+u[0])/al[0]),up(u[-1]/al[-1])]+[up((max(ab(v[i]*om[i]),ab(v[i+1]*om[i+1]))/minimum(om[i],om[i+1])+u[i+1])/al[i+1]) for i in range(N-1)]
        print('peak',ed[max(0,vec.index(max(vec))-2)],max(vec),flush=True)
        return max(vec)
    result=[maximum(normlift(row,u),row[N]+Lmom*t) for row,u,t in zip(out.transpose().tolist(),inputs,ells)]
    signed=improve(ed,om,oo,core,B,md,CM,TD,E,state,emb,normlift,Bmom,Lmom)
    # Reuse the raw positive transport for the contribution on both open rays.
    tails=[[u[0]]+[zero]*(N-1)+[u[-1]] for u in inputs]
    tz=(Mat(zmat)*Mat(tails).transpose()).transpose().tolist()
    tz=[[small(z,cd*x*max(u)) for z,x in zip(row,ex)] for row,u in zip(tz,tails)]
    tl=[small(lh*max(u),2*k*dot(u,ii)) for u in tails]
    tm=Mat([[a*z for a,z in zip(state['Jm'],row)] for row in tz]).transpose()
    td=Mat([[a*z for a,z in zip(state['Jd'],row)] for row in tz]).transpose()
    extra=E*Mat([tl])+CM*tm+TD*td
    for i in range(N+1):
        for j,u in enumerate(tails):
            extra[i,j]+=max(u)*(state['yinit']*CM[i,0]+state['dinit']*TD[i,0])
    better=[maximum(v+normlift(row,tails[j]),sc+row[N]+Lmom*tl[j]) for j,((v,sc),row) in enumerate(zip(signed,extra.transpose().tolist()))]
    print('direct',show(result),'averaged',show(better),flush=True)
    A,Zs,Zl,Zleft,Zright,Z2,CW,CF=[min(x,y) for x,y in zip(result,better)]
    kap=emb(state['Kn'])
    assert Lmom*lh>1/floor
    Z0=R(md['R_embedded'])*kap*Lmom*lh
    Zf=R(md['BdM_embedded'])*kap*Lmom*lh
    Z1=Zs+Zl+Zleft+Zright+Zf+pr*CF
    Y=A*R(eig['ferr'])+pr*CW
    tick('composition')
    summary=dict(N=N,A=A,Knode=max(state['Kn']),PiK=kap,Y=Y,Z0=Z0,Zfinite=Zf,Zsmooth=Zs,Zlog=Zl,
        Zleft=Zleft,Zright=Zright,Z1=Z1,Z2=Z2,rstar=rst,D2G=max(state['Nvals']),CW=CW,CF=CF,
        perturb_Y=pr*CW,perturb_Z=pr*CF,profile_slope=state['profile_slope'],
        left_stationary=state['left_stationary'],right_exponent=state['right_exponent'],
        gamma_error_omega=state['gamma_error_omega'])
    print(show(summary),flush=True)
    save(tag+'_local_bounds',summary)
    save(tag+'_local_envelopes',state)
if __name__=='__main__':
    tstart=time.perf_counter()
    times={}
    tag='matrix'
    md=json.loads(Path(tag+'.json').read_text())
    B=read_binary(json.loads(Path(tag+'_data.json').read_text())['B'])
    doc,eig,info,panels=setup()
    pr=R('1.416e-12')
    assert md['s_milli']==json.loads(Path('mesh.json').read_text())
    assemble(md['s_milli'],doc,info,panels,B,md)
