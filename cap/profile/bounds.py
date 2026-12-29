"""Rigorous interpolation, exterior, second variation and functional majorants."""
from matrix import *
from weight import *
ctx.prec=128
rst=R('1e-6')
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
    ws=max(mag(w.derivative()*arg) for w,p,v in panels)
    vss=max(mag((v.derivative()*arg).derivative()*arg) for w,p,v in panels)
    assert ws>R(doc['W0'])
    delta=R('1e-9')
    assert 0<delta<step/2 and ws>0 and vss>0
    return up(2*R(doc['V_error'])/delta+ws*MK(delta)+vss*delta)
def env(A,B,info,panels):
    # simultaneous cell enclosure with exact derivative comparison
    c,lam,ve,pe,fe,scale,vse=info
    assert A<B<=cell*(A//cell+1) and 0<=A//cell-L*rate<J-1
    w,p,v=panels[A//cell-L*rate]
    a=R(A%cell)/1000
    x=(R(A)/1000).exp()
    dt=R(B-A)/1000
    ratio=dt.exp()
    xx=x.union(x*ratio)
    t=((a.union(a+dt)).exp()-m)/h
    vt=v(t)+big(ve)
    vs=(v.derivative()*arg)(t)+big(vse)
    om=omega(xx)
    # Cancel the leading X analytically to avoid an artificial S floor.
    def divx(poly):
        a=poly(0)/m
        return (a+(poly-a*Poly([m,h]))(t)/(m+h*t))/((R(A//cell)/rate).exp())
    q=lam*scale*divx(p)*(1+big(pe.expm1()))/vt
    g=divx(w)+big(fe*ab(om/xx))
    return dt,xx,vt,vs,q,g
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
    c,lam,ve,pe,fe,scale,vse=info
    ss=[R(a)/1000 for a in ed]
    ex=[s.exp() for s in ss]
    om=[omega(x) for x in ex]
    # Begin inside the core of the validated left expansion, at -30.
    a0=R(-30).exp()
    assert a0<ex[0]<R("1e-5") and epD()>0 and lam>0
    # m=m0*ell+mz, delta=d/X=d0*ell+dz.
    M=big(9000*a0)
    D=-4/c**2+big(150000*a0)
    mz=up(130*a0)
    dz=up(200*a0)
    # Entire-ball integral and transport majorants in units of omega.
    mb=up(26000*a0)
    m2=up(2000000*a0)
    Gb,Fb,Nb=R(3),R(500),R(100000)
    Jm=[];Jd=[];El=[];Tr=[];Gnodes=[]
    Es=[];Ek=[];Nvals=[];Kn=[]
    globalS=zero
    tight=0
    for i,end in enumerate(ed):
        start=ed[i-1] if i else -30000
        # refine independently of projection
        dr=2 if -2500<=start<=500 else (5 if -5000<=start<=3000 else 25)
        cells=sorted(set([start,end]+list(range((start//dr+1)*dr,end,dr))+list(range((start//cell+1)*cell,end,cell))))
        J=zero;T=zero;E=one
        sr=zero;lr=zero;cr=zero;ns=Nb
        for A,B in zip(cells,cells[1:]):
            dt,xx,V,Vs,q,g=env(A,B,info,panels)
            assert V>0 and q>0 and dt>0 and xx>0 and omega(xx)>0
            Z=V-lam/2
            z=small(cd*xx,lh/2+epD()*supom)
            z=zlocal(B,z)
            dm=Z/V**2
            b=((1+lam)*g-2*q)/V**2
            a=(q/lam-g)/V+b/2
            rateD=1+1/V
            e=(-dt*rateD).exp()
            Mn=M+dm*dt
            Dn=advance(D,a/rateD,e)
            mzn=up(mz+lam*z*dt/V**2)
            dzn=raise_to(dz,ab(b)*z/rateD,e)
            if i:
                # S is regular part of d/ds(f_X).
                gs=(q-g)/V
                qp=q*(lam/V-2-Vs/V)
                gp=gs-g
                cm=(qp-gp-gs*Vs)/V
                cb=(2*q-g)/V**2
                cp=(2*qp-gp)/V**2-2*cb*Vs/V
                cd0=rateD/V+Vs/V**2
                cl=gs*dm+(qp-q*Vs/V)/(lam*V)-a/V-cp/2
                cz=-gs*lam/V**2-b/V-cp
                ma=M.union(Mn)
                da=D.union(Dn)
                S=ellunit*ab(cm*ma+cd0*da+cl)+ab(cm)*mzn+ab(cd0)*max(dz,dzn)+ab(cz)*z
                sr=max(sr,up(S));lr=max(lr,ab(cb));cr=max(cr,ab(cp))
            J=up(J+dt*lam/V**2)
            T=raise_to(T,ab(b)/rateD,e)
            E=E*e
            M,D,mz,dz=Mn,Dn,mzn,dzn
            # Z2: solve three triangular transport inequalities, on the whole rstar ball.
            Vb=V+big(rst*ah)
            lab=lam+big(rst*lh)
            zb=Z+big(rst*cd*ab(xx))
            aa=small(ah,lh/2+cd*xx)
            bb=small((lh*ab(zb)+lab*cd*xx)/Vb**2,lh/Vb+lab*aa/Vb**2)
            mb=up(mb+dt*bb)
            m2=up(m2+dt*2*aa*bb/Vb)
            cc=mb+small(lh*ab(1/lab-1/Vb)+2*cd*xx/Vb,lh/lab+2*aa/Vb)
            Q=up(q*xx/omega(xx)*(lab/lam)*(V/Vb)*(rst*mb).exp())
            slope=1-(1+be)*4*xx**2/(1+4*xx**2)
            decay=1/Vb+slope
            # omega slope lies in [-beta,1]; tighten dependency for thin cells.
            decay=decay.intersection(1/Vb+(-be).union(one))
            assert decay>0 and Vb>0
            ef=(-dt*decay).exp()
            assert 0<ef<1 and 0<e<1 and lab>0 and bb>0 and aa>0 and cc>0 and Q>0
            Gn=raise_to(Gb,Q/Vb/decay,ef)
            gg=max(Gn,Gb)
            Fn=raise_to(Fb,(gg*aa/Vb**2+Q/Vb*cc)/decay,ef)
            ff=max(Fn,Fb)
            nsrc=(2*ff*aa/Vb**2+gg*2*aa**2/Vb**3+Q/Vb*(cc**2+lh**2/lab**2+2*aa**2/Vb**2+m2))
            Nn=raise_to(Nb,nsrc/decay,ef)
            ns=max(ns,Nn)
            Gb,Fb,Nb=Gn,Fn,Nn
        if i:
            width=(ex[i]-ex[i-1])/(4*minimum(om[i-1],om[i]))
            H=R(end-start)/1000
            mean,mavg,m1=panel_moduli(end-start)
            Es.append(up(width*mean*sr))
            old=small(supom*mavg,2*cd*ex[i])
            osc=small(old,ex[i]*m1)
            tight+=int(osc<old)
            osc=osclocal(end,H,osc)
            Ek.append(up(width*(lr+H*cr)*osc))
            globalS=max(globalS,sr)
        # evaluate g precisely at the actual node, with neighboring cell enclosure safe
        Gn=g*ex[i]/om[i]
        ratio=ex[i]/om[i]
        El.append(Gn*M+D*ratio)
        Kn.append(up(lh*ab(El[-1])+ab(Gn)*mz+ratio*dz))
        Gnodes.append(Gn);Jm.append(J);Jd.append(T);Tr.append(E)
        Nvals.append(ns)
    # For s>=L_N: whole ball V>=2.08 via kbeta, Q/omega decays at least .55.
    xb=ex[-1]
    assert lam-rst*lh>R(".09") and ex[-1]>1
    assert c-rst*lh-kbeta*(20+rst)*R(2)**(-1-be)*xb**(-be)>R('2.08')
    assert c+rst*ah<R('2.30') and lam+rst*lh<R('.29')
    # On right ray, decay>=.18, bb<=2, m2'<=6, cc<=mb+36+2t.
    assert lh/R('2.08')+R('.29')*ah/R('2.08')**2<2
    assert 4*ah/R('2.08')<6
    # t*exp(-.55t)<=1, t^2*exp(-.55t)<=2.
    D0=R('.18'); vl=R('2.08')
    Q=up(Q*R("2.30")/vl)  # cover V(node)/V(ray) in Q=lambda P/V
    gt=maximum(Gb,Q/vl/D0)
    ft=maximum(Fb,(gt*ah/vl**2+Q/vl*(mb+38))/D0)
    nt=maximum(Nb,(2*ft*ah/vl**2+gt*2*ah**2/vl**3+Q/vl*((mb+36)**2+4*(mb+36)+8+1100+m2+6))/D0)
    # start right f using sharper center Kn and Ghat derived from W at last node
    gt0=maximum(ab(Gnodes[-1]),Q/vl/D0)
    rt=maximum(Kn[-1],(gt0*ah/vl**2+Q/vl*(mb+38))/D0)
    # Left estimate from analytic origin expansion.
    left=up(2*ex[0]*(ex[0]/om[0])*R(300000))
    # transport from ends of earlier projection intervals
    C=Mat([[Gnodes[i] if j<=i else zero for j in range(len(ed))] for i in range(len(ed))])
    Trows=[]
    for i in range(len(ed)):
        row=[zero]*len(ed)
        e=ex[i]/om[i]
        for j in reversed(range(i+1)):
            row[j]=e
            e=e*Tr[j]
        Trows.append(row)
    assert tight>0 and len(Es)==len(Ek)==len(ed)-1
    return dict(weighted_improvements=tight,S=globalS,Es=Es,Ek=Ek,left=left,right=rt,Nvals=Nvals+[nt],Kn=Kn,
        tail_state=[gt,ft,nt,mb,m2,Q],El=El,Jm=Jm,Jd=Jd),C,Mat(Trows)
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
    # Only the final open ray contains the ramp. The two residual levels
    # are independently proved, with no assumption of localization there.
    assert ed[-1]<U*1000-50 and R(doc["interior"]).mid()<=R(doc["F"]).mid()
    residual=[R(doc["interior"]).upper()]*N+[R(doc["F"]).upper()]
    inputs=[[one]*(N+1),Es,Ek,left,right,state['Nvals'],residual]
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
    E=absmat(B*Mat([state['El']]).transpose())
    CM=absmat(B*C)
    TD=absmat(B*T)
    zm=Mat([[a*z for a,z in zip(state['Jm'],row)] for row in zval]).transpose()
    zd=Mat([[a*z for a,z in zip(state['Jd'],row)] for row in zval]).transpose()
    out=E*Mat([ells])+CM*zm+TD*zd
    # m,d initial data at -30 omitted from propagated sums. Include all.
    # m_z<=130*X0*max(u); delta_z<=200*X0*max(u)
    x0=R(-30).exp()
    for i in range(N):
        for j,u in enumerate(inputs):
            out[i,j]+=x0*max(u)*(130*CM[i,0]+200*TD[i,0])
    result=[up(emb(row)+max(u)) for row,u in zip(out.transpose().tolist(),inputs)]
    A,Zs,Zl,Zleft,Zright,Z2,Ylocal=result
    from averaging import improve
    def normlift(v,u):
        # Inverse coordinate change followed by physical affine lifting.
        return max([up(ab(v[0])/floor)]+[up((u[i+1]+max(ab(v[i]*om[i]),ab(v[i+1]*om[i+1]))/minimum(om[i],om[i+1]))/alpha(ed[i],ed[i+1])) for i in range(N-1)])
    zs,zl=improve(ed,om,oo,[Es,Ek],B,md,CM,TD,E,state,emb,normlift)
    Zs=small(Zs/floor,zs)
    Zl=small(Zl/floor,zl)
    kap=emb(state['Kn'])
    Z0=R(md['R_embedded'])*kap
    Zf=R(md['BdM_embedded'])*kap
    Y=small(A*R(doc['F']),Ylocal)
    if layers:
        # Replace B by the true finite inverse, estimated via the left residual.
        defect=R(md['R_embedded'])+R(md['BdM_embedded'])
        assert defect<1
        print('uncorrected',Zs,Zl,Zleft,Zright,Y,Z2,defect)
        Zleft=up(Zleft/floor)
        Zright=up(Zright/floor)
        Z0=zero
        Zf=up(defect/(1-defect)/floor*(Zs+Zl+Zleft+Zright+max(Es)+max(Ek)+max(left)+max(right)))
        # Each previous bound includes the identity, so it also pays
        # for the uncorrected finite B response alone.
        Y=up(Y/floor/(1-defect))
        Z2=up(Z2/floor/(1-defect))
        A=up(A/floor/(1-defect))
    Z1=Zs+Zl+Zleft+Zright+Zf
    tick('composition')
    summary=dict(weighted_improvements=state["weighted_improvements"],N=N,A=A,Ylocal=Ylocal,Yglobal=A*R(doc["F"]),Knode=max(state['Kn']),PiK=kap,Y=Y,Z0=Z0,Zfinite=Zf,Zsmooth=Zs,Zlog=Zl,
        Zleft=Zleft,Zright=Zright,Z1=Z1,Z2=Z2,rstar=rst,D2G=max(state['Nvals']),epsleft=state['left'],
        epsright=state['right'],epssmooth=max(Es),epslog=max(Ek),Vs_error=info[-1],
        smooth_at=ed[Es.index(max(Es))]/1000,log_at=ed[Ek.index(max(Ek))]/1000)
    print(show(summary),flush=True)
    save(tag+'_bounds',summary)
    save(tag+'_envelopes',state)
if __name__=='__main__':
    tstart=time.perf_counter()
    times={}
    tag='matrix'
    md=json.loads(Path(tag+'.json').read_text())
    B=read_binary(json.loads(Path(tag+'_data.json').read_text())['B'])
    doc,panels=load_data()
    c=R(doc['c'])
    info=c,c-2,*[R(doc[key]) for key in ['V_error','p_error','interior','Pscale']],secant(doc,panels)
    assert md["s_milli"]==json.loads(Path("mesh.json").read_text())
    assert R(doc["Wnorm"])<20 and R(doc["Vmin"])-rst*ah>0
    assemble(md['s_milli'],doc,info,panels,B,md)
