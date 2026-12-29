"""Certified nodal derivative, inverse and finite defects in weighted coordinates."""
from center import *
from flint import arb_series as Series

ctx.prec=136
def load_data():
    doc=json.loads(Path('center.json').read_text())
    assert (doc['L'],doc['U'],doc['rate'],doc['degree'])==(L,U,rate,d)
    data=[[Poly([R(x) for x in p]) for p in row] for row in json.loads(Path('panels.json').read_text())]
    assert len(data)==J and all(len(row)==3 for row in data)
    return doc,data
def normrow(vec):return sum(t.abs_upper() for t in vec).upper()
def absmat(T):return Mat(T.nrows(),T.ncols(),[x.abs_upper() for x in T])
def nodal(T):return max(normrow(row) for row in T.tolist())
def embed(T,om):
    norms=[normrow(r) for r in T.tolist()]
    return max([norms[0]]+[(max((om[i]*norms[i]).upper(),(om[i+1]*norms[i+1]).upper())/
        min(om[i].lower(),om[i+1].lower())).upper() for i in range(len(om)-1)])
def trunc(p,D):
    return p.truncate(D+1)+R(0,mag(p.right_shift(D+1)))
def invert(p,D):
    v=p(unit)
    assert v>0
    a=Poly(Series(p.coeffs(),prec=D+1).inv().coeffs())
    return a+R(0,mag(1-p*a)/v.lower())
def base_poly(A,B,info,panels):
    assert A<B<=25*(A//25+1) and rate==40
    j=A//25-L*rate
    assert 0<=j<J-1
    r=((R(A%25)/1000).exp())
    l=((R(B-A)/1000).exp()-1)/2
    x=Poly([1+l,l])
    sub=(x*r-m)*(1/h)
    w,p,v,f,zh,u=[t(sub) for t in panels[j]]
    c,a,ve,pe,fe,scale,mu,ze,ge,shift=info
    om=omega((R(A)/1000).exp())*((R(B-A)/1000).exp())
    T=(1-mu/a)*(w+big(fe*om))
    G=f+big(ge*om)
    Z=zh+shift+big(ze)
    v=v+big(ve)
    D=13
    vin=invert(v,D)
    t=trunc(vin*invert(x,D),D)
    pv=trunc(scale*p*vin,D)+big(scale*mag(p)*mag(vin)*pe.expm1())
    def prop(r):
        prim=t.integral()*l*r
        H=Poly(Series((prim-prim(1)).coeffs(),prec=D+1).exp().coeffs())
        assert l>0 and x(unit)>0 and v(unit)>0
        H+=big(mag(H.derivative()-H*t*l*r)*2+abs(H(1)-1))
        assert H(-1)>0
        return H
    Y=prop(mu)
    H=prop(1+mu)
    W1=trunc(-a*Y*t*t,D)
    W2=trunc(H*(a*T+w-2*a*pv)*t*t,D)
    B1=trunc(-Y*Z*t,D)
    B2=trunc(H*((T-pv)*Z-G)*t,D)
    return x,l,(Y(-1),H(-1)),W1,W2,B1,B2,T(1)
def midpoint(p):return Poly([x.mid() for x in p.coeffs()])
def integ(p):
    a=p.integral()
    return a(1)-a(-1)
def log_moments(a,l,D,endpoint=0):
    # log|1+l+l*z-a| = log(l) + log|z-t|
    t=(a-1-l)/l
    if endpoint:t=R(endpoint)
    lo=zero if endpoint==-1 else abs(1-a).log()
    hi=zero if endpoint==1 else abs(1+2*l-a).log()
    f=hi-lo
    vals=[]
    for i in range(D+1):
        f=t*f+(R(2)/(i+1) if i%2==0 else 0)
        vals.append(((hi+(-1)**i*lo)-f)/(i+1))
    return vals
def dot(a,b):return sum(x*y for x,y in zip(a,b))
@lru_cache(24000)
def log_pair(gap,width,D):
    # Translation invariant source primitives. No profile data in this cache.
    assert ctx.prec==712 and 0<width<=25
    l=((R(width)/1000).exp()-1)/2
    y=(R(gap)/1000).exp()
    pos=log_moments(-y,l,D)
    neg=log_moments(y,l,D,-1 if gap==0 else (1 if gap==width else 0))
    return y,[a+b for a,b in zip(pos,neg)],[a-b for a,b in zip(pos,neg)]
def log_integrals(A,B,ed,polys):
    # Return integrals of C0 and C1/y against each midpoint polynomial.
    with ctx.workprec(712):
        l=((R(B-A)/1000).exp()-1)/2
        x=Poly([1+l,l])
        D=max(p.degree() for p in polys)+2
        logx=log_moments(zero,l,D)
        weights=[(p.coeffs(),(p*x).coeffs(),(p*x*x).coeffs(),integ(p*x),dot((p*x).coeffs(),logx)) for p in polys]
        errors=[R(0,R('4e-14')*mag(Poly(r))) for p,r,t,I,J in weights]
        vals=[[] for p in polys]
        for e in ed:
            delta=R(e-A)/1000
            if e<A-16000 or e>B+16000:
                for v,(p,r,t,I,J),err in zip(vals,weights,errors):
                    if e<A:v.append((err,err))
                    else:v.append((2*((delta+1)*I-J)+err,2*I+err))
                continue
            y,s,diff=log_pair(e-A,B-A,D)
            for v,(p,r,t,I,J) in zip(vals,weights):
                a=y*dot(p,diff)
                v.append((dot(r,s)+a-2*J,(a-dot(t,diff)/y)/2+I))
        return vals
def combine(v,rats):
    # At y_j, jump of slopes times y_j. First segment starts at origin.
    a,b=v[0]
    out=[b]
    for (prev,r),(curr,s),(u,t) in zip(v,v[1:],rats):
        # interval [y_i,y_{i+1}], u=y_i/width, t=y_{i+1}/width
        d=curr-prev
        e=t*s-u*r
        out[-1]+=t*d-e
        out.append(e-u*d)
    return out
def coeffs(ed):
    xs=[(R(e)/1000).exp() for e in ed]
    om=[omega(x) for x in xs]
    rats=[(x/(y-x),y/(y-x)) for x,y in zip(xs,xs[1:])]
    ell=[one]
    for (u,t),e,f in zip(rats,ed,ed[1:]):
        s=R(f-e)/1000
        ell[-1]+=t*s-1
        ell.append(1-u*s)
    ell=[2*k*a for a in ell]
    return xs,om,rats,ell
def step_forcing(A,B,ed,info,panels,rats,ell):
    x,l,H,w1,w2,b1,b2,g=base_poly(A,B,info,panels)
    polys=[midpoint(w1),midpoint(w2)]
    vals=log_integrals(A,B,ed,polys)
    rows=[]
    for v,p,w,b in zip(vals,polys,[w1,w2],[b1,b2]):
        # Time-varying coefficient uncertainty stays outside signed integrals.
        eps=2*l*mag((w-p)*x)
        sc=l/pi
        a=l*integ(midpoint(b))
        aerr=2*l*mag(b-midpoint(b))
        row=[a*e-sc*val+R(0,eps*(e+2*epsE)+aerr*e) for val,e in zip(combine(v,rats),ell)]
        rows.append(row)
    return H,g,rows
def run(ed,info,panels):
    xs,om,rats,ell=coeffs(ed)
    n=len(ed)
    c,lam,*_=info
    start=-32000
    aa=sorted(set(range(start,ed[-1],25))|set(ed))
    # At start, ||phi_j*omega_j||<=3, crude left input estimates.
    assert all(1<=t-s<=1000 for s,t in zip(ed,ed[1:]))
    # Explicit upper bound on lifting for each cell, including single hats.
    assert all(max(x.upper(),y.upper())/min(x.lower(),y.lower())<3 for x,y in zip(om,om[1:]))
    s0=(R(start)/1000).exp()
    assert R("2.20")<c<R("2.45") and xs[0]<R("1e-5")
    assert -64000<start<ed[0] and ed[-1]<(U*1000-25)
    assert s0<R("1e-5") and one.exp()<3
    assert all(e>0 for e in ell) and all(x>0 for x in om)
    assert 2*R(-32).exp()/(1-R(-32).exp())<R("4e-14")
    mm=[R(0,100000*s0)/u for u in om]
    dd=[R(0,100000*s0)/u for u in om]
    rows=[]
    for idx,(A,B) in enumerate(zip(aa,aa[1:])):
        (Y,H),g,(d1,d2)=step_forcing(A,B,ed,info,panels,rats,ell)
        mm=[Y*v+t for v,t in zip(mm,d1)]
        dd=[H*v+t for v,t in zip(dd,d2)]
        if B in ed:
            rows.append([(d+g*m)*u/om[len(rows)] for m,d,u in zip(mm,dd,om)])
        if idx%400==0 or idx==len(aa)-2:
            print('cells',idx,'s',B/1000,'time',time.perf_counter()-t0,'last norm,rad',
                [float(normrow(rows[-1])),float(sum(t.rad() for t in rows[-1]))] if rows else None,flush=True)
    assert len(rows)==n and all(t.is_finite() for row in rows for t in row)
    return Mat(rows),om
def finish(M,om,ed,ts,tag):
    N=len(ed)
    I=Mat([[int(i==j) for j in range(N)] for i in range(N)])
    Mt=M.mid()
    dM=Mat(N,N,[t.rad() for t in M])
    B=(I-Mt).inv().mid()
    err=I-B*(I-Mt)
    prod=absmat(B)*dM
    times=dict(assembly=ts,inversion_and_product=time.perf_counter()-t0-ts)
    doc=dict(N=N,s_milli=ed,Mt_embedded=embed(Mt,om),dM_embedded=embed(dM,om),B_embedded=embed(B,om),
        B_nodal=nodal(B),R_embedded=embed(err,om),BdM_embedded=embed(prod,om),timings=times)
    assert all(x.is_finite() for x in B)
    print(show({key:v for key,v in doc.items() if key!='s_milli'}),flush=True)
    save(tag,doc)
    # Transfer B exactly to composition by its binary mantissa and exponent.
    def exact(m):return [[list(map(int,t.man_exp())) for t in row] for row in m.tolist()]
    save(tag+'_data',dict(B=exact(B)))
def setup():
    eig,ep=load_data()
    doc,pp=profile()
    c=R(doc['c'])
    info=c,c-2,*[R(doc[key]) for key in ['V_error','p_error','interior','Pscale']],*[R(eig[key]) for key in ['mu','zerr','ferr','zshift']]
    return doc,eig,info,[p+e for p,e in zip(pp,ep)]
if __name__=='__main__':
    t0=time.perf_counter()
    doc,eig,info,panels=setup()
    ed=json.loads(Path("mesh.json").read_text())
    M,om=run(ed,info,panels)
    finish(M,om,ed,time.perf_counter()-t0,'matrix')
