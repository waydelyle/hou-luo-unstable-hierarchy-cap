"""W, Phat, Vhat and a continuous-line enclosure by scaled-panel interpolation."""
from constants import *
from functools import lru_cache
L=-64
U=180
rate=20
d=46
n=d+1
J=(U-L)*rate
step=one/rate
q=step.exp()
h=(q-1)/2
m=1+h
z=[-(R(i)/d).cos_pi() for i in range(n)]
y=[m+h*t for t in z]
arg=Poly([m/h,1])
pm=Poly([-m/h,1/h])
unit=R(0,1)
def mag(p):return p(unit).abs_upper()
def tick(label):
    now=time.perf_counter()-start
    timings[label]=now
    print(label,round(now,4),flush=True)
def build():
    doc=json.loads(Path('proposal.json').read_text())
    e=[R(str(x)) for x in doc['edges']]
    N=doc['n']
    # These are only proposals. Round each ordinate to a shared dyadic.
    with ctx.workprec(576):
        fits=[]
        for i,(a,b) in enumerate(zip(e,e[1:])):
            if a<L or a>=U:continue
            assert a>=-64 and b<=U+20
            def values(name):return [R(u) for u in doc[name][N*i:N*(i+1)]]
            t=[(2*x-(b+a))/(b-a) for x in values('s')]
            fits.append((a,b,[Poly.interpolate(t,values(key),'barycentric') for key in ('f','z','u')]))
    with ctx.workprec(300):
        assert fits[0][0]==L and fits[-1][1]>=U
        offsets=[r.log() for r in y]
        panels=[]
        i=0
        for j in range(J):
            a0=L+R(j)/rate
            vals=[]
            for l,r in enumerate(offsets):
                if l==0 and j:vals.append(prev);continue
                t=a0+r
                while t>fits[i][1] and i+1<len(fits):i+=1
                a,b,polys=fits[i]
                v=(2*t-(a+b))/(b-a)
                vals.append([p(v).mid() for p in polys])
            prev=vals[-1]
            w,p,v=[Poly.interpolate(z,list(t),'barycentric') for t in zip(*vals)]
            if j==J-1:
                assert vals[0][0].is_finite()
                w=Poly([vals[0][0]/2,-vals[0][0]/2])
                assert w(1).is_zero() 
            panels.append((w,p,v))
    assert len(panels)==J and rate==20 and L<0<U
    assert all(poly.degree()<=d for row in panels for poly in row)
    assert all(x.overlaps(y) for i in range(1,J)
               for x,y in zip((p(1) for p in panels[i-1]),(p(-1) for p in panels[i])))
    return panels
def primitive_moments(u):
    # integral z^i log|z-u| dz, -1 to 1. Removable endpoint cases handled exactly.
    lp=zero if u==1 else abs(1-u).log()
    lm=zero if u==-1 else abs(1+u).log()
    out=[]
    f=lp-lm
    for i in range(n):
        f=u*f+(R(2)/(i+1) if i%2==0 else 0)
        out.append(((lp+(-1)**i*lm)-f)/(i+1))
    return out
def near(j):
    # source panel j relative to target. Integrate in physical Y.
    out=[]
    sc=(R(j)/rate).exp()
    for l,x in enumerate(y):
        a=x/sc
        u=(a-m)/h
        if j==0 and l in [0,d]:u=R(-1 if l==0 else 1)
        if j==1 and l==d:u=R(-1)
        if j==-1 and l==0:u=one
        r=primitive_moments((-a-m)/h)
        t=primitive_moments(u)
        out.append([h/(R.pi()*a)*(b-c) for b,c in zip(t,r)])
    return out
def powmom(p):
    vals=[((step*(p+j)).expm1()/(p+j) if p+j else step) for j in range(n)]
    return [sum(v*t for v,t in zip(vals,(pm**i).coeffs())) for i in range(n)]
def convolution(panels):
    global cert,y,m,h,q,z
    # exact moments of W dlog(Y) (Y/left endpoint)^p
    cut=18
    terms=38
    with ctx.workprec(816):
        global pm
        half=((R(1)/rate).exp()-1)/2
        pm=Poly([-(1+half)/half,1/half])
        powers=[2*i for i in range(-terms,terms+1)]
        # Recreate the step at high precision to avoid cancellation.
        global step
        old=step
        step=R(1)/rate
        moments=Mat([powmom(p) for p in powers])
        step=old
    wmat=Mat([[w[i] for i in range(n)] for w,p,v in panels])
    mom=wmat*moments.transpose()
    w0=panels[0][0](-1)
    c=2*k*(w0+sum(mom[j,terms] for j in range(J)))
    cert.update(c=c,moment_radius=c.rad())
    tick('moments')
    # Exponential sums outside near stencil. Reverse accumulation for right sources.
    arows=[]
    mats=[]
    for sign in [-1,1]:
        ids=list(range(1 if sign==-1 else 0,terms+1))
        base=[(-step*2*i).exp() for i in ids]
        pows=[b**(cut+1) for b in base]
        factors=[[(-k)*x**(sign*2*i)*p/(2*i+sign) for x in y] for i,p in zip(ids,pows)]
        mats.extend(factors)
        a=[zero]*len(ids)
        rows=[None]*J
        for j in (range(J) if sign==-1 else reversed(range(J))):
            l=j+sign*(cut+1)
            if 0<=l<J:
                a=[mom[l,terms-sign*i]+b*t for i,b,t in zip(ids,base,a)]
            rows[j]=a
        arows.append(rows)
    velocity=Mat([a+b for a,b in zip(*arows)])*Mat(mats)
    ratio=(-step*2*cut).exp()
    assert 0<ratio<1 and c>0 and w0>0
    err=k*ratio**(terms+1)/(1-ratio)*fn*lh/(2*k)
    # First linear origin panel omitted from K for s>=L.
    err+=w0*2*R(2).log()/pi
    cert.update(node_analytic_error=err)
    tick('far_velocity')
    blocks=[]
    with ctx.workprec(600):
      q=(one/rate).exp(); h=(q-1)/2; m=1+h
      z=[-(R(i)/d).cos_pi() for i in range(n)]
      y=[m+h*t for t in z]
      for j in range(-cut,cut+1):
        blocks.append(Mat(near(j)).transpose())
    # Multiply stencil by packed translated source rows in small batches.
    bmat=Mat([row for b in blocks for row in b.tolist()])
    tick('near_blocks')
    out=[]
    for j0 in range(0,J,128):
        stop=min(J,j0+128)
        flat=[zero]*(n*cut)+list(wmat)+[zero]*(n*cut) if j0==0 else flat
        length=(2*cut+1)*n
        rows=Mat([flat[j*n:j*n+length] for j in range(j0,stop)])
        res=rows*bmat
        for j in range(j0,stop):
            v=panels[j][2]
            out.append(max((velocity[j,i]+res[j-j0,i]-v(z[i])).abs_upper() for i in range(n)))
    tick('all_velocity_nodes')
    return c,out,err
def jumps(panels):
    # At a knot Y, a panel [u,q*u] straddling Y extends at most (q-1)/(q+1)*Y
    # on its shorter side. Compute mismatch in units of this extension.
    left=Poly([panels[0][0](-1),panels[0][0](-1)*h/m])
    out=[]
    for w,p,v in panels:
        out.append(mag(w(Poly([-1,1/m]))-left))
        left=w(Poly([1,q/m]))
    out.append(mag(left))
    return max(out),out.index(max(out))
prof=Path(__file__).resolve().parents[1]/'b2'
def readpan(file):return [[Poly([R(x) for x in p]) for p in row] for row in json.loads(file.read_text())]
def profile():
    doc=json.loads((prof/'center.json').read_text())
    assert (doc['L'],doc['U'],doc['rate'],doc['degree'])==(L,U,rate,d)
    return doc,readpan(prof/'panels.json')
def big(v):return R(0,v)
def up(v):return v.upper()
def ab(v):return v.abs_upper()
if __name__=='__main__':
    start=time.perf_counter()
    timings={}
    cert=dict(L=L,U=U,rate=rate,degree=d,J=J)
    panels=build()
    tick('build')
    doc,profiledata=profile()
    ww=R(doc['Wnorm'])
    fn=max(up(mag(f)/min(omega(x).lower(),omega(q*x).lower())) for j,(f,_,_) in enumerate(panels) for x in [(L+R(j)/rate).exp()])
    x0=R(L).exp()
    assert fn>=ab(panels[0][0](-1)/omega(x0)) and fn<100000
    mu,errors,err=convolution(panels)
    jump,loc=jumps(panels)
    leb=R(doc['lobatto_norm'])
    ue=up(leb*(max(errors)+err)+(1+leb)*jump*R(doc['kernel_area']))
    cert.update(mu=mu,fn=fn,jump=jump,loc=loc,u_error=ue)
    print(show(cert),flush=True)
    c,ve,pe,scale=[R(doc[key]) for key in ('c','V_error','p_error','Pscale')]
    a=c-2
    f0,z0,_=[p(-1) for p in panels[0]]
    v=a/2+big(cd*ww*x0)
    u=-mu/2+big(cd*fn*x0)
    p=(big(2*cd*ww*x0/v)).exp()
    zerr=up((mu*cd*ww+a*cd*fn)*x0/v**2)
    gam=((a-mu)*p*(1+big(zerr))-(2*a*p/v-R(doc['W0'])/x0)*u)/(v*(1+mu+v))
    ferr=up(ab(gam-f0/x0)*x0/omega(x0))
    assert v>0 and mu>0 and a>0
    for j,((w,P,v),(f,Z,u)) in enumerate(zip(profiledata,panels)):
        x=(L+R(j)/rate).exp()
        om=min(omega(x).lower(),omega(q*x).lower())
        zhat=Z+(1-z0)
        vs=v+big(ve)
        ps=P*scale*(1+big(pe.expm1()))
        us=u+big(ue)
        vl=vs(unit).lower()
        vh=vs(unit).upper()
        assert vl>0 and 1+mu-be*vh>0 and om>0
        rho1=mag(vs*(vs*(arg*Z.derivative())+mu*zhat)+a*us)/vl
        zerr=max(zerr,up(rho1/mu))
        rho2=mag(vs**2*(vs*(arg*f.derivative())+(1+mu)*f)-(a-mu)*ps*vs*(zhat+big(zerr))+(2*a*ps-w*vs)*us)/vl**2
        ferr=max(ferr,up(rho2/(om*(1+mu-be*vh))))
    vr=R(doc['right_Vmin'])
    ur=kbeta*fn*R(2)**(-1-be)*(-be*U).exp()
    zr=max(ab(zhat(1))+zerr,up(a*ur/(mu*vr)))
    assert vr>a/(1-be) and c*be<1
    tail=up(mag(ps)*(ab(a-mu)*zr+2*a*ur/vr)/(vr*omega(R(U).exp())*(1+mu-be*c)))
    cert.update(zerr=zerr,ferr=max(ferr,tail),right=tail,zshift=1-z0)
    tick('residual')
    print(show(cert))
    save('center',cert)
    save('panels',[[[x.str(42) for x in p.coeffs()] for p in row] for row in panels])
