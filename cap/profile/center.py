"""W, Phat, Vhat and a continuous-line enclosure by scaled-panel interpolation."""
from constants import *
from functools import lru_cache
L=-64
U=180
rate=20 if branch=="b2" else 40
d=46 if branch in ("b2","b3") else 64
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
            def values(name):return [R(u) for u in doc[name][N*i:N*(i+1)]]
            t=[(2*x-(b+a))/(b-a) for x in values('s')]
            fits.append((a,b,[Poly.interpolate(t,values(key),'barycentric') for key in ('w','p','V')]))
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
                assert vals[0][0]>0
                w=Poly([vals[0][0]/2,-vals[0][0]/2])
                assert w(1).is_zero() and w(-1)>0
            panels.append((w,p,v))
    assert len(panels)==J and rate in (20,40) and L<0<U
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
    global cert
    global y,m,h,q,z
    # exact moments of W dlog(Y) (Y/left endpoint)^p
    cut=18*rate//20
    terms=38
    with ctx.workprec(816 if d==46 else 1088):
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
    c=-2+2*k*(w0+sum(mom[j,terms] for j in range(J)))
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
    assert 0<ratio<1 and c>2 and w0>0
    err=k*ratio**(terms+1)/(1-ratio)*(c+2)/(2*k)
    # First linear origin panel omitted from K for s>=L.
    err+=w0*2*R(2).log()/pi
    cert.update(node_analytic_error=err)
    tick('far_velocity')
    blocks=[]
    with ctx.workprec(600 if d==46 else 864):
      global y,m,h,q,z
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
            out.append(max((velocity[j,i]+c+res[j-j0,i]-v(z[i])).abs_upper() for i in range(n)))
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
def verify(panels,c,errors,err):
    lam=c-2
    w0,p0,v0=[poly(-1) for poly in panels[0]]
    x0=R(L).exp()
    assert p0>0 and w0>0 and len(errors)==J and err>0
    # Normalize Phat on first panel exactly, rescale remaining panels.
    scale=x0/p0
    jump,loc=jumps(panels)
    # K integral over ratios u where a knot may occur, u<=exp(U-L).
    # For r<0, integral |K| <= 2 log 2/pi. Positive r: |K|-k has finite area.
    area=k*(U-L+2)
    # DCT-I coefficients, with half weights at the two endpoints.
    weights=[one/2]+[one]*(d-1)+[one/2]
    assert len(weights)==n and sum(weights)==d
    rows=[(2*weights[i]/d)*sum(weights[j]*(R(i*j)/d).cos_pi().abs_upper()
                                     for j in range(n)) for i in range(n)]
    leb=sum(rows).upper()
    assert 1<leb<2*n and 2*h<q and m>1
    assert 0<h/m<1 and all(x<y for x,y in zip(z,z[1:]))
    assert (1-h/m).overlaps(2/(q+1)) and (1+h/m).overlaps(2*q/(q+1))
    # K mass to U-L is -Ak(exp(U-L)); avoid catastrophic subtraction.
    # Both half-ray excesses are bounded by k, by integration of the series.
    assert 0<R(2).log()<1 and 0<1-R(2).log()<1
    assert area>k*(U-L+1)
    cert.update(lobatto_norm=leb,kernel_area=area)
    ve=leb*(max(errors)+err)+(1+leb)*jump*area
    cert.update(jump=jump,knot=L+loc/rate,V_error=ve,node_error=max(errors))
    print('prelim',show(cert),flush=True)
    wn=zero
    lo=one
    rw=[]
    rp=[]
    for j,(w,p,v) in enumerate(panels):
        x=(L+R(j)/rate).exp()
        a=w(unit)
        b=p(unit)
        assert a.lower()>0 or j==J-1
        assert b>0
        om=min(omega(x).lower(),omega(x*q).lower())
        wn=max(wn,(a/om).abs_upper())
        vl=(v(unit)-ve).lower()
        assert vl>0 and om>0 and (v(unit)+ve)*be<1
        lo=min(lo,vl)
        ps=arg*p.derivative()
        ws=arg*w.derivative()
        rp.append(((mag((lam-v)*p-v*ps)+ve*mag(p+ps))/(vl*b.lower())).upper())
        rw.append(((mag(v*(w+v*ws)-p*(lam*scale))+ve*(mag(w)+mag(ws)*(2*mag(v)+ve)))/(om*vl)).upper())
    print("worst",rp.index(max(rp)),rw.index(max(rw[:-1])),max(errors),errors.index(max(errors)),flush=True)
    wn=max(wn,(w0/omega(x0)).upper())
    assert 0<wn<20 and 0<ve<R("1e-7")
    dl=cd*wn*x0
    vl=(lam/2-dl).lower()
    assert vl>0 and lam>0 and c*be<1 and x0<1
    lo=min(lo,vl)
    pe=2*dl/vl
    le=(abs((1+lam/2)*w0/x0-2)+w0/x0*dl+2*dl/vl+(2+2*dl/vl)*pe.expm1())*x0/omega(x0)
    # weighted residual envelope for F via V F_s + F = R.
    f=le.upper()
    peak=f
    ypeak=f
    for j,(w,p,v) in enumerate(panels):
        pe=(pe+step*rp[j]).upper()
        x=(L+R(j)/rate).exp()
        om=min(omega(x).lower(),omega(x*q).lower())
        vl=(v(unit)-ve).lower()
        vh=(v(unit)+ve).upper()
        r=(rw[j]+lam*scale*mag(p)*pe.expm1()/(vl*om)).upper()
        # Integrate weighted comparison with positive decay, sharpen on ramp.
        stationary=(r/(1-be*vh)).upper()
        assert 1/vl>be and vh*be<1
        end=(stationary+(f-stationary)*((be-1/vl)*step).exp()).upper() if stationary.upper()>f else f
        f=end
        if j<J-1:peak=max(peak,f)
        ypeak=max(ypeak,f)
    # At and after cutoff: V<=c, V>=c-C X^-beta, Q/omega decreasing in upper envelope.
    vr=c-kbeta*wn*R(2)**(-1-be)*(-be*U).exp()
    qr=lam*scale*panels[-1][1](1)*pe.exp()/(vr*omega(R(U).exp()))
    assert vr>lam/(1-be) and lo>0 and c*be<1 and vl>0
    lo=min(lo,vr.lower())
    tail=max(f,(qr/(1-be*c)).upper())
    assert 0<peak<=ypeak and tail>=ypeak and lo>R(".01")
    cert.update(Vmin=lo,Wnorm=wn,left_error=le,p_error=pe,interior=peak,ramp=ypeak,
        right=tail,F=max(ypeak,tail),max_rw=max(rw[:-1]),max_rp=max(rp),right_Vmin=vr,
        W0=w0,Pscale=scale)
    tick('verified')
    cert['timings']=timings
    save('center',cert)
    print(show(cert))
if __name__=='__main__':
    start=time.perf_counter()
    timings={}
    cert=dict(L=L,U=U,rate=rate,degree=d,J=J)
    panels=build()
    tick('build')
    c,errors,err=convolution(panels)
    verify(panels,c,errors,err)
    # Reusable outward enclosures of the center coefficients.
    save('panels',[[[x.str(42) for x in p.coeffs()] for p in row] for row in panels])
