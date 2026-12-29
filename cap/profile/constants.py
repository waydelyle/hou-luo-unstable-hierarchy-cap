"""Elementary certified constants for the whole-line kernel."""
if not __debug__: raise RuntimeError("Enable Python assertions")
from flint import arb as R, arb_poly as Poly, arb_mat as Mat, ctx
import json, time
from pathlib import Path
ctx.prec=192
ctx.threads=1
branch=Path.cwd().name
assert branch in ['b'+str(i) for i in range(2,9)]
pi=R.pi()
zero=R(0)
one=R(1)
be=one/4
k=2/pi
supom=5**(-R(5)/8)
lh=(be/2).gamma()/pi.sqrt()/((1+be)/2).gamma()
kbeta=(pi*be/2).cot()/(1-be)
def omega(x):
    return x/(1+4*x*x)**(R(5)/8)
def root(f,l,h,steps=134):
    l,h=R(l),R(h)
    inc=1 if f(l)<0 else -1
    assert inc*f(l)<0 and inc*f(h)>0
    for i in range(steps):
        m=(l+h).mid()/2
        v=inc*f(m)
        if v>0:h=m
        elif v<0:l=m
        else:break
    return l.union(h)
xs=root(lambda x:x*x.atanh()-1,'.75','.9')
cd=k/xs
def K(x):
    return -x*((1+x)/abs(1-x)).log()/pi
def Ak(x):
    return -((1+x)*(1+x).log()+(1-x)*abs(1-x).log())/pi
x1=root(lambda x:K(x)+2*k,'.9','.99')
x2=root(lambda x:K(x)+2*k,'1.01','1.1')
epsE=Ak(x1)-Ak(x2)+2*k*(x1/x2).log()
ah=lh+2*epsE*supom
def moduli(eta,steps=100):
    eta=R(eta)
    if eta.is_zero():return zero,zero
    assert eta>0
    p=(-eta).exp()
    # Crossing of K(x exp(-eta)) and K(x), x in (1,exp(eta)).
    def f(t):
        x=(t*eta).exp()
        return K(x*p)-K(x)
    a=one/4
    while True:
        if f(a)>0 and f(1-a)<0:break
        a=a/2
        if a<R("1e-30"):raise ValueError('crossing needs more precision')
    x=(root(f,a,1-a,steps)*eta).exp()
    assert x>1 and 0<x*p<1 and K(x)<-k
    def GD(y):
        return y-(y*y-1)*((1+y)/abs(1-y)).log()/2
    m0=2*(Ak(x*p)-Ak(x))-k*eta
    m1=k*(eta.exp()*GD(x*p)-GD(x))
    assert m0>0 and m1>0 and GD(x*p)>0
    return m0,m1
def MK(eta):return moduli(eta)[0]
assert 0<be<1 and kbeta>0 and cd>0 and lh>0 and epsE>0
assert 0<xs<1 and 0<x1<1<x2 and supom.overlaps(omega(one))
def show(x):
    if isinstance(x,dict):return {key:show(y) for key,y in x.items()}
    if isinstance(x,(list,tuple)):return list(map(show,x))
    if isinstance(x,R):return x.str(34)
    return x
def save(name,d):
    Path(name+'.json').write_text(json.dumps(show(d),indent=1)+'\n')
if __name__=='__main__':
    start=time.perf_counter()
    d=dict(kbeta=kbeta,xstar=xs,CD=cd,ellhat=lh,supomega=supom,x1=x1,x2=x2,epsE=epsE,ahat=ah,
        moduli={s:moduli(s) for s in ['1','0.5','.1','.02','.01','.001','.000001']})
    d['sample_seconds']=time.perf_counter()-start
    save('constants',d)
    print(Path('constants.json').read_text())
