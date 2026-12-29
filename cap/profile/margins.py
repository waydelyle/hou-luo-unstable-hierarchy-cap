"""Arb checks shared by B2 through B8."""
from constants import *
d=json.loads(Path('center.json').read_text())
c=R(d['c'])
a=R('1e-7')
r=R('1e-6')
ell=lh
lam=c-2
w=R(d['Wnorm'])
Z=cd*(w+r)
lo,hi=R('.09'),R('.29')
vl=R('.044')
assert w<20 and R(d['Vmin'])-r*ah>0
assert lo<lam-ell*r and lam+ell*r<hi and 1/(c+ell*r)>be
assert Z<16 and (lam-ell*r)/2-Z*a>vl
qq=2*Z/vl
qerr=qq*(2+qq*a)*(qq*a).exp()+qq
assert qerr<2300 and 2+2300*a<R('2.002')
g0=4/(c-ell*r)
assert g0<2
gerr=(2300+g0*Z)/(1+vl)
assert gerr<2300
gserr=(2300+2300+g0*Z)/vl
assert gserr<110000
merr=(ell*Z+hi*cd)/vl**2
assert merr<26000 and Z/vl**2<9000 and hi*cd/vl**2<130
forcing=R('2.002')*(26000+merr*vl/lo)+110000*ell/2+(g0+110000*a)*cd+4*ell*Z/(c-ell*r)**2
assert forcing<300000
assert abs((1+lam)*4/c-4)<4
de=2300/lo+2300+((1+hi)*2300+2*2300)/(2*vl)+4*Z/(2*vl**2)+4*Z/(c-ell*r)**2
dz=((1+hi)*(g0+2300*a)+2*R('2.002'))*cd/vl
assert de<150000 and dz<200 and 3*merr<80000
dhat=3*(4*ell/(c-ell*r)**2+300000*a+(g0+2300*a)*26000*a)
assert dhat<1000 and one.exp()<3
aa=ell/2+cd*a
assert 2*aa*merr/vl<2000000
cc=26000*a+ell*(1/lo+1/vl)+2*cd*a/vl
Qo=(2+2300*a)*a/omega(a)
assert Qo<3 and (3*aa/vl+Qo*cc)<500
Nleft=2*500*aa/vl+6*aa**2/vl**2+Qo*(cc**2+ell**2/lo**2+2*aa**2/vl**2+2000000*a)
assert Nleft<100000
assert 2*R(-32).exp()/(1-R(-32).exp())<R('4e-14')
assert k*R(-60).exp()/(2*(1-R(-60).exp()))<R('1e-24')
s=json.loads(Path('mesh.json').read_text())
assert all(type(e)==int for e in s)
assert R(-64)<-40<-30<R(s[0])/1000 and (R(s[0])/1000).exp()<a
assert R(75)<R(s[-1])/1000<R(d['U'])-one/d['rate']
assert all(1<=b-u<=1000 for u,b in zip(s,s[1:]))
vr=R('2.08')
vh=R('2.30')
xmin=(R(s[-1])/1000).exp()
right_lo=c-r*ell-kbeta*(20+r)*R(2)**(-1-be)*xmin**(-be)
right_hi=c+r*ah
dec=R('.55')
assert right_lo>vr and right_hi<vh
assert 1/vh-be>R('.18') and hi/vr-1+be < -dec
assert 1/(dec*one.exp())<1 and (2/(dec*one.exp()))**2<2
assert ell/vr+hi*ah/vr**2<2 and 4*ah/vr<6
assert ell/lo+2*ah/vr<36 and ell**2/lo**2+2*ah**2/vr**2<1100
save('margins',dict(Z_over_X=Z,q_error=qerr,g_error=gerr,gs_error=gserr,m_error=merr,f_forcing=forcing,
         delta_ell_error=de,delta_z=dz,Nleft=Nleft,dhat=dhat,right_lo=right_lo,right_hi=right_hi,
         right_decay=1/vh-be,Q_exponent=hi/vr-1+be,bb=ell/vr+hi*ah/vr**2,
         m2prime=4*ah/vr,cc_offset=ell/lo+2*ah/vr))
