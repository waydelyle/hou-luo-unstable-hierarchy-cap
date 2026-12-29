"""A step function multiplying the original B3 norm weight only."""
from constants import *
from functools import lru_cache
layers=[(-1400,3000,8),(-1080,-200,12),(-930,-320,23),(-845,-430,42)] if branch=='b3' else []
floor_percent=15 if layers else 100
floor=R(floor_percent)/100
assert floor > 0 and all(l < r and v > 0 for l,r,v in layers)
# Use rational arithmetic here since equality at 1 cannot be proven by Arb intervals.
def check_weight():
    from flint import fmpq as R
    floor=R(floor_percent,100)
    assert floor + sum(R(v)/100 for _,_,v in layers) <= 1
check_weight()

ellunit=lh*floor+sum(2*k*supom*R(b-a)/1000*R(v)/100 for a,b,v in layers)
def alpha(a,b):
    return floor+sum(R(v)/100 for l,r,v in layers if a>=l and b<=r)
@lru_cache(None)
def dvalue(t):
    x=(-R(t)/1000).exp()
    return (k*(x.atanh()/x-1)).upper()
def zlocal(b,z):
    if not layers:return z
    out=floor*z
    for l,r,v in layers:
        extra=z if b>=l else min(z,(supom*R(r-l)/1000*dvalue(l-b)).upper())
        out+=extra*R(v)/100
    return min(z,out.upper())
def osclocal(b,H,osc):
    if not layers:return osc
    out=floor*osc
    for l,r,v in layers:
        extra=osc if b>=l else min(osc,(supom*H*dvalue(l-b)).upper())
        out+=extra*R(v)/100
    return min(osc,out.upper())
