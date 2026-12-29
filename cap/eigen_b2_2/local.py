from transport_moment import *
layers=[(-2354, 1650, 2), (-1983, 728, 2), (-1774, 387, 2), (-1630, 195, 2), (-1526, 72, 2), (-1448, -23, 2), (-1381, -87, 2), (-1325, -140, 2), (-1284, -189, 2), (-1242, -224, 2), (-1212, -257, 2), (-1182, -287, 2), (-1159, -311, 2), (-1134, -335, 2), (-1114, -353, 2), (-1094, -376, 2), (-1079, -391, 2), (-1064, -406, 2), (-1049, -421, 2), (-1035, -436, 2), (-1023, -451, 2), (-1011, -466, 2), (-1003, -476, 2), (-991, -491, 2), (-983, -504, 2), (-971, -520, 2), (-963, -536, 2), (-955, -564, 2), (-947, -719, 2), (-939, -722, 2), (-931, -722, 2), (-927, -725, 2), (-919, -728, 2), (-912, -728, 2), (-906, -731, 2), (-900, -731, 2), (-894, -734, 2), (-888, -737, 2), (-882, -740, 2), (-876, -740, 2), (-870, -743, 2), (-864, -746, 2), (-858, -750, 2), (-852, -752, 2), (-846, -756, 2), (-840, -760, 2), (-831, -764, 2), (-825, -768, 2), (-816, -776, 2)]
floor_percent=2 if layers else 100
floor=R(floor_percent)/100
assert floor > 0 and all(l < r and v > 0 for l,r,v in layers)
# Use rational arithmetic here since equality at 1 cannot be proven by Arb intervals.
def check_weight():
    from flint import fmpq as R
    floor=R(floor_percent,100)
    assert floor + sum(R(v)/100 for _,_,v in layers) <= 1
check_weight()

assert 2+sum(v for l,r,v in layers)==100
def alpha(a,b):
    return (floor+sum(R(v)/100 for l,r,v in layers if a>=l and b<=r)).lower()
@lru_cache(None)
def dvalue(t):
    x=(-R(t)/1000).exp()
    return (k*(x.atanh()/x-1)).upper()
def zlocal(b,z):
    out=floor*z
    for l,r,v in layers:
        length=R(r-l)/1000
        extra=min(z,(supom*(k*length+epsD)).upper())
        if b<l:extra=min(extra,(supom*length*dvalue(l-b)).upper())
        out+=extra*R(v)/100
    return min(z,out.upper())
def osclocal(b,H,osc):
    out=floor*osc
    for l,r,v in layers:
        extra=osc if b>=l else min(osc,(supom*H*dvalue(l-b)).upper())
        out+=extra*R(v)/100
    return min(osc,out.upper())
