"""Bound B Pi K h using signed columns on local hat averages."""
from matrix import *
from local import floor
@lru_cache(None)
def vanish(gap):
    # D' is negative on the negative ray, positive on the positive ray.
    assert gap!=0
    s=R(gap)/1000
    x=(-abs(s)).exp()
    if gap<0:return -k*x*x.atanh()
    return k*(1-x.atanh()/x)
def improve(ed,om,oo,inputs,B,md,CM,TD,E,st,emb,normlift,Bmom,Lmom):
    N=len(ed)
    # Input contributions restricted to interior panels.
    assert all(u[0].is_zero() and u[-1].is_zero() for u in inputs)
    ex,weights,rats,ell=coeffs(ed)
    masses=[e/(2*k) for e in ell]
    lim=[[] for _ in inputs]
    amps=[[] for _ in inputs]
    for idx,u in enumerate(inputs):
        interp=idx in (1,2)
        for j in range(N):
            l=u[j]*oo[j]
            r=u[j+1]*oo[j+1]
            amps[idx].append(max(l.upper(),r.upper()))
            a=zero
            if j:
                q=R(ed[j]-ed[j-1])/1000
                a+=l*min((1-rats[j-1][0]*q).upper(),(q.expm1()/(3 if interp else 1)).upper())
            if j<N-1:
                q=R(ed[j+1]-ed[j])/1000
                a+=r*min((rats[j][1]*q-1).upper(),(q.expm1()/(3 if interp else 1)).upper())
            lim[idx].append((a/masses[j]/om[j]).upper())
    # j=0 has an infinite hat support. Leave phi_0*h in the residual.
    origin=[(v[0]*om[0]*masses[0]).upper() for v in lim]
    for v in lim:v[0]=zero
    # For disjoint hats the variation is bounded by nearest endpoint variation.
    far=R('4e-14')
    assert 2*k*R(-32).exp()/(1-R(-32).exp())<far
    width=[]; near=[]
    for j in range(1,N):
        H=R(ed[min(N-1,j+1)]-ed[j-1])/1000
        assert zero < H <= 2
        width.append(H)
        # For |r| <= H subtract k+log(H/2)/pi from D.
        rough=(4*H/pi*(H.exp()*(1+H/2)+H.expm1()*(2/H).log())).upper()
        if H<R('.6'):
            # Drop the hat in the log variance, keep its exact mass in Cauchy-Schwarz.
            mass=masses[j]
            rough=min(rough,(((2*H*mass).sqrt()+mass*H.exp()*H*((2/H).log()+one/2))/pi).upper())
        near.append(rough)
    # Precompute disjoint variation, multiplied by the hat mass. The
    # target interval numbered i runs from i-1 to i, with i=0 starting at -30.
    Z=[]
    for i in range(N):
        a,b=(ed[i-1] if i else -30000),ed[i]
        row=[]
        for j in range(1,N):
            l,r=ed[j-1],ed[min(j+1,N-1)]
            if l>b+16000 or r<a-16000:val=far*masses[j]/2
            elif l>b:val=(vanish(r-b)-vanish(l-b))*masses[j]/2
            elif r<a:val=(vanish(l-a)-vanish(r-a))*masses[j]/2
            else:val=near[j-1]
            row.append(val.abs_upper())
        Z.append(row)
    Z=Mat(Z)*Mat([u[1:] for u in amps]).transpose()
    # phi_0 h supported on first panel. Bound D by its absolute mass
    # there, and intersect the entire residual with C_D X times its norm.
    ep=Ak(xs)+k*xs.log()+k
    scale=[(max(u)+emb(v)).upper() for u,v in zip(inputs,lim)]
    for i in range(N):
        for j in range(len(inputs)):
            Z[i,j]=min((Z[i,j]+amps[j][0]*(k*(R(ed[1]-ed[0])/1000)+ep)).upper(),
                       (cd*ex[i]*scale[j]).upper())
    A=absmat(B-Mat([[int(i==j) for j in range(N)] for i in range(N)]))
    nodal=A*Mat(lim).transpose()
    coeff=E*Mat([[2*k*x for x in origin]])
    cm=Mat(N,len(inputs),[st['Jm'][i]*Z[i,j] for i in range(N) for j in range(len(inputs))])
    td=Mat(N,len(inputs),[st['Jd'][i]*Z[i,j] for i in range(N) for j in range(len(inputs))])
    extra=coeff+CM*cm+TD*td
    for i in range(N+1):
        for j in range(len(inputs)):
            extra[i,j]+=scale[j]*(st['yinit']*CM[i,0]+st['dinit']*TD[i,0])
    defect=R(md['R_embedded'])+R(md['BdM_embedded'])
    moment=absmat(Bmom)*Mat(lim).transpose()
    results=[]
    for j,u in enumerate(inputs):
        main=emb([nodal[i,j] for i in range(N)])
        rem=emb([extra[i,j] for i in range(N)])
        total=(normlift([nodal[i,j]+extra[i,j] for i in range(N)],u)+defect*max(lim[j])/floor).upper()
        scalar=(moment[0,j]+extra[N,j]+Lmom*(2*k*origin[j]+lh*defect*max(lim[j]))).abs_upper()
        results.append((total,scalar))
        print('average',j,'main',main,'remainder',rem,'total',total,flush=True)
    return results
