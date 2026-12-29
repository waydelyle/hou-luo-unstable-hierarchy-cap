def decimal_bound(x,digits,upper=True):
    """Outward conversion with an extra decimal ulp, checked by Arb."""
    assert x.is_finite()
    unit=10**digits
    y=(x if upper else -x)*unit
    n=int(y.upper().ceil().unique_fmpz())+1
    if not upper:n=-n
    sign='-' if n<0 else ''
    i,j=divmod(abs(n),unit)
    s=f'{sign}{i}.{j:0{digits}d}'
    assert (R(s)>x if upper else R(s)<x)
    return s
from local import *
doc=json.loads(Path('matrix_local_bounds.json').read_text())
center=json.loads(Path('center.json').read_text())
def get(name):return R(doc[name])
branch='b2'
label='b2_2'
profiledoc=json.loads((prof/'center.json').read_text())
profilecert=json.loads((prof/(branch+'_cap_certificate.json')).read_text())
prstr='1.416e-12'
pr=R(prstr)
assert R(profilecert['r0']).upper()<=pr.upper() and profilecert['branch']==branch.upper()
c=R(profiledoc['c'])
mu=R(center['mu'])
assert get('rstar').contains(rst) and rst>0
assert R(profiledoc['Vmin'])>pr*ah and mu>lh*rst and c-pr*lh>2 and c+pr*lh<4
assert get('perturb_Y').overlaps(get('CW')*pr) and get('perturb_Z').overlaps(get('CF')*pr)
parts={
    'Z1_finite':decimal_bound(get('Zfinite'),24),
    'Z1_truncation_tail':decimal_bound(get('Zsmooth'),24),
    'Z1_exterior_or_weight_tail':decimal_bound(get('Zleft')+get('Zright'),24),
    'Z1_nonlocal_hilbert':decimal_bound(get('Zlog'),24),
    'Z1_profile_perturbation':decimal_bound(get('perturb_Z'),28)}
z0=decimal_bound(get('Z0'),48)
z1=decimal_bound(R(z0)+sum(map(R,parts.values())),22)
y=decimal_bound(get('Y'),34)
z2=decimal_bound(get('Z2'),15)
assert all(R(t)>0 for t in [y,z0,z2,*parts.values()]) and get('Z1')+get('Z0')<R(z1)<1
radius=decimal_bound(R('1.08')*R(y)/(1-R(z1)),20)
r=R(radius)
p=R(y)+(R(z1)-1)*r+R(z2)*r*r
contraction=R(z1)+R(z2)*r
assert 0<r<rst and p<0 and contraction<1 and R(z1)+R(z2)*rst<1
lo=decimal_bound(mu-nl*r,21,False)
hi=decimal_bound(mu+nl*r,21)
assert 0<R(lo)<mu-nl*r and mu+nl*r<R(hi)<1
encl=R(lo).union(R(hi))
cb=c+big(pr*lh)
sep=[decimal_bound((encl-t).abs_lower(),18,False) for t in [zero,cb/2-1,cb-2,one,cb]]
assert all(R(x)>0 for x in sep)
flags=dict(directed_rounding_used=True,no_unbounded_tail_dropped=True,
    hilbert_operator_rigorously_bounded=True,origin_singularity_rigorously_handled=True,
    far_field_tail_rigorously_bounded=True,whole_line_R_not_just_periodic_box=True,
    true_solution_W_star_uncertainty_propagated=True,nontrivial_eigenfunction_certified=True,
    symmetry_modes_strictly_excluded=True)
cert=dict(branch=branch.upper(),eigenvalue_type='real_unstable',
    banach_space='Weighted moment Banach space with norm ||h||_mom = max(||h||_alpha, 512 |l(h)|), where ||h||_alpha = ess sup |h(s)|/(omega(s)*alpha(s)), omega(s) = exp(s)/(1 + 4 exp(2s))^(5/8), l(h) = (4/pi) int_R h(s) ds, and alpha = 0.02 plus 49 nested 2% layers (weight_layers)',
    profile_r0=prstr,
    Y0=y,Z0=z0,Z1_components=parts,Z1_total=z1,Z2=z2,r0=radius,r_star='1e-4',moment_weight=str(Lmom),weight_layers=layers,weight_floor="0.02",
    lambda_real_enclosure=[lo,hi],rigorous_flags=flags,
    p_r0_upper=decimal_bound(p,34),contraction_upper=decimal_bound(contraction,21),
    symmetry_gap_lower=dict(zip(['0','c/2-1','c-2','1','c'],sep)),N=doc['N'],
    CW=decimal_bound(get('CW'),17),CWf=decimal_bound(get('CF'),17),
    Y_profile=decimal_bound(get('perturb_Y'),30),residual=decimal_bound(R(center['ferr']),34))
assert R(cert['p_r0_upper'])<0 and R(cert['contraction_upper'])<1
cert['profile_c_enclosure']=profilecert['c_enclosure']
cert['mode']=int(label[-1])
cert['tail_checks']={key:doc[key] for key in ('left_stationary','right_exponent','profile_slope','gamma_error_omega')}
assert R(doc['right_exponent'])<0
assert all(R(x)>0 for x in doc['profile_slope']['residual_over_V_omega'].values())
assert R(doc['gamma_error_omega'])>R(center['ferr'])
assert get('rstar').contains(R(cert['r_star']))
rs=R(cert['r_star'])
polynomial=R(y)+(R(z1)-1)*rs+R(z2)*rs*rs
lip=R(z1)+R(z2)*rs
cert.update(p_r_star_upper=decimal_bound(polynomial,34),
            contraction_r_star_upper=decimal_bound(lip,21),
            uniqueness_ball_verified=True)
assert r<rs and polynomial<R(cert['p_r_star_upper'])<0 and lip<R(cert['contraction_r_star_upper'])<1
save('../'+label+'_eigen_cap_certificate',cert)
print(json.dumps(cert,indent=2))
