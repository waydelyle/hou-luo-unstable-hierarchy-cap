"""Negative controls for the extra production checks beyond the standalone verifier."""
if not __debug__: raise RuntimeError("Enable Python assertions")
import os
import copy
import json
import subprocess
import sys
from unittest.mock import patch
import assemble
from run import ROOT, LABELS, cert_path, check_derived_hashes, extra_checks

ALL_LABELS = LABELS + ('eigen_b3_1',)

def reject(label,operation,kind=AssertionError):
    try: operation()
    except kind:
        print('PASS rejected',label)
        return
    raise AssertionError('Unexpected acceptance of '+label)

def profile_controls():
    # Deliberately invalid layer tuning and widths, in memory only.
    os.chdir(ROOT/'b3')
    sys.path.insert(0,str(ROOT/'profile'))
    import averaging
    from constants import R
    source=(ROOT/'profile/weight.py').read_text()
    for label,old,new in [('zero floor','15 if layers','0 if layers'),
                          ('backward layer','-1400,3000','3500,3000'),
                          ('negative height','3000,8','3000,-8'),
                          ('weight above one','3000,8','3000,9')]:
        assert old in source
        reject(label,lambda:exec(source.replace(old,new),{}))
    nodes=[0,1001,2002]
    weights=averaging.coeffs(nodes)[1]
    u=[[R(0),R(1),R(1),R(0)]]
    reject('H=2.002',lambda:averaging.improve(nodes,weights,[R(1)]*4,u,*([None]*8)))

def main():
    assemble.guard()
    with patch.object(assemble,'SHA','0'*64):
        reject('wrong verifier digest',assemble.guard,RuntimeError)
    for name in ('run.py','bonus.py','assemble.py','profile/bounds.py','eigen_b1/radius.py',
                 'eigen_b2_1/center.py','eigen_b2_2/bounds_local.py',
                 'eigen_b3_1/center.py','eigen_b3_1/bounds.py','eigen_b3_1/radius.py'):
        p=subprocess.run([sys.executable,'-B','-O',str(ROOT/name)],capture_output=True)
        assert p.returncode and b'Enable Python assertions' in p.stderr
        print('PASS rejected optimized',name)
    profile_controls()
    for label in ALL_LABELS:
        cert=json.loads(cert_path(label).read_text())
        extra_checks(cert)
        for key in ('p_r_star_upper','contraction_r_star_upper','uniqueness_ball_verified'):
            bad=copy.deepcopy(cert)
            bad[key]=False if key=='uniqueness_ball_verified' else '1'
            reject(label+' '+key,lambda:extra_checks(bad))
        for mode in cert.get('symmetry_gap_lower',{}):
            bad=copy.deepcopy(cert)
            bad['symmetry_gap_lower'][mode]='10'
            reject(label+' inflated gap '+mode,lambda:extra_checks(bad))
        if 'profile_r0' in cert:
            bad=copy.deepcopy(cert)
            bad['profile_r0']='1e-30'
            reject(label+' understated profile_r0',lambda:extra_checks(bad))
    # Verify derived matrix_data.json digests if present on disk
    present=[lbl for lbl in ALL_LABELS if (ROOT/lbl/'matrix_data.json').exists()]
    if present:
        check_derived_hashes(present)
        print('PASS verified derived matrix_data.json SHA-256 for',len(present),'cases')

if __name__=='__main__':main()
