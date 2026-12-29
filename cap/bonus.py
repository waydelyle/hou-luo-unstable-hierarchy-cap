"""Optional B3 eigenpair. Run after the five-CAP production build."""
if not __debug__: raise RuntimeError("Enable Python assertions")
import argparse
from assemble import ROOT, guard, build, matrix, stage
from run import certify, check_derived_hashes, digest, extra_checks
import json
label='eigen_b3_1'
wd=ROOT/label

def inputs():
    guard()
    for line in (ROOT/'bonus_inputs.sha256').read_text().splitlines():
        expected,name=line.split()
        assert digest(ROOT/name)==expected,name
    data=json.loads((ROOT/'results.json').read_text())
    for case in data['cases'].values():
        assert case['identical'] and case['passed']
        for name,expected in case['sha256'].items():assert digest(ROOT/name)==expected
    cert=ROOT/'b3_cap_certificate.json'
    extra_checks(json.loads(cert.read_text()))
    assert (ROOT/'b3/b3_cap_certificate.json').read_bytes()==cert.read_bytes()
    stage('b3','verifier','--branch-cap',str(cert),log='bonus_profile_check')

def finish(replay=False):
    data=certify(label,replay)
    (ROOT/'bonus_results.json').write_text(json.dumps(data,indent=2)+'\n')

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',action='store_true')
    args=parser.parse_args()
    inputs()
    if args.replay:
        check_derived_hashes((label,))
    else:
        stage(label,'mesh')
        build(label)
        matrix(label)
    finish(args.replay)
