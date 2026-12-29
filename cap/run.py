"""One-command five-CAP production build, verification and binary replay."""
if not __debug__: raise RuntimeError("Enable Python assertions")
import argparse
from fractions import Fraction as Q
from assemble import ROOT, SHA, assemble, guard, stage, ThreadPoolExecutor
import hashlib
import json
import time

LABELS=('b2','b3','eigen_b1','eigen_b2_1','eigen_b2_2')

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def cert_path(label):
    if label.startswith('eigen_'):
        return ROOT/(label[6:]+'_eigen_cap_certificate.json')
    return ROOT/(label+'_cap_certificate.json')

def controls():
    guard()
    for line in (ROOT/'inputs.sha256').read_text().splitlines():
        expected,name=line.split()
        assert digest(ROOT/name)==expected,name
    stage('b1','verifier','--self-test',log='self_test')
    stage('b1','verifier','--branch-cap','b1_cap_certificate.json')
    assert json.loads((ROOT/'b1/verifier.log').read_text())['passed'] is True

def extra_checks(d):
    # Independent exact decimal recheck, including fields outside verifier scope.
    z=Q(d['Z1_total'])
    assert Q(d['Z0'])+sum(map(Q,d['Z1_components'].values()))<=z<1
    assert d['uniqueness_ball_verified'] is True and 0<Q(d['r0'])<Q(d['r_star'])
    for key,field in [('r0','contraction_upper'),('r_star','contraction_r_star_upper')]:
        r=Q(d[key])
        lip=z+Q(d['Z2'])*r
        assert lip<=Q(d[field])<1
        assert Q(d['Y0'])+(lip-1)*r<=Q(d['p_'+key+'_upper'])<0
    if 'profile_r0' in d:
        a,b=map(Q,d['lambda_real_enclosure'])
        assert 0<a<b<1
        c0,c1=map(Q,d['profile_c_enclosure'])
        modes={'0':(0,0),'c/2-1':(c0/2-1,c1/2-1),'c-2':(c0-2,c1-2),
               '1':(1,1),'c':(c0,c1)}
        for name,(l,h) in modes.items():
            assert 0<Q(d['symmetry_gap_lower'][name])<=max(a-h,l-b)
        assert d['branch'] in ('B1','B2','B3')
        ref=ROOT/d['branch'].lower()/(d['branch'].lower()+'_cap_certificate.json')
        base=json.loads(ref.read_text())
        assert Q(d['profile_r0'])>=Q(base['r0']) and d['profile_c_enclosure']==base['c_enclosure']

def certify(label,compare_existing=False):
    wd=ROOT/label
    eigen=label.startswith('eigen_')
    local=label=='eigen_b2_2'
    cert=cert_path(label)
    tail='_local' if local else ''
    artifacts=[wd/('matrix'+tail+'_'+key+'.json') for key in ('bounds','envelopes')]+[cert]
    def hashes():
        return {str(p.relative_to(ROOT)):digest(p) for p in artifacts}
    def one(prefix):
        def run(name):
            return stage(label,name+tail,log=prefix+name)
        elapsed={'bounds':run('bounds'),'radius':run('radius')}
        if not eigen:
            cert.write_bytes((wd/cert.name).read_bytes())
        extra_checks(json.loads(cert.read_text()))
        elapsed['verifier']=stage(label,'verifier','--eigen-cap' if eigen else '--branch-cap',
                                  str(cert),log=prefix+'verifier')
        assert json.loads((wd/(prefix+'verifier.log')).read_text())['passed'] is True
        return elapsed
    if compare_existing:
        first=json.loads((wd/'timings.json').read_text())['proof']
    else:
        first=dict(json.loads((wd/'assembly_times.json').read_text()),**one(''))
    before=hashes()
    replay=one('replay_')
    assert before==hashes(),label+' replay mismatch'
    data=dict(proof=first,proof_seconds=sum(first.values()),replay=replay,
              replay_seconds=sum(replay.values()),sha256=before,identical=True,passed=True)
    (wd/'timings.json').write_text(json.dumps(data,indent=2)+'\n')
    print(f'{label} PASS, byte-identical bounds, envelopes and certificate',flush=True)
    return data

def conclude(labels=LABELS):
    if 'eigen_b2_2' in labels:
        def interval(label):
            return list(map(Q,json.loads(cert_path(label).read_text())['lambda_real_enclosure']))
        gap=interval('eigen_b2_1')[0]-interval('eigen_b2_2')[1]
        assert gap>Q('0.347166')
    report={'verifier_sha256':SHA,'self_test':'9/9','cases':{}}
    for label in labels:
        wd=ROOT/label
        record=json.loads((wd/'timings.json').read_text())
        assert record['identical'] and record['passed']
        for name,expected in record['sha256'].items(): assert digest(ROOT/name)==expected
        extra_checks(json.loads(cert_path(label).read_text()))
        report['cases'][label]=record
    (ROOT/'results.json').write_text(json.dumps(report,indent=2)+'\n')

def check_derived_hashes(labels):
    manifest=ROOT/'SHA256SUMS.derived'
    if not manifest.exists():
        return
    expected_map={}
    for line in manifest.read_text().splitlines():
        if not line.strip(): continue
        h,name=line.split()
        expected_map[name]=h
    for label in labels:
        rel=f'{label}/matrix_data.json'
        if rel in expected_map:
            assert digest(ROOT/rel)==expected_map[rel],rel+' SHA-256 mismatch'

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--replay',action='store_true',help='replay from existing matrices and compare with existing outputs')
    args=parser.parse_args()
    start=time.monotonic()
    controls()
    if args.replay: check_derived_hashes(LABELS)
    else: assemble()
    with ThreadPoolExecutor(4) as pool:
        jobs={label:pool.submit(certify,label,args.replay) for label in LABELS[:3]}
        jobs['b2'].result()
        for label in LABELS[3:]:
            jobs[label]=pool.submit(certify,label,args.replay)
        for job in jobs.values():job.result()
    conclude()
    print(f'All five PASS in {time.monotonic()-start:.3f} seconds')
if __name__=='__main__': main()
