"""Build from bundled proposals. At most four single-threaded Arb workers."""
if not __debug__: raise RuntimeError("Enable Python assertions")
import hashlib, json, os, subprocess, sys, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
os.environ.update(OMP_NUM_THREADS='4',OPENBLAS_NUM_THREADS='4',PYTHONDONTWRITEBYTECODE='1')
ROOT=Path(__file__).resolve().parent
VERIFIER=ROOT.parent/'verification/verify_certificates.py'
SHA='caab29c79a78d8341ad22d9bb68fd1c62bee80a84202a2feb0e517b3cd961bdd'
def guard():
    if not VERIFIER.exists() or hashlib.sha256(VERIFIER.read_bytes()).hexdigest()!=SHA:
        raise RuntimeError('Unexpected verifier SHA256')
def stage(label,name,*args,log=None):
    wd=ROOT/label
    script=VERIFIER if name=='verifier' else (wd if label.startswith('eigen') else ROOT/'profile')/(name+'.py')
    guard()
    start=time.monotonic()
    path=wd/((log or name)+'.log')
    with path.open('w') as fp:
        proc=subprocess.run([sys.executable,'-B','-u',str(script),*args],cwd=wd,stdout=fp,stderr=subprocess.STDOUT)
    if proc.returncode: raise RuntimeError(str(path)+'\n'+path.read_text()[-2000:])
    elapsed=time.monotonic()-start
    print(f"{label} {log or name} {elapsed:.3f}",flush=True)
    return elapsed
def build(label,dependency=None):
    if dependency:dependency.result()
    times={}
    def run(name,*args):
        times[name]=stage(label,name,*args)
        (ROOT/label/'assembly_times.json').write_text(json.dumps(times,indent=2)+'\n')
    if label.startswith('eigen'):
        run('center')
    else:
        run('mesh','.73' if label=='b3' else '1')
        run('constants')
        run('center')
        run('margins')
def matrix(label):
    seconds=stage(label,'matrix')
    path=ROOT/label/'assembly_times.json'
    path.write_text(json.dumps(dict(json.loads(path.read_text()),matrix=seconds),indent=2)+'\n')
def assemble():
    # Start both profile centers first. Each eigen center reads its profile
    # only after all the relevant coefficients and enclosures are on disk.
    start=time.monotonic()
    with ThreadPoolExecutor(4) as pool:
        b3=pool.submit(build,'b3')
        b2=pool.submit(build,'b2')
        b1=pool.submit(build,'eigen_b1')
        def finish(label,ready):
            ready.result()
            matrix(label)
        def eigen(label):
            build(label,b2)
            matrix(label)
        tasks=[pool.submit(finish,'b3',b3),pool.submit(finish,'b2',b2),
               pool.submit(finish,'eigen_b1',b1),pool.submit(eigen,'eigen_b2_1'),
               pool.submit(eigen,'eigen_b2_2')]
        for task in tasks: task.result()
    print('assembly wall seconds',time.monotonic()-start,flush=True)
if __name__=='__main__':assemble()
