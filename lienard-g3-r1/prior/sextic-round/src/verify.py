"""Offline verifier for the second round. Use Python with assertions enabled."""
import argparse
import gzip
import hashlib
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

ROOT = Path(__file__).resolve().parents[1]
if not __debug__:
    raise RuntimeError("Python optimization disables proof assertions")

def checksum(file):
    checked = 0
    for line in file.read_text(encoding='utf8').splitlines():
        digest, path = line.split("  ",1)
        ref = (ROOT/path).resolve()
        if ROOT not in ref.parents or hashlib.sha256(ref.read_bytes()).hexdigest() != digest:
            raise ValueError("Checksum failure: " + path)
        checked += 1
    if checked == 0:
        raise ValueError("Empty checksum list")
    print(file.name, checked, "files verified.", flush=True)

def run(args):
    os.chdir(ROOT)
    start=time.monotonic()
    checksum(ROOT/'MANIFEST.sha256')
    checksum(ROOT/'checks/frozen-inputs.sha256')
    with tempfile.TemporaryDirectory(prefix='.proof-', dir=ROOT) as temp:
        os.environ['TMPDIR']=temp
        for name in ['algebra','coverage']:
            subprocess.run([sys.executable, '-B','src/'+name+'.py'],check=True)
        modes=['STANDARD','DIRECTED'] if args.mode=='both' else [args.mode.upper()]
        for mode in modes:
            print('Arithmetic mode',mode,flush=True)
            def compile_cpp(name, *flags):
                target = Path(temp)/name
                subprocess.run([os.environ.get('CXX','g++'),'-std=c++20','-O3',
                                '-fno-fast-math','-frounding-math','-ffp-contract=off',
                                '-D'+mode,*flags,'src/'+name+'.cpp','-o',str(target)],
                               check=True)
                return target
            def replay(exe, chart):
                print('Checking',chart,flush=True)
                # Uncompress and check CRC before sending the complete file.
                data=gzip.decompress((ROOT/'checks'/(chart+'.gz')).read_bytes())
                subprocess.run([exe],check=True,input=data)
            for source in ['inner','sign','envelope']:
                subprocess.run([compile_cpp(source)], check=True)
            replay(compile_cpp('core_replay','-DSTRENGTH'),'edge')
            normal=compile_cpp('core_replay')
            replay(normal,'high')
            replay(normal,'merge')
            if args.quick:
                continue
            for chart in ['band','core','mid']:
                replay(normal,chart)
            for chart in ['left','right','direction']:
                flags=[] if chart=='direction' else ['-D'+chart.upper()+'_CHART']
                replay(compile_cpp('replay',*flags),chart)
    print('Partial check only.' if args.quick else 'All requested charts passed.',
          'Elapsed %.1f s.'%(time.monotonic()-start))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--mode', choices=['standard','directed','both'], default='both')
    parser.add_argument('--quick',action='store_true',
                        help='Check files, geometry, algebra, inner, sign, envelope, edge, high and merge.')
    run(parser.parse_args())
