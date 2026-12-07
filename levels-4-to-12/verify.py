"""Exact verification for Straight lines and pseudolines at levels four through twelve."""
import argparse
import gzip
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
from check_tables import compare, high_tables

ROOT=Path(__file__).resolve().parent
LEVELS=ROOT/'levels'
AUTO=LEVELS/'automaton'
HIGH=LEVELS/'higher_lower'
GEOM=LEVELS/'stretchability'
TWELVE=ROOT/'twelve'
CXX=os.environ.get('CXX','c++')
if not __debug__:
    raise SystemExit("Use ordinary Python without optimization. Several exact checks use assert.")
os.environ['PYTHONDONTWRITEBYTECODE']='1'

def call(*args,cwd=None,collect=False):
    argv=[str(arg) for arg in args]
    print('+', ' '.join(Path(t).name if t.startswith('/') else t for t in argv),flush=True)
    return subprocess.run(argv,cwd=cwd or ROOT,check=True,text=True,stdout=subprocess.PIPE if collect else None).stdout

def py(path,*args):
    return call(sys.executable,path.name,*args,cwd=path.parent)

def build(src,target,*libs):
    call(CXX,'-O3','-std=c++20',src,'-o',target,*libs)
    return target

def finite(tmp):
    exe=build(ROOT/'check_finite.cpp',tmp/'finite')
    compare(call(exe,collect=True))
    for f,args in [
        (LEVELS/'c4lower/rank4_straight_exact.py',()),
        (LEVELS/'c4lower/rank5/rank5_exact.py',()),
        (HIGH/'rank6_exact.py',()),
        (AUTO/'rank7_geometry/verify_rank7.py',()),
        (HIGH/'flexible_certificate.py',('verify','rank8_exact_coordinates.json')),
        (AUTO/'rank9_geometry/verify_rank9.py',()),
    ]: py(f,*args)
    high_tables(AUTO)
    py(LEVELS/'c4lower/fullturn/verify_full.py','4')
    sys.path.insert(0,str(ROOT/'examples'))
    from count_twelve_sets import count
    points=json.loads((ROOT/'examples/51_sites.json').read_text())
    assert len(points)==51 and count(points,12)==174
    print('51 ordinary sites give 174 full-direction twelve-sets.',flush=True)

def periods(tmp):
    data=[(ROOT/'examples'/f'rank{k}.json') for k in range(1,5)]
    data.extend(HIGH/f'rank{k}_witness.json' for k in range(5,10))
    data.extend([HIGH/'r307_relative_witness.json',LEVELS/'beams/policy/policy11_36_11_witness.json',TWELVE/'transfer/straight_period17.json'])
    py(HIGH/'verify_periodic_quadratics.py',*data)
    cert=LEVELS/'scalar_certificates'
    exe=build(cert/'verify.cpp',tmp/'scalar')
    for k,(p,q) in enumerate([(21,10),(7,3),(53,21),(19,7),(43,15),(160,53),(111,35),(89,27)],4):
        call(exe,'check',k,p,q,cert/f'k{k}.bin')
        cycle=cert/f'k{k}_cycle.txt'
        if cycle.exists():call(exe,'cycle',k,p,q,cycle)

def geometry(tmp):
    py(GEOM/'rank10_short_verify.py')
    py(GEOM/'rank11_separation_verify.py')
    py(HIGH/'rank10_prefix_check.py','rank10_finite_prefix.json')
    py(AUTO/'rank11_geometry/verify_92.py')
    py(AUTO/'check_rank11_envelope.py')
    exe=build(AUTO/'verify_lean_rank10.cpp',tmp/'check10')
    call(exe,'check',AUTO/'rank10_short_words.txt',AUTO/'lean_rank10_potential.bin')

def eleven(tmp):
    core=build(ROOT/'build_core128.cpp',tmp/'core128','-lzstd')
    prefix=tmp/'core11'
    call(core,11,prefix)
    exe=build(ROOT/'check_rank11_upper.cpp',tmp/'eleven','-lzstd')
    call(exe,prefix,LEVELS/'c4upper/rank11_ringel_words.txt',LEVELS/'c4upper/aho11_ringel_potential.bin')

def large_finite(tmp):
    lib=tmp/'levels.so'
    call(CXX,'-std=c++20','-O3','-shared','-fPIC',AUTO/'level_scan.cpp','-lgmpxx','-lgmp','-o',lib)
    os.environ['LEVEL_SCAN_SO']=str(lib)
    tasks=[
        ('rank10_graft_check.py','rank10_graft_bound.json','--fast'),
        ('compact_boundary_check.py','rank10_compact_bound.json','--fast'),
        ('summarize_rank10_finite.py','rank10_combined_finite.json','--fast'),
        ('compact_affine_options.py','rank10_short_exact.json','--verify'),
        ('direct_cap_tiles.py','rank10_direct_cap_sources_movable.json','--verify'),
        ('rank10_direct_aggregate.py','rank10_final_bounds.json','--verify')]
    for f,*args in tasks:py(HIGH/f,*args)

def twelve_local(tmp):
    py(TWELVE/'verify.py')
    call('sh',ROOT/'twelve_progression/check.sh')

def twelve_global(tmp):
    exe=build(ROOT/'check_rank12_global.cpp',tmp/'global12','-lzstd')
    potential=tmp/'potential12.bin'
    with gzip.open(TWELVE/'transfer/potential.bin.gz','rb') as f,potential.open('wb') as dest:
        shutil.copyfileobj(f,dest)
    call(exe,potential,TWELVE/'data/critical0.tsv',TWELVE/'data/critical1.tsv')

def rebuild_layers(tmp):
    core=build(ROOT/'build_core128.cpp',tmp/'core128','-lzstd')
    checkpoint=build(AUTO/'finite_checkpoint.cpp',tmp/'checkpoint','-fopenmp','-lzstd')
    empty=tmp/'unrestricted.txt';empty.write_text('')
    for rank,limit,pseudolimit,words in ((10,330,139,AUTO/'rank10_short_words.txt'),(11,289,188,LEVELS/'c4upper/rank11_ringel_words.txt')):
        prefix=tmp/f'base{rank}'
        call(core,rank,prefix)
        for suffix,target,word in [('pseudoline',pseudolimit,empty),('straight_upper',limit,words)]:
            # The archived driver writes a self-describing log and checks every
            # coordinate when testing equal normalized layers.
            output=call(checkpoint,rank,prefix,word,target,3,tmp/f'rows_{rank}_{suffix}',collect=True)
            name=(f'physical_{rank}.log' if suffix=='pseudoline' else
                  ('finite10_short_final.log' if rank==10 else 'finite11_ringel_final.log'))
            reference=(AUTO/name).read_text().splitlines()
            observed=output.splitlines()
            entries={int(n):int(value) for n,value in (line.split() for line in observed if len(line.split())==2 and line.split()[0].isdigit())}
            shifts=[line.split()[1:] for line in observed if line.startswith('exact-full-vector-shift')]
            if not shifts:
                raise AssertionError(f'No complete value-vector shift at rank {rank}, {suffix}')
            lo,hi,inc=map(int,shifts[-1])
            step=hi-lo
            for line in reference:
                terms=line.split()
                if len(terms)!=2 or not all(t.isdigit() for t in terms):continue
                n,value=map(int,terms)
                if n in entries:actual=entries[n]
                elif n>hi:
                    cycles=(n-lo)//step
                    actual=entries[n-cycles*step]+cycles*inc
                else:raise AssertionError((n,value))
                assert actual==value,(rank,suffix,n,actual,value)
            print(f'Rank {rank}, {suffix}: reproduced all recorded scalar maxima, full-vector gain {inc} in {step} sites.',flush=True)

COMMANDS={'finite':finite,'periods':periods,'geometry':geometry,'eleven':eleven,
          'large-finite':large_finite,'twelve-local':twelve_local,'twelve-global':twelve_global,
          'rebuild-layers':rebuild_layers}
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('section',choices=['all',*COMMANDS],nargs='?',default='all')
    args=parser.parse_args()
    with tempfile.TemporaryDirectory(prefix='fixed-levels-') as work:
        for label,operation in COMMANDS.items():
            if args.section==label or (args.section=='all' and label!='rebuild-layers'):
                operation(Path(work))
