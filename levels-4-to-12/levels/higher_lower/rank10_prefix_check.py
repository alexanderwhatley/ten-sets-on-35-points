"""Integer-only verification of finite straight rank-ten witnesses."""
import argparse,json
from itertools import accumulate
from pathlib import Path
from cap_extension import enumerate_edges
def verify(data):
    for key,record in data['cases'].items():
        n=int(key);gaps=record['gaps'];offset=record['offsets']
        assert len(gaps)==n-1 and len(offset)==n and min(gaps)>0
        x=list(accumulate(gaps,initial=0))
        value=len(enumerate_edges(x,offset,10))
        assert value==record['straight_lower'],(n,value,record['straight_lower'])
        assert value<=record['straight_upper']<=record['unrestricted_upper']
    assert all(data['cases'][str(n)]['straight_lower']==data['cases'][str(n)]['unrestricted_upper']for n in range(10,85))
    e=data['cases']['85'];assert e['straight_lower']==e['straight_upper']<e['unrestricted_upper']
    print('Rank-ten integer lower witnesses verified at all sizes',min(map(int,data['cases'])), 'through',max(map(int,data['cases'])))
    print('First strict rank-ten gap',85,e['straight_lower'],e['straight_upper'],e['unrestricted_upper'])
def assemble(out):
    E=json.loads(Path('finite_rank10_edges.json').read_text());base={int(n):len(z)for n,z in E.items()}
    reduced={}
    for line in Path('../automaton/finite_aho10_short.log').read_text().splitlines():
        p=line.split()
        if len(p)==4 and all(i.isdigit()for i in p):
            n,real,ps,_=map(int,p);assert n not in base or base[n]==ps;reduced[n]=real
    D={}
    for n in range(10,max(base)+1):
        cand=list(Path('finite').glob(f'k10n{n}_*.json'))
        if n==85:cand.append(Path('finite10_n85_lower247.json'))
        if not cand:break
        a=min((json.loads(f.read_text())for f in cand),key=lambda s:(-s['score'],sum(len(str(x))for x in s['gaps']+s['offsets'])))
        D[str(n)]={'straight_lower':a['score'],'straight_upper':reduced.get(n,base[n]),'unrestricted_upper':base[n],'gaps':a['gaps'],'offsets':a['offsets']}
    data={'rank':10,'cases':D};verify(data)
    out.write_text(json.dumps(data,separators=(',',':'))+'\n')
if __name__=='__main__':
    c=argparse.ArgumentParser();c.add_argument('data');c.add_argument('--assemble',action='store_true');a=c.parse_args()
    if a.assemble:assemble(Path(a.data))
    else:verify(json.loads(Path(a.data).read_text()))
