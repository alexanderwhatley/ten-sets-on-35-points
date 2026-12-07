"""Verify all straight-line lower bounds for the rank-six finite pseudoline targets."""
import json
from pathlib import Path
from cap_extension import make,enumerate_edges,extension

def main():
    data=json.loads(Path(__file__).with_name('rank6_exact_coordinates.json').read_text())
    p=data['period'];reward=data['reward'];k=data['rank'];base=data['first_periodic'];tab=data['upper_base']
    th={int(r):v for r,v in data['templates'].items()}
    assert sorted(th)==list(range(p))
    def upper(n):
        if n<base:return tab[n-k]
        q,r=divmod(n-base,p);return tab[base+r-k]+reward*q
    for r,t in sorted(th.items()):
        n=t['start'];assert n%p==r
        x,b=make(t,n);edges=enumerate_edges(x,b,k)
        assert len(edges)==upper(n),(n,len(edges),upper(n))
        assert t['cut']==extension(t,n,edges,reward)
        if n<base:
            for m in range(n,base+p,p):assert upper(m+p)-upper(m)==reward
    for n in range(k,max(t['start'] for t in th.values())):
        t=th[n%p]
        if n>=t['start']:continue
        if str(n) in data['finite']:x,b=data['finite'][str(n)]
        else:x,b=make(t,n)
        assert len(x)==len(b)==n and all(a<c for a,c in zip(x,x[1:]))
        assert len(enumerate_edges(x,b,k))==upper(n),n
    print(f'All {p} growing residue classes and every finite prefix verified; {len(data["finite"])} explicit exceptional coordinate arrays.')
if __name__=='__main__':main()
