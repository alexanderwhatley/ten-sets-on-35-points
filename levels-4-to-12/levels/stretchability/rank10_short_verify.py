"""Verify the eleven-action ordinary rank-ten exclusion and its symmetry."""
from pathlib import Path
from collections import Counter
import json
from rank10_separation_verify import orientation_obstruction,decode

def reflect(k,en,st):
    # Skeleton of old/new crossings. A last column turns an old ending
    # into a new departure and a new departure into an old ending.
    actions=[]
    for i in range(k+1):
        if st>>i&1:actions.append('new')
        if i<k:actions.append('end' if en>>i&1 else 'same')
    a=b=h=0
    for tok in reversed(actions):
        if tok=='end':b|=1<<h
        else:
            if tok=='new':a|=1<<h
            h+=1
    assert h==k
    return a,b

def event_gaps(k,word):
    seq=[(None,None,True)]*k
    for v,(e,s) in enumerate(word):
        groups=[[]];pending=[]
        for z in seq:
            if z[2]:pending.append(z);groups.append([])
            else:groups[-1].append(z)
        assert len(pending)==k;seq=[]
        for i,g in enumerate(groups):
            seq.extend(g)
            if s>>i&1:assert not g;seq.append((v,None,True))
            if i<k:
                seq.append((pending[i][0],v,False) if e>>i&1 else pending[i])
    gaps={};r=0
    for u,v,p in seq:
        if p:r+=1
        elif u is not None:gaps[u,v]=r
    assert r==k
    return gaps

def verify(data):
    k=data['k'];prefix,mirror=data['forbidden'];assert prefix==data['prefix']
    assert [list(reflect(k,*s)) for s in prefix[::-1]]==mirror
    assert [list(reflect(k,*s)) for s in mirror[::-1]]==prefix
    S=data['sites'];assert S==sorted(set(S)) and len(S)==7
    given=decode(k,prefix);gaps=event_gaps(k,prefix);required=[set(),set()];observed={}
    for u,v,low in data['marked']:
        l=S[u],S[v];z={i for i,x in enumerate(S) if x in given[l]}
        assert len(set(low))==len(low) and set(low)-{7}==z
        bit=int(7 in low);required[bit].add(gaps[l]);observed[u,v]=z|({7} if bit else set())
    assert len(required[1])==1
    large=next(iter(required[1]))
    assert large>sum(required[0])
    print(f'Future labels at gap {large} outnumber the union of required absent gaps {sorted(required[0])}: '
          f'{large} > {sum(required[0])}')
    r={'name':'short A (and reflected B)','n':8,'minor':list(range(8)),'word':prefix,
       'chords':data['marked'],'gp':data['gp']}
    orientation_obstruction(k,r,observed)

if __name__=='__main__':
    verify(json.loads(Path(__file__).with_name('rank10_short_words.json').read_text()))
