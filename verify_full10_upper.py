"""Check every length-35 tight cycle and its actual nine-site Grassmann-Pluecker contradiction."""
from pathlib import Path
from itertools import combinations
from collections import defaultdict,Counter
import json

def parity(t):return (-1)**sum(x>y for i,x in enumerate(t)for y in t[i+1:])
def local(k,word):
    events=[[None,None,True]for _ in range(k)]
    for site,(end,start)in enumerate(word):
        gaps=[[]];pending=[]
        for ev in events:
            if ev[2]:pending.append(ev);gaps.append([])
            else:gaps[-1].append(ev)
        assert len(pending)==k;events=[]
        for i,old in enumerate(gaps):
            events.extend(old)
            if start>>i&1:
                assert not old;events.append([site,None,True])
            if i<k:
                ev=pending[i];events.append([ev[0],site,False]if end>>i&1 else ev)
    active=set();marked=[]
    for a,b,_ in events:
        if a is not None:
            assert a in active
            if b is not None:marked.append((a,b,active-{a}))
            active.remove(a)
        if b is not None:assert b not in active;active.add(b)
    assert not active
    return marked

def cycles(graph,anchor):
    adj=defaultdict(list);V=set()
    for a,b,end,start in graph['edges']:
        adj[a].append((b,(end,start)));V.update([a,b])
    assert len(V)==60 and len(graph['edges'])==70
    # All tight circuits pass through the anchor.
    def acyclic(u):
        if u==anchor or u in done:return
        assert u not in stack;stack.add(u)
        for v,_ in adj[u]:acyclic(v)
        stack.remove(u);done.add(u)
    done=set();stack=set()
    for v in V:acyclic(v)
    paths=[]
    def walk(u,pre):
        if len(pre)==35:
            if u==anchor:paths.append(tuple(pre))
            return
        for v,st in adj[u]:walk(v,pre+[st])
    walk(anchor,[]);assert len(paths)==len(set(paths))==24
    return set(paths)

def force(n,word):
    direct=local(10,word*8)
    def period(lo):
        return {(a-lo,b-lo):tuple(sorted(t-lo for t in B))for a,b,B in direct if lo<=a<lo+n}
    E=period(3*n);assert E==period(4*n) and len(E)==111
    known={}
    def add(a,b,c,q):
        t=a,b,c;u=tuple(sorted(t));v=parity(t)*q;assert len(set(t))==3
        if u in known:assert known[u]==v;return False
        known[u]=v;return True
    def sign(a,b,c):
        t=a,b,c;return parity(t)*known.get(tuple(sorted(t)),0)
    for (i,j),B in E.items():
        lo={t%n for t in B};a=i%n;b=j%n;assert len(lo)==9 and a not in lo and b not in lo
        for x in range(n):
            if x not in(a,b):add(a,b,x,-1 if x in lo else 1)
    refs={}
    for o in range(n):
        for r in range(n):
            if r!=o and all(sign(o,r,t)for t in range(n)if t not in(o,r)):refs[o]=r;break
    assert len(refs)==n
    while True:
        changed=False
        for o,r in refs.items():
            I=[t for t in range(n)if t not in(o,r)];re={t:sign(o,r,t)for t in I};forward={t:0 for t in I}
            for a,b in combinations(I,2):
                z=sign(o,a,b)*re[a]*re[b]
                if z==1:forward[a]|=1<<b
                elif z==-1:forward[b]|=1<<a
            for x in I:
                for a in I:
                    if forward[a]>>x&1:forward[a]|=forward[x]
            assert all(not(forward[a]>>a&1)for a in I)
            for a in I:
                for b in I:
                    if forward[a]>>b&1:changed|=add(o,a,b,re[a]*re[b])
        if not changed:break
    return sign,len(known)

def verify():
    data=json.loads(Path(__file__).with_name('full10_upper35.json').read_text());cases={tuple(map(tuple,w)):(v,c)for w,v,c in data['cases']};allw=cycles(data['graph'],data['anchor']);assert set(cases)==allw
    for ix,(word,(sites,ch))in enumerate(cases.items()):
        assert sum(x.bit_count()for x,y in word)==111
        sg,num=force(35,list(word));assert len(sites)==len(set(sites))==9 and all(0<=t<35 for t in sites)
        powers=Counter();rows=data['gp'][str(ch)]
        for a,b,c,d,e,big,small,weight in rows:
            u,v,w,x,y=(sites[i]for i in (a,b,c,d,e));terms=[((u,v,w),(u,x,y),1),((u,v,x),(u,w,y),-1),((u,v,y),(u,w,x),1)]
            signs=[sg(*r)*sg(*s)*f for r,s,f in terms]
            assert 0 not in signs and signs.count(signs[big])==1 and big!=small and weight>0
            for i,m in ((big,weight),(small,-weight)):
                for triple in terms[i][:2]:powers[tuple(sorted(triple))]+=m
        assert powers and all(z==0 for z in powers.values())
        print(f'Motif {ix+1}: {num} forced original-site brackets; {len(rows)} positive comparisons cancel.')
    print('No straight 35-site configuration realizes 111 ten-sets.')
if __name__=='__main__':verify()
