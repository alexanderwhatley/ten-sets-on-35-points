"""Check the cyclic rank-ten pseudoline lower certificates, using only integers."""
from pathlib import Path
import json

def verify(file):
    d=json.loads(Path(file).read_text());n=d['size'];k=d['rank'];q=d['active'];h=d['half'];sigma=d['order'];assert k==10 and sorted(sigma)==list(range(n))
    assert len(q)*35==111*n and 0<h<len(q)
    pos={x:j for j,x in enumerate(sigma)}
    A=[]
    for S in q:
        assert len(S)==len(set(S))==k and all(0 <= x < n for x in S)
        A.append(sum(1<<pos[x]for x in S))
    assert len(set(A))==len(A)
    whole=(1<<n)-1
    chambers=A[:h+1]+[whole^S for S in A[h:]+A[:1]]
    def precedes(u,v):
        return not u or not v or u.bit_length()<=(v&-v).bit_length()-1
    for i,B in enumerate(chambers):
        for C in chambers[i+1:]:
            u=B&~C;v=C&~B
            assert precedes(u,v)or precedes(v,u)
    print(f'{n} labels, {len(set(chambers))} compatible half-turn chambers, {len(A)} different full-turn {k}-sets.')
if __name__ == "__main__":
    verify(Path(__file__).with_name("full10_pseudo35.json"))
