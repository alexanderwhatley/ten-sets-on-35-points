"""Check the small geometric cases outside the published 3-set construction."""
from pathlib import Path
import json

def count(points,k):
    result=0
    for i,(xi,yi) in enumerate(points):
        for j,(xj,yj) in enumerate(points[:i]):
            det=[(xj-xi)*(y-yi)-(yj-yi)*(x-xi) for t,(x,y) in enumerate(points) if t not in (i,j)]
            if all(det): result+=sum(d<0 for d in det)==k-1; result+=sum(d>0 for d in det)==k-1
    return result

if __name__=='__main__':
    table=json.loads(Path(__file__).with_name('small3_points.json').read_text());
    for key,points in table.items():
        n=int(key);assert len(points)==n
        e=count(points,3);assert e==11*n//6;print(n,e)
