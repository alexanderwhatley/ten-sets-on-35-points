"""Check every chord of the explicit 92-point configuration using exact integers."""
import json
from pathlib import Path

def main():
    data=json.loads(Path(__file__).with_name('finite_92.json').read_text());points=data['points'];assert len(points)==92 and data['rank']==11;assert all(a[0]<b[0]for a,b in zip(points,points[1:]));rich=0
    for i,(x,y)in enumerate(points):
        for j in range(i+1,len(points)):
            X,Y=points[j];det=[(X-x)*(b-y)-(Y-y)*(a-x)for h,(a,b)in enumerate(points)if h not in (i,j)]
            if min(map(abs,det))>0 and sum(z<0 for z in det)==10:rich+=1
    assert rich==279==data['count'];print('92 integer points, 4186 pairs checked, exactly 279 strict rank-eleven switches.')
if __name__=='__main__':main()
