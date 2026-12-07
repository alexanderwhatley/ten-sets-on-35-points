"""Check the whole exact integer table and reduce it to its finite formula."""
from pathlib import Path
from math import lcm
ROOT=Path(__file__).resolve().parent
def pseudo(n):
    if n<22:return [0,11,17,21,25,29,32,36,39,41,43][n-11]
    return 89*n//27-23+(n%27==3)-(n%27==17)-5*(n==22)-2*(n in (23,24))-(n in (25,27,30,31,32,33,34,35,38,41,48,51,54,61,78,81,88))
def tail(n):return 56*n//17-23+(n%17 in (3,6,10,13,16))
def main():
    T={};certificate=None
    for line in (ROOT/'finite11_ringel_final.log').read_text().splitlines():
        parts=line.split()
        if len(parts)==2 and parts[0].isdigit():n,v=map(int,parts);T[n]=v
        elif parts and parts[0]=='exact-full-vector-shift':certificate=tuple(map(int,parts[1:]))
    assert set(T)==set(range(22,290))and certificate==(272,289,56)
    for n in range(290,2000):T[n]=T[n-17]+56
    assert max(n for n in range(22,1000)if T[n+17]!=T[n]+56)==203
    assert all(T[n]==tail(n)for n in range(204,1000))
    assert all(T[n]<=pseudo(n)for n in range(22,1500));assert min(n for n in T if T[n]<pseudo(n))==92
    # Across lcm(17,27)=459 sites the pseudoline upper gains one extra switch.
    q=lcm(17,27);assert q==459 and 17*89-27*56==1;assert T[611]==pseudo(611);assert all(T[n]<pseudo(n)for n in range(612,612+q))
    print(' full state shift 272..289 by 56; scalar onset 204; first strict separation 92; last equality of the two finite upper tables 611; strict thereafter.')
    for n in (92,111,138,149,611,612):print(n,T[n],pseudo(n))
if __name__=='__main__':main()
