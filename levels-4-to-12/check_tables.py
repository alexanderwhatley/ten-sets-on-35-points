"""Compare the printed formulas with exact finite integer recurrences."""
from pathlib import Path

def finite_formula(k,n):
    if n==k:
        return 0
    if k==4:
        return 21*n//10-6-(n in {8,12})
    if k==5:
        return 7*n//3-8-(n%3==0 or n%18==7)+(n==7)-2*(n==10)
    if k==6:
        return 53*n//21-10-(n in {7,8,13,14,18,23,25,46,67})-2*(n==12)
    if k==7:
        return 19*n//7-13+(n in {11,18,29})-(n in {8,13,15,21})-3*(n==14)
    if k==8:
        baseline=43*n//15-15+(n%15 in {1,2,8,9,10})
        groups={8:{8},4:{16},3:{9},2:{10,15,17},1:{12,14,18,22,23,24,25,31,32,39,40,47,54,55,70}}
    elif k==9:
        baseline=(160*n+39)//53-18
        groups={9:{9},4:{18},3:{10,19},2:{17,20},1:{11,12,14,15,16,21,22,23,25,26,27,28,29,30,31,34,35,36,68,69,70,71,74,122,123,124,176}}
    else:
        raise ValueError(k)
    return baseline-sum(value for value,group in groups.items() if n in group)

def compare(output):
    rows={}
    for line in output.splitlines():
        k,n,value=map(int,line.split())
        assert (k,n) not in rows
        rows[k,n]=value
    num=0
    for k,period in zip(range(4,10),(10,18,21,7,15,53)):
        for n in range(k,226+period):
            assert rows[k,n]==finite_formula(k,n),(k,n,rows[k,n],finite_formula(k,n))
            num+=1
    assert len(rows)==num
    print(f"All {num} computed finite maxima agree with the formulas in Appendix A.",flush=True)

def high_tables(folder):
    def read(name):
        lines=(folder/name).read_text().splitlines()
        values={}
        for line in lines:
            tokens=line.split()
            if len(tokens)==2 and all(s.isdecimal() for s in tokens):
                n,v=map(int,tokens);values[n]=v
        return values,lines
    a,A=read('finite10_short_final.log')
    b,B=read('physical_10.log')
    c,C=read('finite11_ringel_final.log')
    d,D=read('physical_11.log')
    assert a[85]==248 and b[85]==249 and c[92]==279 and d[92]==280
    assert all(a[n]==b[n] for n in (86,87,88))
    assert "exact-full-vector-shift 233 330 307" in A
    assert "exact-full-vector-shift 272 289 56" in C
    allowed={5,6,12,18,30,35,42,48,60,72,90}
    for n in range(201,331):
        assert a[n]==307*n//97-20+(n%97 in allowed)
    print('Finite one-sided comparisons at 85 and 92 and the eventual level-ten upper formula match the recorded value layers.',flush=True)
