"""Python interface to the exact two-level slope sort used for coordinate discovery."""
from ctypes import CDLL,c_char_p,c_int,POINTER
from pathlib import Path
import os
from itertools import accumulate
from functools import lru_cache
@lru_cache
def library():
    path=Path(os.environ.get('LEVEL_SCAN_SO','/tmp/sixhour_level_scan.so'))
    dll=CDLL(str(path));dll.scan_levels.argtypes=[c_int,c_int,POINTER(c_char_p),POINTER(c_char_p),POINTER(c_int)];dll.scan_levels.restype=c_int;return dll

def levels(x,b,k):
    n=len(x);assert len(b)==n and all(l<r for l,r in zip(x,x[1:]));arr=c_char_p*n
    # A generic rank-r sweep increases the sum of marked indices by r(n-r).
    # Each exchange increases it by at least one. Strict exchanges of a
    # degenerate drawing survive a generic perturbation, so this also bounds
    # both output lists here without allocating a quadratic-size buffer.
    capacity=min(n*(n-1)//2*(k+3), max(0,k*(n-k))*(k+2)+max(0,(k+1)*(n-k-1))*(k+3))
    buf=(c_int*max(1,capacity))();used=library().scan_levels(n,k,arr(*(str(z).encode()for z in x)),arr(*(str(z).encode()for z in b)),buf)
    ans=[[],[]];pos=0
    while pos<used:
        i,j,d=buf[pos:pos+3];pos+=3;below=sorted(buf[pos:pos+d]);pos+=d;ans[d-k+1].append((i,j,below))
    return ans
