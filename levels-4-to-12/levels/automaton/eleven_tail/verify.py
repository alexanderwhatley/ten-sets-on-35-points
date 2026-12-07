"""Check the finite-row domination and its all-size scalar consequence."""
from pathlib import Path
from array import array
from ctypes import CDLL,c_void_p,c_size_t
from ctypes.util import find_library
from struct import unpack
import json
root=Path(__file__).resolve().parent;q,p=17,56
zstd=CDLL(find_library("zstd"));zstd.ZSTD_decompress.argtypes=[c_void_p,c_size_t,c_void_p,c_size_t];zstd.ZSTD_decompress.restype=c_size_t
def row(n):
    data=(root/f'n{n}.zst').read_bytes();s,h,nb=unpack('<iQI',data[:16]);assert nb==len(data)-16
    N=4213964;v=array('b',[0])*N;assert zstd.ZSTD_decompress(v.buffer_info()[0],N,data[16:],nb)==N
    return s,v
def pseudoline(n):
    return (89*n//27)-23+int(n%27==3)-int(n%27==17)
def verify():
    n=187;start=136;d=17;end=187;rows=[row(h)for h in (136,153,170,187)]
    raw=json.loads((root/'scores.json').read_text());scores={int(k):v for k,v in raw.items()}
    for f,(s,a) in zip([136,153,170,187],rows):assert s==scores[f]
    for vals in zip(*(v for _,v in rows)):
        v=[x+b for x,(b,_)in zip(vals,rows)]
        assert v[-1]<=max(v[0]+168,v[1]+112,v[2]+56)
    offsets={r:max(q*scores[t]-p*t for t in range(start,end)if t%d==r)for r in range(d)}
    def upper(n):return (p*n+offsets[n%d])//q
    failures=[t for t in range(end,612+459)if upper(t)>=pseudoline(t)];assert failures[-1]==611
    assert all(pseudoline(t+459)-upper(t+459)==pseudoline(t)-upper(t)+1 for t in range(612,612+459))
    print('4,213,964 exact componentwise comparisons; strict rank-eleven gap for all n >= 612')
if __name__=='__main__':verify()
