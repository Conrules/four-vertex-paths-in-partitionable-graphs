"""Check stored graph6 archive against the complete degree census and the C audit."""
from pathlib import Path
from itertools import combinations_with_replacement
from collections import Counter
import gzip,subprocess,argparse
from audit import graphic_by_reduction

def main():
    p=argparse.ArgumentParser()
    p.add_argument('--checker',type=Path,help='path of compiled check_degree program')
    args=p.parse_args()
    data=gzip.decompress((Path(__file__).resolve().parent/'degree13.g6.gz').read_bytes())
    it=iter(data.splitlines())
    hist=Counter()
    for n in range(3,14):
        for a in combinations_with_replacement(range(2,n),n):
            if not graphic_by_reduction(a):continue
            s=next(it)
            assert s[0]-63==n and len(s)==1+(n*(n-1)//2+5)//6
            d=[0]*n
            k=0
            for j in range(n):
                for i in range(j):
                    if (s[1+k//6]-63)&(32>>(k%6)):
                        d[i]+=1
                        d[j]+=1
                    k+=1
            assert tuple(sorted(d))==a
            hist[n]+=1
    assert next(it,None) is None
    print('decoded and matched all',sum(hist.values()),'degree lists')
    print('by order',dict(hist))
    if args.checker is not None:
        subprocess.run([str(args.checker.resolve())],input=data,check=True)
if __name__=='__main__':
    main()
