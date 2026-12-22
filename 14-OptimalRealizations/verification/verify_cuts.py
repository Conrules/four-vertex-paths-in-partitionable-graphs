"""Cross-check cut-sequence recognition against an independent graph census."""
import optimal
from itertools import combinations_with_replacement
from collections import Counter
from pathlib import Path
from functools import lru_cache

def recover(g):
    # Independent recursive partition refinement using all edge cuts.
    n=len(g)
    masks=[sum(1<<v for v in q) for q in g]
    deg=list(map(len,g))
    full=(1<<n)-1
    layers=[[] for i in g]
    b=[0]*(1<<(n-1))
    for s in range(1,1<<(n-1)):
        t=s&(s-1)
        i=(s-t).bit_length()-1
        b[s]=b[t]+deg[i]-2*(masks[i]&t).bit_count()
        if b[s]<n:layers[b[s]].append(s)
    parts=[full]
    ans=[]
    for w,arr in enumerate(layers):
        for s in arr:
            for j in range(len(parts)):
                a=s&parts[j]
                if a and a!=parts[j]:
                    parts[j]^=a
                    parts.append(a)
                    ans.append(w)
            if len(parts)==n:return tuple(ans)
    raise AssertionError

def main():
    records=(Path(__file__).resolve().parent/'actual.txt').read_text().splitlines()
    oracle={tuple(map(int,r.split())) for r in records}
    assert len(oracle)==len(records)
    optimal._build=lru_cache(maxsize=20000)(optimal._build)
    total=yes=0
    print('n   tested  actual  odd-core  cut-lists-outside-shift')
    for n in range(2,11):
        count=good=odd=viol=0
        for c in combinations_with_replacement(range(1,n),n-1):
            count+=1
            g=optimal.from_cuts(c)
            assert (g is not None)==(c in oracle),(c,g)
            if g is None:continue
            good+=1
            assert recover(g)==c,(c,g)
            odd+=sum(x for x in c[:-1] if x>1)%2
            w=list(reversed(c))
            viol+=any(sum(w[:k])>k*k+sum(min(k,x-1) for x in w[k:]) for k in range(1,n))
        print(f'{n:2d}{count:8d}{good:8d}{odd:10d}{viol:22d}')
        total+=count
        yes+=good
    assert yes==len(records)
    print('total',total,'accepted and verified',yes,'rejected',total-yes)
if __name__=='__main__':
    main()
