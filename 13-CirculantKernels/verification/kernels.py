"""Kernels in directed circulants. Python 3.10+, standard library only.
A vertex outside the kernel needs an outgoing arc to the kernel.
The integer in bit position i represents vertex i (or position i+1 of a window).
"""
from collections import Counter, defaultdict
from functools import lru_cache
from math import gcd, lcm, comb
import json, sys


def valid(n,S,K,deleted=None,missing=None):
    """Direct verification. deleted is a pair of vertices, missing a vertex."""
    K=set(K)
    if missing in K or not all(0<=x<n for x in K):
        return False
    for x in range(n):
        if x==missing: continue
        out=[(x+s)%n for s in S]
        hits=any(y in K and (x,y)!=deleted for y in out)
        if (x in K)==hits: return False
    return True


def two(n,i,j,witnesses=True):
    """Fully classified two-jump case. Works also without connectivity."""
    assert 0<i<n and 0<j<n and i!=j
    g=gcd(n,i,j)
    d=gcd(n//g,(i+j)//g)
    # A cycle of order d has circular gaps 2 or 3.
    count=sum(d*comb(b,d-2*b)//b for b in range((d+2)//3,d//2+1))**g
    data={'components':g,'quotient':d,'count':count}
    if count or g>1:
        return data
    t=(i+j)%n
    inv=pow(t,-1,n)
    a,c=sorted([i*inv%n,j*inv%n])
    assert 2<=a<=n//2 and c==n+1-a
    data.update(small_step=a,large_step=c,multiplier=inv,
                effective_jump=c*t%n if n<=3*a-1 else None,
                vertex_deletion_works=n<=3*a-2)
    if witnesses:
        if n<=3*a-1:
            K=sorted((-k*t)%n for k in range(a))
            assert valid(n,[i,j],K,(0,c*t%n))
            data['arc_kernel']=K
        if n<=3*a-2:
            K=sorted(k*t%n for k in range(1,a))
            assert valid(n,[i,j],K,missing=0)
            data['vertex_kernel']=K
    return data


def parameters(s):
    """Yield h, B, A, p, q, P, modulus for C_n(1,s,s+1)."""
    assert s>=2
    for h in range((s-1)//3+1):
        p,q=2*h+1,h+1
        for B in range(s%2,q+1,2):
            A=(s+B)//2
            if A<p: continue
            P=2*s*q+B
            assert P==4*A*q-p*B
            m=P//(gcd(p,A)*gcd(q,B))
            yield h,B,A,p,q,P,m


def three_count(n,s):
    """Number of labeled kernels, with rotations counted as distinct if different."""
    assert n>s+1
    ans=0
    for h,B,A,p,q,P,m in parameters(s):
        if n%m: continue
        assert n*p*q%P==0
        b=n*p*q//P
        d,e=gcd(p,b),gcd(q,b)
        assert A*d%p==0 and B*e%q==0
        ways=comb(A*d//p-1,d-1)*comb(e,B*e//q)
        assert n*ways%b==0
        ans+=n*ways//b
    return ans


def three_root(n,s):
    """Direct block construction for any successful parameter choice."""
    assert n>s+1
    for h,B,A,p,q,P,m in parameters(s):
        if n%m: continue
        b=n*p*q//P
        d,e=gcd(p,b),gcd(q,b)
        lengths=[1]*(d-1)+[A*d//p-d+1]
        delta=[1]*(B*e//q)+[0]*(e-B*e//q)
        K=[]
        x=0
        for j in range(b):
            z=lengths[j%d]
            K.extend(range(x,x+2*z,2))
            x+=2*z+2*lengths[(j-h)%d]-delta[j%e]
        assert x==n and valid(n,[1,s,s+1],K)
        return K
    return None


def ren_yang(s,k):
    """Conjecture 2.1. Return one period of the tile construction."""
    assert s>=3 and s%2 and k%2==0 and 2<=k<=2*((s+1)//4)
    m=s*k+1
    inv=pow(-k,-1,m)
    x=0
    K=[]
    for i in range((s+1)//2):
        K.extend((x+j)*inv%m for j in range(0,k,2))
        x+=2*k-(i<k-1)
    assert x==m and valid(m,[1,s,s+1],K)
    return sorted(K)


def independent_masks(r,H):
    """All length-r windows without a pair at a distance in H."""
    def build(i,y,forbidden):
        if i==r:
            yield y
            return
        yield from build(i+1,y,forbidden)
        if not (forbidden>>i)&1:
            yield from build(i+1,y|(1<<i),forbidden|(D<<i))
    D=sum(1<<d for d in H)
    yield from build(0,0,0)


def automaton(S):
    S=tuple(sorted(set(S)))
    r=max(S)
    mask=sum(1<<(j-1) for j in S)
    cap=(1<<r)-1
    def step(y):
        return ((y<<1)&cap)+int(not y&mask)
    def perturb(y):
        return ((y<<1)&cap)|1
    return r,mask,step,perturb


@lru_cache(maxsize=20)
def three_tables(s):
    """Pure residue tables. Key (residue, period), value [multiplicity, sample Y].
    No ambient order n occurs in the construction.
    """
    assert s>=2
    r,mask,step,perturb=automaton((1,s,s+1))
    W=set(independent_masks(r,[1,s]))
    index={}
    cycles=[]
    for y in sorted(W):
        if y in index: continue
        z=y
        orb=[]
        while z not in index:
            assert z in W
            index[z]=(len(cycles),len(orb))
            orb.append(z)
            z=step(z)
        assert z==y
        cycles.append(len(orb))
    data={1:{},s:{},s+1:{}}
    for y in sorted(W):
        d=y&mask
        if not d or d&(d-1): continue
        j=d.bit_length()
        z=perturb(y)
        for _ in range(r-1): z=step(z)
        c,a=index[y]
        e,b=index[z]
        if c!=e: continue
        L=cycles[c]
        key=((r+a-b)%L,L)
        data[j].setdefault(key,[0,y])[0]+=1
    return sorted(cycles),data


def three_test(n,s,build=True):
    """Arc-deletion criterion. Only construct and check witnesses on request."""
    assert n>s+1
    cycles,data=three_tables(s)
    k=sum(t for t in cycles if n%t==0)
    assert k==three_count(n,s)
    out={'kernels':k,'locally_arc_minimal':False}
    if k:
        if build: out['kernel']=three_root(n,s)
        return out
    counts={}
    examples={}
    for j,row in data.items():
        active=[(v,y) for (a,t),(v,y) in row.items() if n%t==a]
        counts[j]=sum(v for v,y in active)
        if active and build:
            _,y=active[0]
            K=restore(n,[1,s,s+1],j,y)
            examples[j]=K
    out.update(locally_arc_minimal=all(counts.values()),counts=counts)
    if build: out['after_deletion']=examples
    return out


def restore(n,S,j,y):
    """Recover the arc-deletion kernel represented by a window y."""
    r,mask,step,perturb=automaton(S)
    assert n>r and y&mask==1<<(j-1)
    x=perturb(y)
    K=[]
    for t in range(n):
        if x&1: K.append((-t)%n)
        if t<n-1: x=step(x)
    assert x==y and valid(n,S,K,(0,j))
    return sorted(K)

def general_tables(S):
    """All finite jump sets. Each record is (start,period,window).
    n=start+q*period, q>=0. A zero period stands for one isolated order.
    This transparent reference implementation favors simplicity over speed.
    """
    S=sorted(set(S))
    assert S and min(S)>0
    r,mask,step,perturb=automaton(S)
    used=set()
    periods=[]
    table={s:[] for s in S}
    for y in independent_masks(r,S[:-1]):
        if y not in used:
            seen={}
            x=y
            while x not in used:
                seen[x]=len(seen)
                used.add(x)
                x=step(x)
            if x in seen: periods.append(len(seen)-seen[x])
        b=y&mask
        if not b or b&(b-1): continue
        j=b.bit_length()
        z=perturb(y)
        for i in range(r-1): z=step(z)
        seen={}
        while z not in seen:
            seen[z]=len(seen)
            z=step(z)
        if y not in seen: continue
        m=seen[y]
        period=0 if m<seen[z] else len(seen)-seen[z]
        if not m:
            if not period: continue
            m=period
        table[j].append((r+m,period,y))
    return sorted(periods),table


def general_test(n,S,tables=None,build=False):
    assert n>max(S)
    if tables is None: tables=general_tables(S)
    cycles,data=tables
    k=sum(t for t in cycles if n%t==0)
    out={'kernels':k,'locally_arc_minimal':False}
    if k: return out
    active={j:[y for a,t,y in row if a==n or (t and n>a and (n-a)%t==0)]
            for j,row in data.items()}
    out.update(locally_arc_minimal=all(active.values()),
               counts={j:len(ys) for j,ys in active.items()})
    if build:
        out['after_deletion']={j:restore(n,S,j,ys[0]) for j,ys in active.items() if ys}
    return out


def crt_pair(a,t,b,u):
    d=gcd(t,u)
    if (a-b)%d: return None
    v=lcm(t,u)
    x=a+t*((b-a)//d*pow(t//d,-1,u//d))
    return x%v,v


def counterexample_families(s):
    """Return progressions to include, and divisibility exclusions.
    For all n>s+1 this is an exact classification. Each retained progression
    contains infinitely many allowed terms, by elementary congruences.
    """
    cycles,D=three_tables(s)
    skip=sorted({m for *_,m in parameters(s)})
    skip=[t for t in skip if not any(t%u==0 for u in skip if u<t)]
    classes={(0,1)}
    for row in D.values():
        new=set()
        for a,t in classes:
            for b,u in row:
                v=crt_pair(a,t,b,u)
                if v and not any(v[0]%m==0 and v[1]%m==0 for m in skip):
                    new.add(v)
        classes=new
    keep=[]
    for a,t in sorted(classes,key=lambda z:(z[1],z[0])):
        if not any(t%u==0 and a%u==b for b,u in keep):
            keep.append((a,t))
    return keep,skip


def format_table(s):
    periods,D=three_tables(s)
    ap,skip=counterexample_families(s)
    return {'s':s,'cycle_length_counts':dict(sorted(Counter(periods).items())),
            'rows':{j:[{'residue':a,'period':t,'multiplicity':v,'sample':y}
                       for (a,t),(v,y) in sorted(row.items(),key=lambda x:x[0][::-1])]
                    for j,row in D.items()},
            'include_n_mod_t':ap,'exclude_divisors':skip}


def main(args):
    if not args:
        raise SystemExit('Examples: two 11 4 8 | three 194 7 | tables 7 | general 43 1 7 8 | count 10000 14 | tile 11 6')
    cmd=args[0]
    v=list(map(int,args[1:]))
    if cmd=='two': result=two(*v)
    elif cmd=='three': result=three_test(*v)
    elif cmd=='general': result=general_test(v[0],v[1:],build=True)
    elif cmd=='tables': result=format_table(*v)
    elif cmd=='count': result=three_count(*v)
    elif cmd=='tile': result=ren_yang(*v)
    else: raise SystemExit('unknown command')
    print(json.dumps(result,indent=2))


if __name__=='__main__':
    main(sys.argv[1:])

