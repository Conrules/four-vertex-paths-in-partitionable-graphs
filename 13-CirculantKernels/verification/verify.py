"""Independent small cases, tests of all general routines, reproducible tables.
The brute-force verifier uses set neighborhoods and covers. No optional packages.
"""
from kernels import *
from itertools import combinations, product
from pathlib import Path


def brute(n,S,omit_vertex=False):
    """Inspect all subsets. Compute all kernels and all kernels created by a
    particular deletion. Reuse the common absorption check across all jumps.
    """
    W=(1<<n)-1
    if omit_vertex: W-=1
    pre=[sum(1<<((v-j)%n) for j in S) & W for v in range(n)]
    absorbed=[0]*(1<<n)
    ways=Counter()
    after={j:[] for j in S}
    for K in range(1,1<<n):
        if omit_vertex and K&1: continue
        a=K&(-K)
        absorbed[K]=absorbed[K^a]|pre[a.bit_length()-1]
        if K|absorbed[K]!=W: continue
        conflict=K&absorbed[K]
        if not conflict:
            ways[0]+=1
        elif conflict==1 and not omit_vertex:
            links=[j for j in S if K>>j&1]
            if len(links)==1: after[links[0]].append(K)
    return ways[0],{j:len(t) for j,t in after.items()}


def verify_two():
    count=free=vertices=arcs=0
    for n in range(3,17):
        for i,j in combinations(range(1,n),2):
            S=[i,j]
            k,hit=brute(n,S)
            data=two(n,i,j)
            count+=1
            assert k==data['count']
            if k: continue
            free+=1
            z=brute(n,S,True)[0]
            assert z==int(data.get('vertex_deletion_works',False))
            vertices+=z
            for t in S:
                assert hit[t]==int(data.get('effective_jump')==t)
                arcs+=hit[t]
    print('Two jumps: inputs, kernelless, vertex-restorable, arc-restorable',count,free,vertices,arcs)


def verify_general():
    c=v=u=0
    for r in range(1,10):
        for bits in range(1<<(r-1)):
            S=[i+1 for i in range(r-1) if bits>>i&1]+[r]
            tb=general_tables(S)
            c+=1
            for n in range(r+1,13):
                k,hit=brute(n,S)
                d=general_test(n,S,tb,True)
                v+=1
                assert k==d['kernels']
                if not k:
                    u+=1
                    assert hit==d['counts']
                    assert d['locally_arc_minimal']==all(hit.values())
    print('Arbitrary jumps: sets, inputs, kernelless',c,v,u)


def verify_three():
    b=c=f=p=0
    for n in range(4,18):
        for s in range(2,n-1):
            k,hit=brute(n,[1,s,s+1])
            d=three_test(n,s)
            assert d['kernels']==k and (k or d['counts']==hit)
            b+=1
    print('Triple brute checks',b)
    for s in range(2,25):
        P,D=three_tables(s)
        assert all(x<=((s+2)//3)*(2*s+1) for x in P)
        if s<=15: G=general_tables([1,s,s+1])
        if s>=7 and s<=10:
            print('s =',s,'orders',counterexample_families(s))
        # Divisors and random-looking orders, including all n in the first
        # full period for s=7, plus the full common multiple for all s.
        L=lcm(*P)
        tests=set(range(s+2,2*s+90 if s!=7 else 900))
        tests.add((s+2)*L)
        for x in set(P):
            for i in (0,1,2,3,5,7,11):
                tests.add(x*((s+1)//x+1+i))
        for n in tests:
            z=three_count(n,s)
            assert z==sum(x for x in P if n%x==0)
            assert bool(z)==any(n%m==0 for *_,m in parameters(s))
            if z and n<2000:
                assert three_root(n,s)
                c+=1
            if s<=15:
                d=three_test(n,s,False)
                other=general_test(n,[1,s,s+1],G)
                assert other==d
                f+=1
            p+=1
        if s==7:
            assert counterexample_families(s)==([(43,435),(194,435),(299,435)],[3,29])
    print('Three jumps: arithmetic tests, explicit constructions, general crosschecks',p,c,f)
    num=0
    for s in range(3,102,2):
        for k in range(2,2*((s+1)//4)+1,2):
            assert ren_yang(s,k)
            num+=1
    print('Conjecture 2.1 sample periods',num)


def save(name,data):
    p=Path(__file__).with_name(name)
    s=json.dumps(data,indent=2,ensure_ascii=False)+'\n'
    if p.exists():
        assert p.read_text(encoding='utf8')==s
    else:
        p.write_text(s,encoding='utf8')


def explicit():
    D={}
    for n in (43,194,299):
        a=three_test(n,7)
        assert a['locally_arc_minimal']
        print(n,'counts by jump',a['counts'])
        for j,K in a['after_deletion'].items():
            for h in range(n):
                assert valid(n,[1,7,8],[(x+h)%n for x in K],(h,(j+h)%n))
        D[n]=a
    save('s7_witnesses.json',D)
    tables=[format_table(s) for s in range(2,19)]
    for tab in tables:
        s=tab['s']
        for n in range(s+2,1501):
            ok=any(n%t==a for a,t in tab['include_n_mod_t']) and all(n%m for m in tab['exclude_divisors'])
            assert ok==three_test(n,s,False)['locally_arc_minimal']
    save('s2_to_18.json',tables)
    print('Certificates for every translation at orders 43, 194, 299. Tables up to s=18 checked.')


if __name__=='__main__':
    if not __debug__: raise SystemExit('Please run without -O')
    verify_two()
    verify_general()
    verify_three()
    explicit()
    print('PASS')

