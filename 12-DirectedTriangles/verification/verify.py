"""Independent finite checks for DirectedTriangles.pdf. No external dependencies."""
from tuza import *
from collections import Counter
from pathlib import Path
from math import comb


def output(name,obj):
    p=Path(__file__).with_name(name)
    txt=json.dumps(obj,indent=2)
    if p.exists():
        assert json.loads(p.read_text(encoding='utf8'))==json.loads(txt)
    else:
        p.write_text(txt+'\n',encoding='utf8')


def odd(E,n,complement=False,minimum=5):
    """Direct induced path extension, independent of the labeled ring algorithm."""
    A=[set() for i in range(n)]
    for i,j in combinations(range(n),2):
        if ((i,j) in E) != complement:
            A[i].add(j)
            A[j].add(i)
    def go(path):
        v=path[-1]
        for x in A[v]-set(path):
            if x<path[0] or A[x].intersection(path[1:-1]):
                continue
            if len(path)>=2 and x in A[path[0]]:
                if len(path)+1>=minimum and len(path)%2==0:
                    return path+[x]
            else:
                found=go(path+[x])
                if found:
                    return found
    for s in range(n):
        q=go([s])
        if q:
            return q


def brute_triangles(n,A,k):
    # Build all selections of one direction on each pair of a triple.
    result=set()
    for U in combinations(range(n),3):
        for t in product(*[[(x,y),(y,x)] for x,y in combinations(U,2)]):
            if set(t)<=A:
                cyclic=len({x for x,y in t})==3
                if cyclic==(k=='C'):
                    result.add(frozenset(t))
    return result


def all_four():
    arcs=list(permutations(range(4),2))
    tall=Counter()
    for mask in range(1<<len(arcs)):
        A={x for j,x in enumerate(arcs) if mask>>j&1}
        for k in 'CT':
            Q,E=forward(4,A,k)
            assert set(Q)==brute_triangles(4,A,k) and len(Q)==len(set(Q))
            assert not odd(E,len(Q),True,7)
            cert=obstruction(4,A,k)
            h=odd(E,len(Q))
            assert bool(cert)==bool(h)
            if cert:
                assert valid_ring(4,A,k,cert)
            tall[k,'imperfect' if h else 'perfect']+=1
    print('All 4096 labeled digraphs on four vertices',dict(tall),flush=True)


def antihole_prefixes():
    # Four supports arise from a four-element set. Exhaust all strictly induced
    # paths in the complement with prescribed first transitive triangle 012.
    A=set(permutations(range(4),2))
    Q,E=forward(4,A,'T')
    idx=Q.index(frozenset([(0,1),(0,2),(1,2)]))
    X=[{j for j in range(len(Q)) if not (t&Q[j])} for t in Q]
    count=Counter()
    def search(ls):
        for y in X[ls[-1]]-set(ls):
            if X[y].intersection(ls[1:-1]):
                continue
            if len(ls)>1 and ls[0] in X[y]:
                count[len(ls)+1]+=1
                continue
            search(ls+[y])
    search([idx])
    print('Antiholes on four supports, oriented listings from 012:',dict(sorted(count.items())),flush=True)
    assert count[8]>0 and all(i<=8 and (i%2==0 or i<=5) for i in count)
    alt=['012','130','023','301','123','302','013','230']
    Z=[frozenset(sides(*map(int,s),'T')) for s in alt]
    for i,j in combinations(range(8),2):
        assert bool(Z[i]&Z[j]) == (j-i not in (1,7))


def examples():
    for k in 'TC':
        A=( [(5,i) for i in range(5)]+[(i,(i+1)%5) for i in range(5)]
           if k=='T' else [(i,(i+j)%5) for i in range(5) for j in [1,3]] )
        n=6 if k=='T' else 5
        data={'kind':k,'n':n,'arcs':sorted(A)}
        Q,E=forward(**data)
        w=obstruction(**data)
        assert w and len(Q)==5 and len(E)==5 and valid_ring(n,A,k,w)
        output('input_'+k+'.json',dict(mode='perfect',**data))
        output('witness_'+k+'.json',w)
        target={'n':5,'edges':[(i,(i+1)%5) for i in range(5)],'kind':k,'oriented':True}
        z=realize(**target)
        assert z and verify_root(5,undir(5,target['edges'])[0],z,True)
        output('target_'+k+'.json',dict(mode='realize',**target))
        output('root_'+k+'.json',z)
    print('Two oriented five-hole witnesses and reconstructed roots checked.',flush=True)


def all_targets(nmax=5):
    for n in range(1,nmax+1):
        edge_list=list(combinations(range(n),2))
        actions=list(permutations(range(n)))
        seen=set()
        ans=Counter()
        num=0
        for mask in range(1<<len(edge_list)):
            F=frozenset(e for j,e in enumerate(edge_list) if mask>>j&1)
            if F in seen:
                continue
            num+=1
            seen.update(frozenset(sorted_pair(p[x],p[y]) for x,y in F) for p in actions)
            for k in 'CT':
                dig=realize(n,F,k,False)
                ori=realize(n,F,k,True)
                assert not ori or dig
                for r,flag in [(dig,False),(ori,True)]:
                    if r:
                        assert verify_root(n,F,r,flag)
                        ans[k,'oriented' if flag else 'digraph']+=1
        print('Target order',n,'nonisomorphic graphs',num,'accepted',dict(ans),flush=True)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    examples()
    antihole_prefixes()
    all_four()
    all_targets()
    print('PASS')

