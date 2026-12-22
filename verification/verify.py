"""Reproduce the small example, verify the general construction and audit cycle powers.
Standard Python 3.10+.  The five-vertex check uses sorted degree sequences.
"""
from itertools import combinations
from collections import Counter
from math import prod
import json
from pathlib import Path

def e(x,y):
    return (x,y) if x < y else (y,x)


def build(a,b,small=False):
    assert 3 <= a <= b
    n=a*b+1
    path = (0,3,8,5) if small else (0,a,n-a+2,2)
    E=set()
    for i,j in combinations(range(n),2):
        d=j-i
        if min(d,n-d)<a:
            continue
        if d%a in (0,1) or (d%a>1 and
                ((i,j)==(3,8) if small else (i in path[1:3] or j in path[1:3]))):
            E.add((i,j))
    return E,path


def parts(a,b,E):
    n=a*b+1
    report=[]
    for v in range(n):
        L=[(v+j)%n for j in range(1,n)]
        cliques=[L[j::a] for j in range(a)]
        stable=[L[j:j+a] for j in range(0,n-1,a)]
        for group,mode,size in [(cliques,True,b),(stable,False,a)]:
            assert sorted(sum(group,[])) == sorted(set(range(n))-{v})
            for U in group:
                assert len(U)==size
                assert all((e(x,y) in E)==mode for x,y in combinations(U,2))
        report.append(dict(removed=v,cliques=cliques,stable=stable))
    return report


def degseq(E,S):
    return tuple(sorted(sum(e(x,y) in E for y in S if x!=y) for x in S))


def label(E,S):
    # On five vertices, [1,1,2,2,2] also occurs for a disjoint edge plus
    # a triangle. Here the induced P4 already has four connected vertices.
    seq=degseq(E,S)
    return {(1,1,2,2,2):'P5',(2,2,2,3,3):'co-P5',(2,2,2,2,2):'C5'}.get(seq,'other')


def check(n,E,P):
    assert len(set(P))==4
    assert all((e(P[i],P[j]) in E)==(j==i+1) for i,j in combinations(range(4),2))
    patterns={}
    for x in sorted(set(range(n))-set(P)):
        mask=''.join(str(int(e(x,y) in E)) for y in P)
        kind=label(E,P+(x,))
        assert kind=='other', (P,x,mask,kind)
        patterns[x]=mask
    return patterns


def audit_small():
    E,P=build(3,3,True)
    D=parts(3,3,E)
    patt=check(10,E,P)
    assert set(patt.values())=={'0011','1100','1010','0101'}
    print('order 10:',len(E),'edges, path',P, 'outside',patt)
    assert all(sum(1 for U in combinations(range(10),4) if
                   all((e(x,y) in E)==mode for x,y in combinations(U,2)))==0
               for mode in (False,True))
    data={'n':10,'edges':sorted(E),'path':P,'outside':patt,'deletions':D}
    filename=Path(__file__).with_name('ten_vertices.json')
    result=json.dumps(data,indent=2)
    if filename.exists():
        assert json.loads(filename.read_text(encoding='utf8'))==json.loads(result)
    else:
        filename.write_text(result+'\n',encoding='utf8')
    print('All ten pairs of deletion partitions verified.')


def audit_general():
    num=0
    for a in range(3,11):
        for b in range(a,14):
            E,P=build(a,b)
            n=a*b+1
            check(n,E,P)
            parts(a,b,E)
            num+=1
    print('General construction:',num,'parameter pairs, all deletions, a<=10, b<=13')


def power(a,b):
    n=a*b+1
    k=b-1
    adj=[{(x+i)%n for i in range(-k,k+1) if i} for x in range(n)]
    E={e(x,y) for x in range(n) for y in adj[x]}
    # Enumerate all oriented induced paths starting at 0, using translation invariance.
    hist=Counter()
    paths=0
    for u in adj[0]:
        for v in adj[u]-adj[0]-{0}:
            for w in adj[v]-adj[0]-adj[u]-{0,u}:
                P=(0,u,v,w)
                paths+=1
                masks=Counter(''.join(str(int(x in adj[y])) for y in P)
                              for x in set(range(n))-set(P))
                ext=sum(masks[s] for s in ['1000','0001','1011','1101'])
                if ext==0:
                    test=Counter(label(E,P+(x,)) for x in set(range(n))-set(P))
                    assert test['P5']==test['co-P5']==0 and test['C5']==masks['1001']
                    gaps=tuple((P[(i+1)%4]-P[i])%n for i in range(4))
                    if gaps[0]>k:
                        gaps=tuple(n-d for d in gaps)
                    x=gaps[0]
                    assert a==3 and 3<=x<=k and gaps==(x,k+3-x,x,2*k+1-x)
                    assert test['C5']==x
                    hist[x]+=1
    expected=Counter({x:2 for x in range(3,k+1)}) if a==3 else Counter()
    assert hist==expected, (a,b,hist,expected)
    return paths,sum(hist.values())*n//2


def audit_powers():
    total=bad=count=0
    for a in range(3,9):
        for b in range(2,13):
            p,q=power(a,b)
            total+=p
            bad+=q
            count+=1
    print('Cycle powers:',count,'parameter pairs, oriented paths anchored at 0:',total)
    print('Nonextendible induced paths (all translates, reversal identified):',bad)


if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Do not use -O')
    audit_small()
    audit_general()
    audit_powers()
    print('PASS')

