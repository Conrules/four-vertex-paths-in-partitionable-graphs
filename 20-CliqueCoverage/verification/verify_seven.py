"""Exhaust the seven-point step for Su's conjecture. Python 3.10+, no packages.
A block of rows is an integer mask. Only the members of T (triples)
are guessed. The possible pairs and quadruples below are upper bounds.
"""
from itertools import combinations, product
from collections import Counter
from math import comb

X=(1<<7)-1
def sets(k):
    return [m for m in range(1,X) if m.bit_count()==k]
pairs=sets(2)
triples=sets(3)

def cyclic(P,T):
    # If P is a 7-cycle, its seven two-edge segments must be precisely T.
    adj=[[] for _ in range(7)]
    for p in P:
        i,j=[v for v in range(7) if p>>v&1]
        adj[i].append(j)
        adj[j].append(i)
    if any(len(l)!=2 for l in adj):return False
    order=[0,adj[0][0]]
    while len(order)<7:
        i,j=order[-2:]
        a,b=adj[j]
        order.append(a if b==i else b)
    if len(set(order))<7 or 0 not in adj[order[-1]]:return False
    return T=={sum(1<<order[(i+j)%7] for j in range(3)) for i in range(7)}

def classify():
    summary=Counter()
    for s in range(1,8):
        for tail in combinations(triples[1:],s-1):
            summary['families']+=1
            T={7,*tail}                    # fix 012 by relabelling
            must=set()
            for a,b in combinations(T,2):
                c=X^(a|b)
                if c.bit_count()==3 and c not in T:break
                if c.bit_count()==2:must.add(c)
            else:
                summary['triple closure']+=1
                # A four-block is complementary to a triple. Its union
                # with any triple meeting it cannot omit just one point.
                D={X^a for a in T if all((a&b).bit_count()!=2 for b in T)}
                # A pair occurs with a disjoint triple. A crossing with
                # a triple leaves three points, necessarily another triple.
                P={p for p in pairs if any(not p&t for t in T)
                   and all(X^(p|t) in T for t in T if (p&t).bit_count()==1)}
                if not must<=P:continue
                if not all((X^t) in D or any(not p&t and (X^p^t) in P for p in P)
                           for t in T):continue
                summary['possible covers']+=1
                if not all(any((a&p).bit_count()==1 for a in T|D|P)
                           for p in pairs):continue
                summary['separate']+=1
                if len(T)==2:
                    a,b=T
                    assert not a&b
                    summary['two disjoint triples']+=1
                else:
                    assert s==7 and not D and P==must and cyclic(P,T)
                    summary['seven cyclic triples']+=1
    assert summary['families']==sum(comb(34,i) for i in range(7))
    return summary

def low_neighbours():
    # ai indicates that one or both pair vertices in positions i,i+1
    # are low. bi indicates that the triple centred at i is low.
    best=0;cnt=0
    for a in product((0,1),repeat=7):
        for b in product((0,1),repeat=7):
            if any((a[i-1] or b[i-1]) and (a[i] or b[(i+1)%7])
                   for i in range(7)):continue
            cnt+=1
            best=max(best,2*sum(a)+sum(b))
    assert best==7
    return cnt,best

if __name__=='__main__':
    if not __debug__:raise RuntimeError("Run with assertions enabled")
    for key,val in classify().items():print(key,val)
    print("admissible binary patterns, maximum low neighbours",low_neighbours())
