"""Independent checks for the connectivity matrix note, Python 3 + NumPy.
Usage: python pm_check.py                (included bad9.bin and bad10.bin)
       python pm_check.py --scan 9       (also needs n2.bin,...,n9.bin)
"""
from collections import deque
from pathlib import Path
import sys
import numpy as np

def paths(a,i,j):
    # Max flow with node splitting. Both arcs of every edge have capacity 1.
    n=len(a)
    f=[{} for _ in range(2*n)]
    def edge(u,v):
        f[u][v]=1
        f[v][u]=0
    for k in range(n):
        edge(2*k,2*k+1)
        for w in np.flatnonzero(a[k]):
            edge(2*k+1,2*int(w))
    s,t=2*i+1,2*j
    value=0
    while True:
        prev=[-1]*len(f)
        prev[s]=s
        q=deque([s])
        while q and prev[t]<0:
            u=q.popleft()
            for v,c in f[u].items():
                if c and prev[v]<0:
                    prev[v]=u
                    q.append(v)
        if prev[t]<0:
            return value
        v=t
        while v!=s:
            u=prev[v]
            f[u][v]-=1
            f[v][u]+=1
            v=u
        value+=1

def four_parts(t):
    n=4*t
    parts=np.arange(n)//t
    a=(np.abs(parts[:,None]-parts[None,:])!=2).astype(int)
    np.fill_diagonal(a,0)
    d=3*t-1
    p=np.where(a,d,2*t)
    np.fill_diagonal(p,0)
    for i in range(n if t<=6 else 1):
        for j in range(i+1,n):
            assert paths(a,i,j)==p[i,j], (t,i,j)
    sign=(-1)**parts
    target=1-2*t-t*t
    assert np.all(p@sign==sign*target)
    expected=[d*(3*t-1)+2*t*t,target]+[t*t-t-d]*2+[-d]*(n-4)
    assert np.allclose(np.linalg.eigvalsh(p),sorted(expected))
    return target

def scan(n):
    exp=[0,0,2,4,11,34,156,1044,12346,274668,12005168]
    size=1+(n*(n-1)//2+5)//6
    width=size+n+n*n
    path=Path('n%d.bin'%n)
    assert path.stat().st_size==exp[n]*width
    tab=np.memmap(path,mode='r',dtype=np.uint8).reshape(-1,width)
    best=[np.inf]*2; which=['']*2
    ties=0
    tested=0
    for start in range(0,len(tab),8192):
        data=tab[start:start+8192]
        seq=data[:,1:size]-63
        A=np.zeros((len(data),n,n),dtype=np.int32)
        ii,jj=np.tril_indices(n,-1)
        A[:,ii,jj]=np.unpackbits(seq,axis=1).reshape(len(data),-1,8)[:,:,2:].reshape(len(data),-1)[:,:len(ii)]
        A+=A.transpose(0,2,1).copy()
        d=data[:,size:size+n].astype(np.int32)
        P=data[:,size+n:].reshape(-1,n,n).astype(np.int32)
        assert np.all(A.sum(axis=2)==d)
        D=d[:,:,None]*np.eye(n,dtype=np.int32)
        M=np.minimum(d[:,:,None],d[:,None,:])
        C=A@A+A
        assert np.all(C<=P+D) and np.all(P+D<=M)
        assert np.all((2*D+M-C).sum(axis=2)<=d*(n+1-d))
        lam=np.linalg.eigvalsh(P)
        low=lam[:,0]
        assert np.all(low+np.max(d*(n+1-d),axis=1)/2+1/8>=-1e-7)
        if n<=6:
            rows=range(len(data))
        else:
            rows=sorted(set([0,len(data)-1,int(np.argmin(low))]))
        for pos in rows:
            for i in range(n):
                for j in range(i):
                    assert paths(A[pos],i,j)==P[pos,i,j]
                    tested+=1
        if min(low)<best[0]-1e-7:
            ties=0
        ties+=int(np.count_nonzero(abs(low-min(best[0],min(low)))<1e-7))
        metrics=[low,low+np.max(d*(n+1-d),axis=1)/2+1/8]
        for j,z in enumerate(metrics):
            if min(z)<best[j]-1e-7:
                best[j]=float(min(z));which[j]=bytes(data[int(np.argmin(z)),:size]).decode()
    print("n=%d  graphs=%d  min=%.10f  count=%d  g6=%s  gap=%.10f  flows=%d"%(n,len(tab),best[0],ties,which[0],best[1],tested),flush=True)

def psd(P,z,b):
    # Decide P+(z/b)I >= 0 with Python integers.
    n=len(P)
    t=[[b*int(P[i,j])+z*(i==j) for j in range(n)] for i in range(n)]
    prev=1
    for k in range(n):
        c=t[k][k]
        if c<0:
            return False
        if c==0:
            if any(t[k][j] for j in range(k+1,n)):
                return False
            continue
        for i in range(k+1,n):
            for j in range(i,n):
                t[i][j],r=divmod(c*t[i][j]-t[k][i]*t[k][j],prev)
                assert r==0
        prev=c
    return True

def interval(P):
    # Returns [a,b] with b-a=1 in units of 10^(-10).
    n=len(P)
    b=10**10
    lo=(n-1)*b
    hi=n*n*b
    assert not psd(P,lo,b) and psd(P,hi,b)
    while hi>lo+1:
        t=(lo+hi)//2
        if psd(P,t,b):
            hi=t
        else:
            lo=t
    return -hi,-lo

def exceptions(n,expected):
    size=1+(n*(n-1)//2+5)//6
    data=np.fromfile('bad%d.bin'%n,dtype=np.uint8).reshape(expected,size+n+n*n)
    report=[]
    for row in data:
        a=np.zeros((n,n),dtype=int)
        bits=np.unpackbits(row[1:size]-63).reshape(-1,8)[:,2:].ravel()
        a[np.tril_indices(n,-1)]=bits[:n*(n-1)//2]
        a=a+a.T
        assert np.all(a.sum(axis=1)==row[size:size+n])
        p=row[size+n:].reshape(n,n).astype(int)
        assert not np.any(np.diag(p))
        for i in range(n):
            for j in range(i):
                assert paths(a,i,j)==p[i,j]==p[j,i]
        report.append((*interval(p),bytes(row[:size]).decode()))
    report.sort()
    assert len({v[2] for v in report})==expected
    assert report[0][1]<report[1][0]
    print('n =',n,' verified',expected,'exceptions, unique minimizer',report[0][2])
    print("graph6  lower*10^10  upper*10^10")
    for lo,hi,name in report:
        print(name,lo,hi)

if __name__=='__main__':
    print("t and least eigenvalue",[(t,four_parts(t)) for t in list(range(1,11))+[16,25,40]])
    exceptions(9,2)
    exceptions(10,36)
    if len(sys.argv)>1 and sys.argv[1]=='--scan':
        for k in range(2,int(sys.argv[2])+1):
            scan(k)
