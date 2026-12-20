"""Exact sign sweep. Grid choices are proposals. All accepted signs use Arb."""
from probe_pencil import axis,sign,at,table,R,P,ctx
import math,sys,time,struct,hashlib
from pathlib import Path
from itertools import pairwise
from collections import Counter
from multiprocessing import Pool
inf=math.inf
def grid(a,b):
    m=a.degree()
    # Grid for the two endpoint polynomials. Keep one sample
    # between successive roots, determined by strict signs only.
    points=set()
    for f in (a,b):
        h=P(f)
        logs=[math.log(int(x)) for x in f.coeffs()]
        vals=[x-y for x,y in pairwise(logs)]
        if len(vals)==1:continue
        vals=[vals[0]-3]+vals+[vals[-1]+3]
        for k in (3,6,12,24,48):
            q=[[] for _ in range(m+1)]
            idx=0
            for x,y in pairwise(vals):
                for j in range(k):
                    r=math.exp(x+(y-x)*(j+.35717)/k)
                    t=sign(h(R(-r)))
                    if not t:continue
                    if t!=(-1)**idx:idx+=1
                    q[idx].append(r)
            if all(q[1:-1]):
                for L in q[1:-1]:points.add(L[len(L)//2])
                break
        else:raise ArithmeticError('endpoint grid insufficient',m)
    return sorted(points)

def var(a):
    return sum(1 for i,j in pairwise(a) if i!=j)
def midpoint(a,b):
    if a==0:return b*.4 if b<inf else 1.
    if b==inf:return a*2.75
    return math.sqrt(a)*math.sqrt(b)
def approx(f):
    # Logarithms for proposing the next test only.
    return float(abs(f).log())
class Node:
    def __init__(self,x,first):
        self.x=x
        self.first=first
        self.box=[]
    def fill(self,v):
        signs=[sign(c) for c in v]
        assert 0 not in signs
        self.first=signs[0]
        self.p=P(v)
        I=[i for i in range(1,len(v)) if signs[i]!=signs[i-1]]
        if not I:return
        if len(I)==1:
            self.box=[[0.,inf]];return
        old=ctx.prec;ctx.prec=60
        try:
            # Within a sign run, estimate the scale from its end coefficients.
            z=[]
            for a,b in pairwise(I):
                l,r=(a,b-1) if b-a>=2 else (a-1,a+1)
                z.append((approx(v[l])-approx(v[r]))/(r-l))
        finally:ctx.prec=old
        ans=[0.]
        cache={}
        def chk(x):
            if x not in cache:cache[x]=self.eval(x)
            return cache[x]
        for i,u in enumerate(z):
            x=math.exp(u)
            if x<=ans[-1] or chk(x)!=self.first*(-1 if i%2==0 else 1):break
            ans.append(x)
        if len(ans)<len(I):
            nodes=set(z)
            c=sorted(nodes)
            if len(c)<2:c=[c[0]-1,c[0],c[0]+1]
            for k in [2,4,8,16,32,64,128]:
                # Geometric refinement including tails.
                Z=[c[0]-2]+c+[c[-1]+2]
                for a,b in pairwise(Z):
                    for j in range(k):nodes.add(a+(b-a)*j/k)
                last=self.first
                ans=[0.]
                for u in sorted(nodes):
                    x=math.exp(u)
                    q=chk(x)
                    if q and q!=last:
                        ans.append(x);last=q
                        if len(ans)==len(I):break
                if len(ans)==len(I):break
            else:raise ArithmeticError('inner grid insufficient',self.x,I,z,ans)
        ans.append(inf)
        self.box=[list(g) for g in pairwise(ans)]
    def eval(self,t):
        return sign(self.p(R(t)))
    def refine(self,i,t):
        a,b=self.box[i]
        assert a<t<b
        z=self.eval(t)
        if not z:return False
        self.box[i][0 if z==self.first*(-1 if i%2 else 1) else 1]=t
        return True

def pair(a,b):
    # The first crossing belongs to the right node if the initial
    # signs differ. Each subsequent crossing alternates between nodes.
    L,R=(b,a) if a.first!=b.first else (a,b)
    if len(L.box)-len(R.box) not in (0,1):return False
    q=[]
    for i in range(len(L.box)):
        q.append((L,i))
        if i<len(R.box):q.append((R,i))
    for (A,i),(B,j) in pairwise(q):
        for it in range(120):
            if A.box[i][1]<=B.box[j][0]:break
            l=max(A.box[i][0],B.box[j][0]);r=min(A.box[i][1],B.box[j][1])
            if r<=l:return False
            t=midpoint(l,r)
            if not l<t<r:return False
            if not A.refine(i,t) or not B.refine(j,t):return False
        else:return False
    return True

def sweep(n,row,positive,full=False):
    t0=time.monotonic()
    ctx.prec=max(160,64*((n+95)//64))
    D=axis(row,positive)
    fs=list(map(P,D))
    m=D[0].degree()
    xs=grid(D[0],D[-1])
    def node(x):
        for z in range(12):
            y=Node(x,0)
            c=at(fs,x,positive)
            if all(sign(v) for v in c):
                y.fill(c)
                return y
            x=math.nextafter(x,inf)
        raise ArithmeticError('grid zero',n,positive,x)
    nodes=[Node(0.,1)]
    def push(y,d=0):
        a=nodes[-1]
        if not pair(a,y):
            assert d<56,(n,positive,a.x,y.x)
            b=node(midpoint(a.x,y.x))
            assert a.x<b.x<y.x
            push(b,d+1)
            push(y,d+1)
        else:nodes.append(y)
    for x in xs:push(node(x))
    push(Node(inf,(-1)**m))
    assert var([a.first for a in nodes])==m,(n,positive,'sign count')
    rec=bytearray()
    for a in nodes[1:-1]:
        rec.extend(struct.pack('<dI',a.x,len(a.box)))
        for x,y in a.box:rec.extend(struct.pack('<dd',x,y))
    if full:
        with (Path(full)/('axis%d-%03d.bin'%(positive,n))).open('xb') as g:g.write(rec)
    return n,positive,len(nodes)-2,sum(len(t.box) for t in nodes),hashlib.sha256(rec).hexdigest(),round(time.monotonic()-t0,4)

def batch(args):
    need,dest=args
    out=[]
    for n,row in table(max(need)):
        if n not in need:continue
        for b in [0,1]:
            result=sweep(n,row,b,dest)
            print(*result,flush=True)
            out.append(result)
    return out

if __name__=='__main__':
    if not __debug__:raise RuntimeError
    if sys.argv[1]=='run':
        lo,hi,w=map(int,sys.argv[2:5])
        dest=sys.argv[5]
        Path(dest).mkdir()
        asks=range(lo,hi+1)
        tasks=[(set(asks[j::w]),dest) for j in range(min(w,len(asks)))]
        with Pool(w) as pool:res=sum(pool.map(batch,tasks),[])
        assert sorted(t[:2] for t in res)==[(n,b) for n in asks for b in [0,1]]
        print('TOTAL',len(res),sum(t[2] for t in res),sum(t[3] for t in res),flush=True)
    else:batch((set(map(int,sys.argv[1:])),None))
