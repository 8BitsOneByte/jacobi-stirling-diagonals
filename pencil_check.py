"""Independent verification of the two sign sweeps on a diagonal.
Use Python with assertions and python-flint. See the description in the article.
The certificate contains trial arguments only. All signs are recomputed.
"""
from verify import generate
from flint import fmpz_poly as Z, arb as R, arb_poly as F, ctx
from math import inf,factorial,comb,isfinite
import argparse,time,struct,hashlib,sys
from pathlib import Path
from multiprocessing import Pool

def changes(seq):
    return sum(int(a!=b) for a,b in zip(seq,seq[1:]))
def sg(x):
    if x>0:return 1
    if x<0:return -1
    raise ArithmeticError('zero or indeterminate sign')
def horner(c,u,v):
    # v^degree times evaluation at u/v.
    z=c[-1];t=1
    for a in c[-2::-1]:
        t*=v
        z=z*u+t*a
    return z
def integer_row(original,y,side):
    a,b=y.as_integer_ratio()
    if side==0:
        d=len(original)-1
        return [horner(p,-a,b)*(b+a)**i*b**(d-i) for i,p in enumerate(original)]
    q=[horner(p,-a,b) for p in zip(*original)]
    return [sum(q[j]*comb(j,i) for j in range(i,len(q))) for i in range(len(q))]
def integer_sign(c,x):
    if x==inf:return sg(c[-1])
    return sg(horner(c,*x.as_integer_ratio()))

class Samples:
    def __init__(self,row,side):
        self.n=n=len(row[0])
        self.side=side
        self.h=len(row)
        self.raw=row
        assert len(row)==n//2+1
        for k,p in enumerate(row):
            assert min(p)>0 and len(p)==n and p[0]==comb(n-k,k)
        if side:
            # Form Q(x,-y) in the original basis first. At fixed y, translate
            # x by one using a convolution with the reciprocal factorials.
            self.f=[F(Z(list(v))) for v in zip(*row)]
            self.fact=[R(factorial(i)) for i in range(n)]
            self.inv=F([1/a for a in self.fact])
        else:self.f=[F(Z(v)) for v in row]

    def at(self,y):
        assert y>0 and isfinite(y)
        w=R(y)
        q=[f(-w) for f in self.f]
        g=F(q)
        if self.side:
            n=self.n
            v=F([a*b for a,b in zip(q,self.fact)][::-1])*self.inv
            signs=[sg(v[n-1-i]) for i in range(n)]
            def test(t):return sg(g(R(t)+1))
        else:
            signs=list(map(sg,q))
            def test(t):return sg(g(R(t)*(1+w)))
        def evaluate(t):
            if t==inf:return signs[-1]
            if not t:return signs[0]
            assert isfinite(t) and t>0
            return test(t)
        if self.n<=30:
            ex=integer_row(self.raw,y,self.side)
            assert signs==list(map(sg,ex))
            def exact(t):
                a=evaluate(t)
                assert a==integer_sign(ex,t)
                return a
            return signs,exact
        return signs,evaluate

def records(buf):
    off=0
    while off<len(buf):
        y,k=struct.unpack_from('<dI',buf,off)
        off+=12
        assert k<=400
        terms=[struct.unpack_from('<dd',buf,off+16*i) for i in range(k)]
        off+=16*k
        yield y,terms
    assert off==len(buf)
def adjacent(left,right):
    # An event flips the sign at the indicated node. The count at
    # the right minus that at the left must remain in {0,1}.
    q=left[0]!=right[0]
    E=sorted([(u,v,i) for i,T in enumerate((left[1],right[1])) for u,v in T])
    prev=0
    for a,b,i in E:
        assert prev<=a<b<=inf
        q+=1 if not i else -1
        assert q in (0,1)
        prev=b
    return True
def verify(sam,data):
    m=sam.h-1 if sam.side else sam.n-1
    y0=0;left=1,[]
    steps=initial=points=0
    for y,pairs in records(data):
        assert y>y0 and isfinite(y)
        y0=y
        signs,compute=sam.at(y)
        assert len(pairs)==changes(signs)
        wanted=signs[0]
        prev=0
        for a,b in pairs:
            assert prev<=a<b<=inf
            assert compute(a)==wanted==-compute(b)
            wanted=-wanted;prev=b
        assert wanted==signs[-1]
        right=signs[0],pairs
        assert adjacent(left,right)
        initial+=int(right[0]!=left[0])
        left=right
        steps+=len(pairs)
        points+=1
    right=(-1)**m,[]
    assert adjacent(left,right)
    initial+=int(right[0]!=left[0])
    assert initial==m
    return points,steps

def perform(args):
    loc,needed=args
    done=[]
    for n,row in generate(max(needed)):
        if n not in needed:continue
        ctx.prec=max(200,64*((2*n+191)//64))
        for positive in (0,1):
            start=time.perf_counter()
            buf=(Path(loc)/('axis%d-%03d.bin'%(positive,n))).read_bytes()
            a,b=verify(Samples(row,positive),buf)
            t=(n,positive,a,b,hashlib.sha256(buf).hexdigest())
            print(*t,round(time.perf_counter()-start,3),flush=True)
            done.append(t)
    return done

def bad(fn):
    try:fn()
    except (ArithmeticError,AssertionError,struct.error,ValueError):return
    raise ArithmeticError('bad certificate accepted')
def tests():
    assert adjacent((1,[(1,2),(3,4)]),(1,[(2,3),(4,5)]))
    bad(lambda:adjacent((1,[(1,3)]),(1,[(2,4)])))
    bad(lambda:adjacent((1,[(3,4)]),(1,[(1,2)])))
    bad(lambda:adjacent((1,[(1,2),(2,3)]),(1,[])))
    bad(lambda:list(records(b'abc')))
    ctx.prec=200
    sam=Samples([[1,2],[1,1]],0)
    assert verify(sam,b'')==(0,0)
    def packed(y,w):
        return struct.pack('<dI',y,len(w))+b''.join(struct.pack('<dd',a,b) for a,b in w)
    valid=packed(.75,[(1.,2.)])
    assert verify(sam,valid)==(1,1)
    bad(lambda:verify(sam,packed(.75,[])))
    bad(lambda:verify(sam,packed(.75,[(2.,3.)])))
    bad(lambda:verify(sam,valid+valid))
    bad(lambda:verify(sam,packed(.5,[])))
    bad(lambda:verify(Samples([[1,8,6],[2,12,6]],0),b''))
    print('Sweep controls passed.',flush=True)
def main():
    tests()
    q=argparse.ArgumentParser()
    q.add_argument('folder')
    q.add_argument('--first',type=int,default=2)
    q.add_argument('--last',type=int,default=399)
    q.add_argument('--jobs',type=int,default=1)
    a=q.parse_args()
    assert 2<=a.first<=a.last and a.jobs>0
    start=time.perf_counter()
    ns=list(range(a.first,a.last+1))
    tasks=[(a.folder,set(ns[i::a.jobs])) for i in range(min(a.jobs,len(ns)))]
    if a.jobs==1:res=perform(tasks[0])
    else:
        with Pool(a.jobs) as pool:res=sum(pool.map(perform,tasks),[])
    res.sort()
    assert [(n,b) for n,b,*_ in res]==[(n,b) for n in ns for b in (0,1)]
    print('TOTAL',len(res),sum(r[2] for r in res),sum(r[3] for r in res),
          hashlib.sha256(''.join(t[-1] for t in res).encode()).hexdigest(),round(time.perf_counter()-start,3))
if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must remain enabled')
    main()
