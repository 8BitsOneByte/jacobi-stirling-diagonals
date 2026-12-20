"""Isolate consecutive equal-degree pairs with independently checkable dyadic signs.
Usage: python -B bracket.py --last 399 --jobs 10 --save cert
All binary64 numbers used as test points are converted exactly to Arb.
"""
import os, time, math, argparse, struct, hashlib
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
from flint import arb, arb_poly, ctx
from diagonal import table

class Test:
    def __init__(self,p):
        self.p = p
        self.c = p.coeffs()
        self.d = d = len(self.c)-1
        assert d>0 and all(t>0 for t in self.c)
        self.prec = 64*((d+95)//64)
        ctx.prec = self.prec
        self.g = arb_poly(p)
        self.count = 0
    def sign(self,x):
        assert math.isfinite(x) and x>0
        self.count += 1
        ctx.prec = self.prec
        z = arb(-x)
        a = self.g(z)
        if a>0:return 1
        if a<0:return -1
        ctx.prec = 3*self.prec+256
        a = arb_poly(self.p)(z)
        if a>0:return 1
        if a<0:return -1
        # Only intended for the rare exact grid hit.
        m,b = x.as_integer_ratio()
        t,scale = self.c[-1],1
        for u in self.c[-2::-1]:
            scale *= b
            t = -m*t + u*scale
        return int(t>0)-int(t<0)
    def isolate(self,samples):
        # Grid density from adjacent coefficient ratios. This is only a heuristic.
        a = [math.log(int(t)) for t in self.c]
        u = [a[i]-a[i+1] for i in range(self.d)]
        if len(u)==1:
            u = [u[0]-1,u[0]+1]
        u = [u[0]-3]+u+[u[-1]+3]
        for m in (samples,2*samples,4*samples,16*samples):
            signs = []
            last = 0.
            t = 1
            for v,w in zip(u,u[1:]):
                for k in range(m):
                    x = math.exp(v+(w-v)*(k+0.375)/m)
                    s = self.sign(x)
                    if not s:continue
                    if s!=t:
                        signs.append([last,x])
                        t = s
                    last = x
            if t!=(-1)**self.d:
                signs.append([last,math.inf])
            if len(signs)==self.d:
                return signs
        raise ArithmeticError(('grid too sparse',self.d,len(signs)))
    def refine(self,r,i,x):
        a,b = r[i]
        assert a<x<b
        s = self.sign(x)
        if not s:return False
        r[i][0 if s==(-1)**i else 1] = x
        return True

def split(p,l,i,q,r,j):
    # Root i of p(-t) must be to the left of root j of q(-t).
    for attempt in range(96):
        if l[i][1]<=r[j][0]:return
        a,b = max(l[i][0],r[j][0]),min(l[i][1],r[j][1])
        if a>=b:raise ArithmeticError(('opposite order',p.d,i,j,l[i],r[j]))
        for beta in (.5,.375,.625):
            x = (a+(b-a)*beta if b!=math.inf else 2*a)
            if not a<x<b:continue
            if p.refine(l,i,x):
                q.refine(r,j,x)
                break
        else:raise ArithmeticError(('insufficient grid',p.d,i,j,l[i],r[j]))
    raise ArithmeticError(('depth',i,j))

def checkpair(l,r):
    assert len(l)==len(r)>0
    for i,(s,t) in enumerate(zip(l,r)):
        assert s[0]<s[1]<=t[0]<t[1]
        if i:assert r[i-1][1]<=s[0]

def outbuf(bounds):
    return b''.join(struct.pack('<dd',*v) for v in bounds)

def prove(n,row,save,samples):
    if n<2:return 0,0,''
    count = 0
    buf = bytearray()
    p = Test(row[0])
    l = p.isolate(samples)
    assert p.d==n-1
    for h in range(1,len(row)):
        q = Test(row[h])
        assert q.d==n-1
        r = q.isolate(samples)
        for j in range(n-1):
            split(p,l,j,q,r,j)
            if j+1<n-1:split(q,r,j,p,l,j+1)
        checkpair(l,r)
        count += p.count
        buf.extend(outbuf(l))
        l,p = r,q
    count += p.count
    buf.extend(outbuf(l))
    if save:
        with (Path(save)/('n%03d.bin'%n)).open('xb') as fp:fp.write(buf)
    return (n-1)*len(row),count,hashlib.sha256(buf).hexdigest()

def task(args):
    selection,save,samples = args
    start = time.monotonic()
    records = []
    for n,row in table(max(selection)):
        if n in selection:
            t = time.monotonic()
            roots,checks,digest = prove(n,row,save,samples)
            print('%d %d %d %.3f %s'%(n,roots,checks,time.monotonic()-t,digest),flush=True)
            records.append((n,roots,checks))
    return records

def main():
    if not __debug__:raise RuntimeError('Assertions are required')
    ap = argparse.ArgumentParser()
    ap.add_argument('--first',type=int,default=2)
    ap.add_argument('--last',type=int,default=399)
    ap.add_argument('--step',type=int,default=1)
    ap.add_argument('--jobs',type=int,default=1)
    ap.add_argument('--samples',type=int,default=2)
    ap.add_argument('--save',default=None)
    a = ap.parse_args()
    start = time.monotonic()
    need = list(range(a.first,a.last+1,a.step))
    batches = [(set(need[j::a.jobs]),a.save,a.samples) for j in range(min(a.jobs,len(need)))]
    if a.jobs==1:
        data = task(batches[0])
    else:
        with ProcessPoolExecutor(a.jobs) as pool:
            data = [t for b in pool.map(task,batches) for t in b]
    assert sorted(n for n,_,_ in data)==need
    print('TOTAL',len(data),sum(b for _,b,_ in data),sum(c for _,_,c in data),'seconds',time.monotonic()-start)
if __name__=='__main__':main()
