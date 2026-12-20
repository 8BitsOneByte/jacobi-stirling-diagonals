"""Standalone integer checker for the equal-degree interlacings (standard Python).
The only input from the generator is a sequence of binary64 endpoints.
Usage: python -B verify.py cert --jobs 12
"""
import math, struct, argparse, hashlib, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

def step(f,m):
    return [(i+1)*a+(m+1-i)*b for i,(a,b) in enumerate(zip(f+[0],[0]+f))]

def generate(last):
    # Original and intermediate families. A single-letter insertion that
    # begins a double step must next be followed by a pair insertion.
    ordinary = [[1]]
    extra = [[1],[1]]
    for n in range(2,last+1):
        old = ordinary
        ordinary = [step(q,2*n-j-2) for j,q in enumerate(extra)]
        yield n,ordinary
        extra = ordinary[:]
        for h,q in enumerate(old,1):
            g = step(q,2*n-h-1)
            if h==len(extra):extra.append(g)
            else:extra[h] = [x+y for x,y in zip(extra[h],g)]

def exact(c,a,b):
    y,t=c[-1],1
    for u in reversed(c[:-1]):
        t *= b
        y = u*t-a*y
    return (y>0)-(y<0)

def sign(c,t):
    d = len(c)-1
    if t==math.inf:return (-1)**d
    if t==0:return 1
    a,b = t.as_integer_ratio()
    # Starting with integer coefficients scaled by 2^64, round once
    # after each multiplication by t (or 1/t) in Horner's rule.
    if a<=8*b:
        k = b.bit_length()-1
        y = 0
        for u in reversed(c):
            y = u-((y*a)>>k)
        e = max(0,a.bit_length()-k)
        err = d<<(e*d)
    else:
        k = b.bit_length()-1
        y = 0
        for u in c:
            y = u-((y<<k)//a)
        if d&1:y = -y
        err = d
    if abs(y)<=err:return exact(c,a,b)
    return 1 if y>0 else -1

def verify(n,row,buf):
    assert n>=2 and len(row)==n//2+1
    d = n-1
    assert len(buf)==16*d*len(row)
    stream = struct.iter_unpack('<dd',buf)
    prev = None
    for h,coeff in enumerate(row):
        assert len(coeff)==n and min(coeff)>0
        k,i = n-h,n-2*h
        assert coeff[0]==math.comb(k,i)
        assert (sum(coeff)*3**(k-i)*2**i*math.factorial(k-i)*math.factorial(i)
                ==math.factorial(3*k-i))
        c = [a<<64 for a in coeff]
        cur = [next(stream) for _ in range(d)]
        for j,(a,b) in enumerate(cur):
            assert 0<=a<b<=math.inf and (j==0 or cur[j-1][1]<=a)
            if prev is not None:
                assert prev[j][1]<=a and (j==d-1 or b<=prev[j+1][0])
            assert sign(c,a)==(-1)**j and sign(c,b)==(-1)**(j+1), (n,h,j)
        prev = cur
    return d*len(row)

def task(args):
    folder,need = args
    result = []
    for n,row in generate(max(need)):
        if n not in need:continue
        t = time.monotonic()
        buf = (Path(folder)/('n%03d.bin'%n)).read_bytes()
        r = verify(n,row,buf)
        digest = hashlib.sha256(buf).hexdigest()
        print(n,r,round(time.monotonic()-t,3),digest,flush=True)
        result.append((n,r,digest))
    return result

def controls():
    c = [v<<64 for v in [1,5,3]]
    for t in [0.,.1,.25,1.,1.5,7.75,8.,8.1,100.,2.**140]:
        assert sign(c,t)==exact(c,*t.as_integer_ratio())
    row = [[1,2],[1,1]]
    assert verify(2,row,struct.pack('<4d',0,.75,.75,3))==2
    for z in [(0,.49,.7,3),(0,.8,.7,3),(0,.5,.7,1),(0,.75,.75,1)]:
        try:verify(2,row,struct.pack('<4d',*z))
        except AssertionError:continue
        raise AssertionError('fault not detected')
    print('Integer controls PASS',flush=True)

if __name__=='__main__':
    if not __debug__:raise RuntimeError('Run without -O')
    controls()
    parser = argparse.ArgumentParser()
    parser.add_argument('folder')
    parser.add_argument('--jobs',type=int,default=1)
    parser.add_argument('--first',type=int,default=2)
    parser.add_argument('--last',type=int,default=399)
    parser.add_argument('--step',type=int,default=1)
    a = parser.parse_args()
    start = time.monotonic()
    need = list(range(a.first,a.last+1,a.step))
    batches = [(a.folder,set(need[j::a.jobs])) for j in range(min(a.jobs,len(need)))]
    if a.jobs==1:
        data = task(batches[0])
    else:
        with ProcessPoolExecutor(a.jobs) as pool:
            data = [x for b in pool.map(task,batches) for x in b]
    data.sort()
    assert [x[0] for x in data]==need
    print('VERIFIED',len(data),'diagonals',sum(x[1] for x in data),'roots',
          2*sum(x[1] for x in data),'endpoints',
          hashlib.sha256(''.join(x[2] for x in data).encode()).hexdigest(),
          'seconds',round(time.monotonic()-start,3))
