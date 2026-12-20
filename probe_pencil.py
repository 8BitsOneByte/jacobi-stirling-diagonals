"""Sweep of sign evaluations on the two unbounded axes. Candidate grids only."""
from flint import fmpz, fmpz_poly as Z, arb as R, arb_poly as P, ctx
from diagonal import table
import math, sys, time
from collections import Counter
from itertools import pairwise

def axis(row,positive):
    if not positive:return row
    tilted=[p(Z([1,1])).coeffs() for p in row]
    return [Z(list(u)) for u in zip(*tilted)]
def heuristic(row,k=2):
    # Candidate test points at negative arguments only.
    grid=set()
    for f in [row[0],row[-1]]:
        a=[math.log(int(x)) for x in f.coeffs()]
        ratios=[x-y for x,y in pairwise(a)]
        if len(ratios)==1:ratios=[ratios[0]-1,ratios[0]+1]
        arr=[ratios[0]-2]+ratios+[ratios[-1]+2]
        for l,r in pairwise(arr):
            for j in range(k):grid.add(math.exp(l+(r-l)*(j+.351871)/k))
    return sorted(grid)

def sign(x):
    return 1 if x>0 else -1 if x<0 else 0

def at(fs,y,positive):
    # Positive sector fixes y and varies x=1+t.
    # Negative sector fixes -y and varies z=t(1+y).
    z=R(-y)
    coeffs=[f(z) for f in fs]
    if not positive:
        g=1
        for h in range(1,len(coeffs)):
            g*=1-z
            coeffs[h]*=g
    return coeffs
def blocks(p):
    s=[sign(c) for c in p]
    if 0 in s:raise ArithmeticError('insufficient precision')
    return [i for i in range(1,len(s)) if s[i-1]!=s[i]]
def test(row,k,positive):
    t=time.monotonic()
    a=axis(row,positive)
    ctx.prec=768
    fs=list(map(P,a))
    grid=heuristic(a,k)
    H=Counter()
    prev=[1]*len(a)
    counts=[0]*len(a)
    for y in grid:
        p=at(fs,y,positive)
        j=blocks(p)
        for l,x in enumerate(p):
            s=sign(x)
            if s!=prev[l]:counts[l]+=1
            prev[l]=s
        H[len(j)]+=1
        if len(j)<2:continue
        f=P(p)
        for l,r in zip(j,j[1:]):
            deg=r-l
            # Geometric mean of adjacent ratios inside this block.
            if deg==1:
                est=(abs(p[l-1]/p[l+1])).sqrt()
            else:est=abs(p[l]/p[r-1])**(R(1)/(deg-1))
            if sign(f(est.mid()))!=sign(p[l]):
                H['miss']+=1
    m=a[0].degree()
    print('N',row[0].degree()+1,'positive',positive,'nodes',len(grid),'degree',m,
          'minimum count',min(counts),'total events',sum(v*g for g,v in H.items() if type(g)==int),
          'miss',H['miss'],'bins',dict(H),'seconds',round(time.monotonic()-t,3),flush=True)
if __name__=='__main__':
    needs=set(map(int,sys.argv[1:]))
    for n,row in table(max(needs)):
        if n in needs:
            for b in [0,1]:test(row,1,b)
