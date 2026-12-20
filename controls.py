from diagonal import table, Poly
from bracket import prove, checkpair
from math import comb
from itertools import permutations

def brute(k,i):
    base = [2*j for j in range(1,k+1) for _ in range(2)]
    from itertools import combinations
    a = [0]*(2*k-i)
    for keep in combinations(range(1,2*k,2),k-i):
        for w in set(permutations(base+list(keep))):
            if all(all(z>x for z in w[w.index(x)+1:len(w)-1-w[::-1].index(x)]) for x in set(base)):
                a[sum(x>y for x,y in zip(w,w[1:]))]+=1
    return a
def neg(f):
    try:f()
    except (AssertionError,ArithmeticError):return
    raise AssertionError('Accepted a broken control')
if __name__=='__main__':
    if not __debug__:raise RuntimeError
    for n,row in table(6):
        for h,p in enumerate(row):
            k,i=n-h,n-2*h
            if k<=3:assert brute(k,i)==p.coeffs()
    rows=dict(table(4))
    assert rows[2]==[Poly([1,2]),Poly([1,1])]
    for n in range(2,5):prove(n,rows[n],None,2)
    neg(lambda:prove(2,rows[2][::-1],None,2))
    neg(lambda:prove(2,[Poly([1,1])]*2,None,2))
    neg(lambda:checkpair([[.5,.7]],[[.6,.8]]))
    neg(lambda:prove(3,[Poly([1,1,1])]*2,None,2))
    print('PASS: exhaustive permutations k<=3. Reversal, common root, overlap and nonreal pair rejected.')
