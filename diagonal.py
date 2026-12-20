"""Exact columns B[n,h](x) = A[n-h,n-2*h](x), with no leading x."""
from flint import fmpz_poly as Poly
x = Poly([0,1])
def D(p,m):
    return (1 + m*x)*p + (x-x*x)*p.derivative()
def table(limit):
    a,b = [Poly([1])],[Poly([1])]
    yield 1,b
    for n in range(2,limit+1):
        c = []
        for h in range(n//2+1):
            w = 2*n-h-2
            u = b[h] if h<len(b) else Poly([])
            if h:
                u = u + D(a[h-1],w-1)
            c.append(D(u,w))
        yield n,c
        a,b = b,c
