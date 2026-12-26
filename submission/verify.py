"""Exact finite certificate for the adaptive bias inequality. Standard library."""
from fractions import Fraction as F

T, W, V = F(77, 100), F(9, 16), F(39, 100)
PAIRS = [(2273, 2273), (1986, 2652), (1752, 3211), (1556, 4125)]


def require(ok, title):
    if not ok:
        raise AssertionError(title)


def inputs():
    # 2 atanh(1/3) with a geometric tail.
    partial = sum(F(2,(2*j+1)*3**(2*j+1)) for j in range(9))
    tail = F(2,19*3**19)*F(9,8)
    l, u = F(693147,10**6), F(693148,10**6)
    require(l < partial < partial+tail < u < F(7,10), 'log bracket')
    h, g = [], []
    remainder = F(1)
    for j in range(40):
        c = F(1,(2*j+1)*(2*j+2))
        h.append(c/u)
        remainder -= c/l
        g.append(remainder)
    require(min(h+g)>0, 'positive coefficients')
    return h,g


def tangents(poly):
    # Return endpoint values of the left tangent on each cell.
    for j in range(256):
        a=F(j,256)
        value=slope=F(0)
        for b in reversed(poly):
            slope=slope*a+value
            value=value*a+b
        yield a, value
        yield a+F(1,256), value+slope/256


def lines(pairs=PAIRS, w=W):
    h, g = inputs()
    qmargin = min((1-T*T*a)*(p-w)-V*(1-T*T) for a,p in tangents(h))
    require(qmargin > F(7,10**5), 'output quadrature')
    points=list(tangents(g))
    margins=[]
    for i,pair in enumerate(pairs):
        q=F(77-3*i,100)
        for z,c in zip((q,T*T/q),pair,strict=True):
            require(0<z<1, 'bias range')
            margins.append(min((1-z*a)*p-z/(1+F(c,1000)) for a,p in points))
    require(min(margins)>F(4,10**5),'input chord')
    return qmargin,min(margins)


def boxes(pairs=PAIRS, target=911):
    # Ordered arguments, 128 intervals of width 1/320 on [0,2/5].
    n=320
    def value(i,j,pair):
        a,b=pair
        return 5625*10**6*(n+i)*(n+j)+3900*(1000*n-a*i)*(1000*n-b*j)
    require(all(0 < a < 2500 and b > 0 for a,b in pairs), 'first factor sign')
    counts=[0]*len(pairs)
    lower=10**20
    for i in range(128):
        for j in range(i+1):
            best,k=max((min(value(r,s,p) for r in (i,i+1) for s in (j,j+1)),k)
                       for k,p in enumerate(pairs))
            require(best > target*10**7*n*n, 'adaptive coverage')
            counts[k]+=1
            lower=min(best,lower)
    return F(lower,10**10*n*n),counts


def reject(test):
    try:
        test()
    except AssertionError as e:
        print('Rejected alteration',e)
        return
    raise AssertionError('alteration accepted')


if __name__=='__main__':
    a,b=lines()
    print('Tangent endpoint lower bounds in millionths',int(10**6*a),int(10**6*b))
    c,hist=boxes()
    print('Ordered boxes',sum(hist),'winning counts',hist)
    print('Minimum of certified box bounds',c)
    reject(lambda: lines(w=F(563,1000)))
    reject(lambda: lines([(2260,2273)]+PAIRS[1:]))
    reject(lambda: boxes(PAIRS[:3]))
    reject(lambda: boxes(target=912))
