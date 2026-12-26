"""Separate coefficient proof with rational Bernstein subdivision and a matrix audit."""
from fractions import Fraction as F
from math import comb
import numpy as np


def bernstein_test():
    # A different log enclosure and higher degree polynomial approximants.
    lo=sum(F(1,j*2**j) for j in range(1,30))
    hi=lo+F(1,30*2**29)
    def polynomial(q,k,b,signal):
        u=[F(1,(2*j+1)*(2*j+2)) for j in range(54)]
        if signal:
            a=[1-sum(u[:j+1])/lo for j in range(len(u))]
        else:
            a=[c/hi for c in u]
        assert min(a)>0
        a[0]-=k
        z=[x-q*y for x,y in zip(a+[0],[0]+a)]
        z[0]-=b
        n=len(z)-1
        return [sum(z[j]*comb(i,j)/comb(n,j) for j in range(i+1)) for i in range(n+1)]
    def count(t,depth=0):
        if min(t)>0:return 1
        assert depth<18
        left,right=[],[]
        while t:
            left.append(t[0])
            right.append(t[-1])
            t=[(a+b)/2 for a,b in zip(t,t[1:])]
        return count(left,depth+1)+count(right[::-1],depth+1)
    t=F(77,100)
    leaves=[count(polynomial(t*t,F(9,16),F(39,100)*(1-t*t),False))]
    lines=[]
    for r,a,b in [(77,2273,2273),(74,1986,2652),(71,1752,3211),(68,1556,4125)]:
        lines.append((F(a,1000),F(b,1000)))
        for q,j in [(F(r,100),a),(t*t*100/r,b)]:
            leaves.append(count(polynomial(q,0,q/(1+F(j,1000)),True)))
    print('Independent Bernstein leaf counts',leaves)
    # Check the entire square, not restricted to ordered ratios.
    allpairs=lines+[(v,u) for u,v in lines[1:]]
    def cover(x,X,y,Y,depth=0):
        for a,b in allpairs:
            if min(F(9,16)*(1+i)*(1+j)+F(39,100)*(1-a*i)*(1-b*j)
                   for i in [x,X] for j in [y,Y])>F(911,1000):
                return 1
        assert depth<13
        return sum(cover(l,h,u,v,depth+1)
                   for l,h in [(x,(x+X)/2),((x+X)/2,X)]
                   for u,v in [(y,(y+Y)/2),((y+Y)/2,Y)])
    print('Unordered square, dyadic leaves',cover(F(0),F(2,5),F(0),F(2,5)))


rng=np.random.default_rng(90437)
def density(dim,k):
    a=rng.normal(size=(dim,k))+1j*rng.normal(size=(dim,k))
    return a@a.conj().T/(np.abs(a)**2).sum()
def random_channel():
    n=rng.integers(2,6)
    a,b=(density(n,rng.integers(1,n+1)) for _ in range(2))
    return (a+b)/2,(a-b)/2
def S(A):
    x=np.linalg.eigvalsh(A)
    x=x[x>1e-14]
    return -x@np.log2(x)
def I(A):
    s,d=A
    return S(s)-(S(s+d)+S(s-d))/2
def parity(A,B):
    return tuple(np.kron(x,y) for x,y in zip(A,B))
def response(A,t):
    s,d=A
    def one(x):
        v,U=np.linalg.eigh(s+x*d)
        U=U[:,v>1e-12]
        v=v[v>1e-12]
        r=(v[:,None]-v[None,:])/(v[:,None]+v[None,:])
        with np.errstate(invalid='ignore',divide='ignore'):
            k=np.where(np.abs(r)<1e-6,2/(v[:,None]+v[None,:]),
                       (np.log(v[:,None])-np.log(v[None,:]))/(v[:,None]-v[None,:]))
        return np.sum(k*np.abs(U.conj().T@d@U)**2)
    return (1-t*t)*(one(t)+one(-t))/2
def erasure(q):
    return np.diag([q/2,q/2,1-q]),np.diag([q/2,-q/2,0])


def examples():
    for rep in range(420):
        A,B=random_channel(),random_channel()
        if rep<120:A=erasure((rep%6)/5)
        C=parity(A,B)
        a,b,c=map(I,(A,B,C))
        if rep<120:assert abs(c-a*b)<2e-12
        assert c+3e-12>=a*b-.089*min(a*b,(1-a)*(1-b))
        if min(a,b)<1e-10:continue
        x,y=response(A,0)/a-1,response(B,0)/b-1
        if y>x:A,B,x,y,a,b=B,A,y,x,b,a
        assert -2e-10<=y<=x<.4
        u=.77
        F=response(C,u)
        assert c+1e-10>=9/16*response(C,0)+.39*F
        estimates=[]
        for t,m,n in [(.77,2.273,2.273),(.74,1.986,2.652),(.71,1.752,3.211),(.68,1.556,4.125)]:
            L=response(A,t**.5)
            R=response(B,u/(t**.5))
            assert F+1e-10>=L*R
            assert L+1e-10>=(1-m*x)*a and R+1e-10>=(1-n*y)*b
            estimates.append(9/16*(1+x)*(1+y)+.39*(1-m*x)*(1-n*y))
        assert .911<=max(estimates)<=c/(a*b)+1e-9
    print('300 random complex cases and 120 erasure cases passed')
    # A single equal factorization cannot deliver this scalar certificate.
    assert 9/16*1.22+.39*(1-2.273*.22)<.911
    print('Equal-bias-only lower test fails at x=0.22, y=0')


if __name__=='__main__':
    bernstein_test()
    examples()
