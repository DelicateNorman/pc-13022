"""Independent Cartesian normalizer using Gaussian rational arithmetic."""
from math import factorial
from fractions import Fraction
from sympy.polys.domains import QQ_I as F,QQ
from functools import cache
from collections import defaultdict

one=F.one
imag=F(0,1)
def frac(a):return Fraction(int(a.numerator),int(a.denominator))
def qq(z):return QQ(int(z.numerator),int(z.denominator))
def conj(z):return F(z.x,-z.y)
def flip(p):return {(j,i):conj(z) for (i,j),z in p.items()}

def forward(N,c,s,q):
    c,s=qq(c),qq(s)
    q={i:qq(v) for i,v in q.items()}
    lam=F(c,s)
    H={(1,0):one}
    B={}
    def position():
        return {k:(H.get(k,F.zero)+flipH.get(k,F.zero))/2 for k in H.keys()|flipH.keys()}
    def resid(n):
        # F(H) - H(T). Angular exponential by ordinary powers of B.
        X=position()
        power=X
        R=defaultdict(lambda:F.zero)
        for r in range(2,n+1):
            new=defaultdict(lambda:F.zero)
            for (i,j),a in power.items():
                for (u,v),b in X.items():
                    if i+j+u+v<=n:new[i+u,j+v]+=a*b
            power=new
            if q.get(r):
                for (i,j),a in power.items():
                    if i+j==n:R[i]-=imag*lam*q[r]*a/s
        @cache
        def bp(k,d):
            if k==0:return QQ(d==0)
            return sum(B.get(a,0)*bp(k-1,d-a) for a in range(1,d+1))
        for (i,j),a in H.items():
            if not a or i+j>=n or (n-i-j)%2:continue
            d=(n-i-j)//2
            shift=sum((imag*(i-j))**k*bp(k,d)/factorial(k) for k in range(1,d+1))
            R[i+d]-=a*lam**(i-j)*shift
        return R
    def jac(n):
        V=flip(H)
        matrix=defaultdict(lambda:F.zero)
        for (i,j),a in H.items():
            for (k,l),b in V.items():
                if i+j+k+l==n+1 and i*l!=j*k:
                    matrix[i+k-1]+=a*b*(i*l-j*k)
        return matrix
    for n in range(2,N+1):
        flipH=flip(H)
        R=resid(n)
        for i in range(n+1):
            j=n-i
            if i-j==1:
                tune=R[i]/(imag*lam)
                assert not tune.y
                B[j]=tune.x
            else:
                H[i,j]=R[i]/(lam**(i-j)-lam)
        if n%2:
            j=n//2
            det=jac(n)[j]
            assert not det.y
            H[j+1,j]=F(-det.x/(2*j+2),H[j,j+1].y)
        assert not any(jac(n).values())
    flipH=flip(H)
    h={}
    for (i,j),z in position().items():
        if i<j:continue
        assert not z.y
        h[i+j,i-j]=frac(z.x)*(1 if i==j else 2)
    return {i:frac(v)for i,v in B.items()},h
