"""Exact inverse test on cosine polynomials. Rational coefficients throughout."""
from fractions import Fraction as Q
from math import comb
from pathlib import Path
from runpy import run_path
forward=run_path(str(Path(__file__).with_name('forward.py')))['forward']

def trig(N,c,s,b):
    co,si={},{}
    x,y=Q(1),Q(0)
    for j in range(N+1):
        co[j,0],si[j,0]=x,y
        x,y=x*c-y*s,x*s+y*c
        for k in range(1,N//2+1):
            co[j,k]=-sum(Q(j*i,k)*b.get(i,0)*si[j,k-i] for i in range(1,k+1))
            si[j,k]=sum(Q(j*i,k)*b.get(i,0)*co[j,k-i] for i in range(1,k+1))
    return co,si

def inverse(N,c,s,b,even):
    assert c*c+s*s==1 and s>0
    co,si=trig(N,c,s,b)
    q={1:2*c-2,**even}
    H={(1,1):Q(1)}
    powers={(1,1,1):Q(1)}
    D=[]
    for n in range(2,N+1):
        rhs=[Q(0)]*(n+1)
        for j in range(n+1):
            rhs[j]=-2*sum(co[j,i]*H.get((n-2*i,j),0) for i in range(1,(n+1)//2))
        for m in range(2,n+1):
            poly=[Q(0)]*(n+1)
            for k in range(1,n-m+2):
                for i in range(k%2,k+1,2):
                    h=H.get((k,i),0)
                    for j in range((n-k)%2,n-k+1,2):
                        t=h*powers.get((m-1,n-k,j),0)*Q(1,2)
                        poly[i+j]+=t
                        poly[abs(i-j)]+=t
            if m==n and n%2:
                assert poly[1]==Q(comb(n,n//2),2**(n-1))
                q[n]=-rhs[1]/poly[1]
            for j,d in enumerate(poly):
                powers[m,n,j]=d
                rhs[j]+=q.get(m,0)*d
        assert rhs[1]==0
        for j in range(n%2,n+1,2):
            if j!=1:H[n,j]=rhs[j]/(2*(co[j,0]-c))
        if n%2:
            charge=Q(0)
            for (k,i),a in H.items():
                if k>=n or i==0:continue
                for l in range(i,n,2):
                    if k+l<=n+1:
                        charge+=i*a*H.get((l,i),0)*si[i,(n+1-k-l)//2]
            H[n,1]=-charge/(2*s)
        for j in range(n%2,n+1,2):powers[1,n,j]=H[n,j]
        D.append(sum(H[n,j]**2 for j in range(n%2,n+1,2) if j!=1))
    return H,q,D

def mcmillan(c,mu,k,N):
    f={0:Q(0),1:2*c}
    for i in range(2,N+1):
        f[i]=-mu*(i==2)-mu*f[i-1]-k*f[i-2]
    f[1]-=2
    return {i:f[i]for i in range(1,N+1)}

if __name__=='__main__':
    if not __debug__:raise RuntimeError('enable assertions')
    N=13
    for c,s in [(Q(3,5),Q(4,5)),(Q(-5,13),Q(12,13))]:
        for mu,k in [(0,0),(0,1),(Q(1,3),Q(-2,5))]:
            full=mcmillan(c,mu,k,N)
            b,h=forward(N,c,s,full)
            if not mu:assert b[1]==3*c*k/(4*s)
            H,q,D=inverse(N,c,s,b,{i:full[i]for i in range(2,N+1,2)})
            assert full==q and H==h
            if mu==k==0:assert not any(D)
            print('McMillan',c,mu,k,'matched through',N)
        for setting in range(2):
            b={i:Q(i,3+i)*setting for i in range(1,N//2+1)}
            e={i:Q((-2)**(i//2),i+1) for i in range(2,N+1,2)}
            H,q,D=inverse(N,c,s,b,e)
            B,h=forward(N,c,s,q)
            assert B==b and h==H
            H2,q2,D2=inverse(N,c,s,b,{i:-v for i,v in e.items()})
            assert D2==D and all(q2[i]==q[i]*(-1)**(i+1) for i in q)
            assert all(H2[n,j]==(-1)**(n+1)*a for (n,j),a in H.items())
            for i in (3,7,13):
                altered=dict(q)
                altered[i]+=1
                changed,_=forward(N,c,s,altered)
                assert changed!=b and changed[(i-1)//2]!=b[(i-1)//2]
            print('Prescribed',c,'nonconstant',bool(setting),'sign symmetry and 3 altered kicks passed.')
    print('All comparisons in Cartesian complex and polar cosine coordinates passed exactly.')
    # Univariate parameter-degree and symmetry tests, on an affine line
    # with nonzero center as well as on a line through zero.
    N=11
    c,s=Q(3,5),Q(4,5)
    b={1:Q(1,7),3:Q(-1,13)}
    for center in (0,1):
        values=[]
        for t in range(-7,8):
            H,q,D=inverse(N,c,s,b,{i:Q(center,i+1)+t*Q(2,3)**(i//2-1)
                                    for i in range(2,N+1,2)})
            row={**H,**{(i,-1):v for i,v in q.items()}}
            values.append(row)
        checks=0
        for n,j in values[0]:
            sample=[v[n,j] for v in values]
            if not center:
                assert sample==[(-1)**(n+1)*v for v in reversed(sample)]
            for _ in range(n):
                sample=[y-x for x,y in zip(sample,sample[1:])]
            assert not any(sample)
            checks+=1
        print('Parameter-degree traces with center',center,'checked',checks)
