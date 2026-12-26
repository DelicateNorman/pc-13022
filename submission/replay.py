"""Odd and even cycle tests via an exact-integral family and ray iteration."""
import mpmath as M
from math import gcd
if not __debug__:raise RuntimeError('enable assertions')
M.mp.dps=135
c=M.mpf(3)/5
s=M.mpf(4)/5
pi=M.pi
beta=M.acos(c)
def params(a):
    C=c/(1+a*a)
    m=a*a/((1+a*a)*(1-C*C))
    K=M.ellipk(m)
    return m,K,pi*M.ellipf(M.acos(C),m)/(2*K)

def cycle(n,p):
    assert gcd(n,p)==1
    turn=2*pi*p/n
    assert turn>beta
    seed=M.sqrt((turn-beta)*4*s/(3*c))
    a=M.findroot(lambda x:params(x)[2]-turn,seed)
    m,K,alpha=params(a)
    assert 0<a<1 and abs(alpha-turn)<M.mpf('1e-120')
    cn=lambda x:M.ellipfun('cn',x,m)
    def point(theta):
        x=2*K*theta/pi
        return a*cn(x),-a*(2*K/pi)*M.ellipfun('sn',x,m)*M.ellipfun('dn',x,m)
    theta=pi/(2*n)
    u0,v0=point(theta-turn)
    u1,v1=point(theta)
    initial=[u0,u1,v0,v1]
    u,v=[],[]
    invariant=a*a*(1-c*c/(1+a*a))
    for _ in range(n):
        u.append(u1)
        v.append(v1)
        assert abs(u0*u0+u1*u1-2*c*u0*u1+u0*u0*u1*u1-invariant)<M.mpf('1e-119')
        u0,u1,v0,v1=(u1,2*c*u1/(1+u1*u1)-u0,
                      v1,2*c*(1-u1*u1)/(1+u1*u1)**2*v1-v0)
    error=max(abs(x-y)for x,y in zip(initial,[u0,u1,v0,v1]))
    assert error<M.mpf('1e-118')
    obstruction=sum(y*x*x for x,y in zip(u,v))
    # Check the angular derivative by differentiation of a cyclic potential.
    def primitive(phase):
        return sum((a*cn(2*K*(phase+j*turn)/pi))**3/3 for j in range(n))
    dp=M.diff(primitive,theta)
    assert abs(obstruction-dp)<M.mpf('1e-118')
    if n%2:
        assert obstruction<-M.mpf('1e-96')
    else:
        assert abs(obstruction)<M.mpf('1e-118')
    print('%d/%d'%(p,n),'amplitude',M.nstr(a,10),'quadratic obstruction',M.nstr(obstruction,10))

for n,p in [(13,2),(19,3),(27,4),(47,7),(20,3),(58,9)]:
    cycle(n,p)
print('Four odd cycles and two even controls checked.')
