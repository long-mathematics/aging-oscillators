"""Python 3. No dependencies for the rational certificate. --test adds SciPy checks."""
from fractions import Fraction as F
from math import isqrt, factorial
import sys

# t=400*u**2. K(f)(t)=integral_t^infty (v-t)q(v)f(v)dv.
# K^n 1=exp(-nu)P_n(u). R_n(P)=exp(nu) integral_u^infty exp(-nz)P(z)dz.
def tail(p,n):
    a=[0]*(len(p)+1)
    for i in reversed(range(len(p))):
        a[i]=F(p[i]+(i+1)*a[i+1],n)
    return a[:-1]

P=[[1]]
D=[[0]]
for n in range(1,17):
    p=P[-1]
    a=tail([0,0,0]+p,n)
    b=tail([0]+p,n)
    c=[320000*(x-y) for x,y in zip(a,[0,0]+b)]
    assert c[-1]==0 and min(c)>=0
    P.append(c[:-1])
    D.append([800*x for x in b]) # -d(K^n 1)/dt, exponential removed

def poly(p,x):
    v=F(0)
    for c in reversed(p):
        v=v*x+c
    return v

S=10**40
def down(x):
    return F((x*S)//1,S)
def up(x):
    return -down(-x)

def bounds(t):
    k=isqrt(int(F(t)*S*S/400))
    l,h=F(k,S),F(k+1,S)
    assert 0<l<h<20
    # successive omitted terms have ratio < 1/2
    E=[F(1,factorial(i)) for i in range(121)]
    el=down(1/(poly(E,h)+2*h**121/factorial(121)))
    eh=up(1/poly(E,l))
    assert el>0
    def term(p,n):
        return down(poly(p,l)*el**n),up(poly(p,h)*eh**n)
    mass=term(P[1],1)[1]
    assert mass<F(3,2)
    # K^n1 <= mass^n/n!; from n>=2 also use positivity K.
    # Exact remainder after n has sign (-1)^(n+1) for b by the
    # integral resolvent series if subsequent terms decrease.
    # For n>=1, K^(n+1)1 <= K^n1 * mass/(n+1) by inserting a point
    # into an ordered simplex (splitting a gap reduces its weight).
    def bracket(arr,sign):
        a=b=F(0)
        for n,p in enumerate(arr):
            L,H=term(p,n)
            if sign>0: a+=L; b+=H
            else: a-=H; b-=L
            if n==15: old=(a,b)
            sign=-sign
        return min(old[0],a),max(old[1],b)
    # D_n=integral q K^(n-1)1, decreasing for n>=2.
    return bracket(P,1),bracket(D,-1)

for t,lo,hi in [('144700','-0.006975913337','-0.006975913336'),
                ('144892.90575','-2.001e-10','-2.000e-10'),
                ('144892.90576','1.615e-10','1.617e-10')]:
    (a,b),(c,d)=bounds(t)
    assert F(lo)<a<=b<F(hi) and c>0
    print(t,'b in',lo,hi,'   derivative ~',float(c))
    if t=='144700':
        print('terminal velocity ~',float(-F(35,10000)*a))
print('Rational certificate passed.')

if '--test' in sys.argv:
    import numpy as np
    from scipy.special import jv,jn_zeros,gamma
    from scipy.integrate import quad,solve_ivp
    from scipy.optimize import brentq
    j=jn_zeros(0,1)[0]
    C=quad(lambda s:s*s*np.exp(-2*s)*jv(0,np.exp(-s))**2,-np.log(j),60,
           epsabs=1e-14,epsrel=1e-13)[0]/(j*j*jv(1,j)**2)
    def root(d):
        a=1-d
        nu=d/(2*a)
        z=brentq(lambda z:jv(nu,z),.1,5)
        return np.expm1(-d/a*np.log(a*z))/d
    assert abs((root(1e-5)-root(-1e-5))/2e-5-C)<1e-8
    print('first cutoff coefficient',C)
    # Direct integration in physical time, independently of the polynomial series.
    def zero(t,Y): return Y[0]
    zero.terminal=True
    sol=solve_ivp(lambda t,Y:[Y[1],-np.exp(-np.sqrt(t)/20)*Y[0]],
        (4e6,1e5),[1.,0.],events=zero,method='DOP853',max_step=1000,
        rtol=1e-12,atol=1e-16)
    t=sol.t_events[0][0]
    assert 144892.90575<t<144892.90576
    print('backward root',t,'bounded limit at slope -.0035',-.0035/sol.y[1,-1])
    # Independently propagate both terminal columns in the exact variable y.
    # rows of Y are X and X_s, vectorized here as a 2 by 2 matrix.
    for p in [.5,1,2]:
        m=1/p
        for r in [5.,7.,9.]:
            d=(m-1)/r
            lam=np.exp(r)/(m*r**(m-1))
            Z=lam*gamma(1+m)
            a=1-d; nu=d/(2*a)
            def col(v):
                th=Z-np.pi/4-v*np.pi/2
                return np.sqrt(2*a/np.pi)*gamma(1+v)*(2*a)**v*np.array([np.cos(th),np.sin(th)])
            b=col(nu)
            c=(col(-nu)-b)/d if d else (np.euler_gamma-np.log(2))*b+np.pi/2*np.array([-b[1],b[0]])
            target=np.column_stack([b,c])
            assert abs(np.linalg.det(target)-1)<1e-10
            # u=t/lambda, use x,x_t physical, start far in the tail.
            end=(r+35)**m
            L=np.exp(r)
            init=np.array([[L**.5,(lam*(end-r**m))/L**.5],[0,L**-.5]])
            def rhs(u,Y):
                X,V=Y.reshape(2,2)
                return lam*np.r_[V,-np.exp(-2*u**p)*X]
            result=solve_ivp(rhs,(end,0),init.ravel(),method='DOP853',rtol=2e-11,atol=1e-13)
            assert result.success
            err=np.max(abs(result.y[:,-1].reshape(2,2)-target))
            print('p,r,max entry error,r^2 times error',p,r,err,r*r*err,flush=True)
            assert r*r*err<6
    # A genuinely varying order: d(y)=1/4+sin(log(1+y))/8.
    def logR(y):
        z=np.log1p(y)
        return y/4+((1+y)*(np.sin(z)-np.cos(z))+1)/16
    for r in (5.,8.,11.):
        d=.25+.125*np.sin(np.log1p(r))
        a=1-d; nu=d/(2*a)
        lam=np.exp(r-logR(r))
        Z=lam*quad(lambda y: np.exp(logR(y)-y),0,100,epsrel=1e-13,epsabs=1e-13)[0]
        b=col(nu)
        target=np.column_stack([b,(col(-nu)-b)/d])
        def tau(y):
            return np.exp(logR(y)-logR(r))
        # Work in s for the terminal data but integrate with respect to y.
        end=r+35
        init=np.array([[1.,quad(tau,r,end)[0]],[0.,1.]])
        def rhs_y(y,Y):
            X,V=Y.reshape(2,2)
            return tau(y)*np.r_[V,-np.exp(2*(r-y))*X]
        result=solve_ivp(rhs_y,(end,0),init.ravel(),method='DOP853',rtol=2e-12,atol=1e-14)
        assert result.success
        ref=np.diag(np.exp([r/2,-r/2]))@result.y[:,-1].reshape(2,2)
        print('varying order r,delta,error,det',r,d,np.max(abs(ref-target)),np.linalg.det(ref))
        assert abs(np.linalg.det(ref)-1)<1e-6
