"""Numerical cross-checks. Run with Python 3, mpmath and SciPy. No local imports."""
import mpmath as mp
from math import pi, exp, cos, sin, ceil, log
from scipy.integrate import solve_ivp
from scipy.special import jv, gamma, jn_zeros

mp.mp.dps = 55
j = mp.besseljzero(0,1)
c = 1-mp.log(j)+mp.log(j)**2/2-1/(2*(j*mp.besselj(1,j))**2)
integral = mp.quad(lambda z:z*mp.log(z)**2*mp.besselj(0,z)**2,[0,1,j])
assert abs(c-integral/(j*mp.besselj(1,j))**2)<mp.mpf('1e-47')
print('C',mp.nstr(c,40))
# Forward integration of a normalized physical angle and log amplitude
# with log frequency y as time. At the end use affine continuation only
# to determine whether a further zero remains. Compare with the exact
# power model, including the regime in which an intercept fails.
for d in [0, 0.125, 0.5, 0.66, 2/3, 0.8]:
    lam=17.23
    a=1-d
    nu=d/(2*a)
    z=lam/a
    # Exact bounded solution in physical time, normalized at infinity.
    factor=gamma(1+nu)*(2/z)**nu
    b0=factor*jv(nu,z)
    v0=factor*jv(nu+1,z)
    # Lift by counting J_nu zeros from the endpoint.
    zeros=sum(float(mp.besseljzero(nu,i))<z for i in range(1,40))
    phi=mp.atan2(v0,b0)
    phi=float(phi+2*mp.pi*mp.nint((zeros*mp.pi-phi)/(2*mp.pi)))
    for psi in [0.,-1.1,0.91,pi/2]:
        def ode(y,w):
            f=lam*exp(-a*y)
            return -f+sin(w[0])*cos(w[0]), -cos(2*w[0])/2
        res=solve_ivp(ode,(0,32/a),[psi,0.],method='DOP853',
                      rtol=2e-13,atol=1e-14,max_step=.08)
        angle,rho=res.y[:,-1]
        slope=sin(angle)*exp(rho-16/a)
        exact=b0*sin(psi)-v0*cos(psi)
        assert res.success and abs(slope-exact)<1e-8
        assert ceil((phi-psi)/pi)==round(-angle/pi)
    print('angle and slope passed',d)
# Explicit reversal pair. h is slightly above a J1 root for p=1.
# Check the p=1/2 slope by a forward solve, the p=1 late crossing
# by the limiting affine formula (the exponentially small remainder is
# immaterial here). Diagnostic, not an interval proof.
for h0 in jn_zeros(1,3):
    h=h0+1e-6
    def deriv(y,w):
        return 2*h*h*y*w[1],-2*h*h*y*exp(-2*y)*w[0]
    def zero(y,w):
        return w[0]
    sol=solve_ivp(deriv,(0,40),[1.,0.],method='DOP853',events=zero,
                  rtol=1e-12,atol=1e-14,max_step=.03)
    assert sol.success and sol.y[0,-1]*sol.y[1,-1]>0
    last=h*h*sol.t_events[0][-1]**2
    H=mp.mpf(float(h))
    t=H*(mp.log(H/2)+mp.euler-mp.pi*mp.bessely(1,H)/(2*mp.besselj(1,H)))
    assert t>100*last
    print('reversal h, last at p=1/2, affine crossing at p=1',h,last,float(t))
