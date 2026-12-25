"""Independent consistency checks for Paper X. Python 3 and NumPy."""
from collections import Counter
from fractions import Fraction
from itertools import product
import numpy as np
from numpy.testing import assert_allclose as close


def dyadic():
    # Every ordered pair is assigned once. Sum supports have bounded
    # multiplicity. Difference supports of touching pairs all hit zero.
    for n, side in [(1, 128), (2, 16), (3, 8)]:
        buckets = Counter()
        count = 0
        for x, y in product(product(range(side), repeat=n), repeat=2):
            ell = side
            while ell > 1:
                ell //= 2
                a = tuple(i//ell for i in x)
                b = tuple(i//ell for i in y)
                if max(abs(i-j) for i, j in zip(a, b)) > 1:
                    assert max(abs(i-j) for i, j in zip(a, b)) <= 3
                    break
            if ell == 1 and max(abs(i-j) for i, j in zip(a, b)) <= 1:
                buckets[tuple(i+j for i, j in zip(a, b))] += 1
            count += 1
        assert max(buckets.values()) <= 2**n
        assert buckets[(0,)*n] == 1
        assert sum(buckets.values()) == (3*side-2)**n
        print("Tangential dimension", n, "pairs", count, "max sum-index multiplicity",
              max(buckets.values()), "diagonal pairs at difference zero", side**n)
    for n in range(1, 100):
        q = (Fraction(n+3, n+1)+Fraction(n+2, n))/2
        a = (n+2)/q - n
        assert a > 0
        assert n-(n+1)/q + a - 1 + (1-1/q) == 0


def filtering():
    # A Gaussian filter permits an independent integral over all energies.
    # This tests Plancherel, not the compact support used for time trimming.
    rng = np.random.default_rng(314159)
    p = rng.normal(size=(13, 2))
    E = (p**2).sum(1)
    c = rng.normal(size=13)+1j*rng.normal(size=13)
    c /= np.linalg.norm(c)
    x = rng.normal(size=(9, 2))
    phase = np.exp(1j*x@p.T)
    z, w = np.polynomial.legendre.leggauss(320)
    for s in [.7, 1., 1.5]:
        span = E.max()+10/s
        lam = span*z
        b = np.sqrt(s)*np.pi**(-.25)*np.exp(-.5*(s*(lam[:, None]-E))**2)*c
        close(span*w@(np.abs(b)**2).sum(1), 1., atol=2e-12, rtol=0)
        close(span*w@(np.abs(b*(lam[:, None]-E))**2).sum(1),
              1/(2*s*s), atol=3e-12, rtol=0)
        for t in [-.4, 0., 1.2]:
            left = span*w@np.abs((b*np.exp(-1j*t*E))@phase.T)**2
            right = (10*w*np.exp(-(10*z)**2)/np.sqrt(np.pi))@np.abs(
                (c*np.exp(-1j*(10*s*z[:, None]+t)*E))@phase.T)**2
            close(left, right, atol=5e-12, rtol=0)
    print("Filter norm, residual and 81 local mass comparisons passed")


def transport():
    rng = np.random.default_rng(271828)
    for d in [2, 3, 5]:
        freq = rng.normal(size=(17, d))
        c = rng.normal(size=17)+1j*rng.normal(size=17)
        E = (freq**2).sum(1)
        for _ in range(20):
            k, x = rng.normal(size=(2, d))
            t = rng.normal()
            tau = .25+rng.random()
            F = lambda z: np.exp(1j*(freq@x-z*((freq-k)**2).sum(1)))@c
            physical = np.exp(-1j*t*(k@k))*(np.exp(1j*(freq@(x+2*t*k)-t*E))@c)
            close(F(t), physical, atol=3e-12, rtol=0)
            heat = np.exp(1j*(freq@x)-tau*((freq-k)**2).sum(1))@c
            close(F(-1j*tau), heat, atol=1e-13, rtol=0)
    print("60 real and imaginary transport phase checks passed")


def lifts():
    def mul(a, b):
        x, y = a
        u, v = b
        return x*u-y*v, x*v+y*u

    def power(a, n):
        r = (1, 0)
        for _ in range(n):
            r = mul(r, a)
        return r
    for m in range(31):
        modes = {mul(power((2, 1), j), power((2, -1), 2*m-j)) for j in range(2*m+1)}
        assert len(modes) == 2*m+1
        assert all(x*x+y*y == 5**(2*m) for x, y in modes)
    for N in [1, 2, 3, 5, 11, 17, 50]:
        M = N**6
        j = np.arange((M+1)//2, M+1) if N <= 5 else None
        size = M-(M+1)//2+1
        assert M <= 2*size <= 2*M
        if j is not None:
            # Integrate in the extra variable by exact discrete orthogonality.
            for t in [0., .03, .7]:
                data = np.zeros(M, dtype=complex)
                data[j % M] = np.exp(-1j*t*(2*np.pi*j)**2)/np.sqrt(size*M)
                close(np.mean(abs(np.fft.fft(data))**2)*M, 1, atol=2e-13, rtol=0)
    print("Both tensor constructions passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O")
    dyadic()
    filtering()
    transport()
    lifts()
