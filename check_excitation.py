"""Numerical cross-checks for excitation.tex. Requires NumPy and SciPy.
Run python check_excitation.py (without -O). Finite checks do not prove limits.
"""
import numpy as np
from numpy.linalg import norm, eigvalsh, solve, svd
from scipy.linalg import expm
from scipy.integrate import solve_ivp
from itertools import combinations

rng = np.random.default_rng(25122026)


def gram_loss(T):
    D = np.eye(len(T)) - T.T @ T
    return (D + D.T) * 0.5


def adaptive(blocks, k=1, threshold=.25):
    """Yield exclusive endpoint, lengths and score for every completed pair."""
    I = np.eye(len(blocks[0]))
    T, previous, start, prevsize = I, None, 0, 0
    for end, B in enumerate(blocks, start=1):
        T = (I - B / 2) @ T
        if eigvalsh(gram_loss(T))[k] >= threshold:
            if previous is not None:
                score = eigvalsh(gram_loss(T @ previous))[:k].sum()
                yield end, prevsize, end - start, score
            previous, T, start, prevsize = T, I, end, end - start


def riccati(blocks):
    I = np.eye(len(blocks[0]))
    Q = np.zeros_like(I)
    for B in reversed(blocks):
        Q = B + solve(I + Q @ B, Q)
    return Q


def continuous_test():
    # Independent backward Riccati integration on noncommuting pulses,
    # comparing to the propagator identity and the discrete cost.
    worst = 0
    for n in (2, 3, 5):
        I = np.eye(n)
        for N in (1, 2, 4, 9):
            T = I
            pulses, blocks = [], []
            for j in range(N):
                B = np.zeros_like(I)
                for mass in rng.dirichlet(np.ones(1 + j % 3)):
                    X = rng.normal(size=(n, 1 + j % n))
                    H = X @ X.T * (mass / norm(X, 'fro')**2)
                    pulses.append(H)
                    T = expm(-H) @ T
                    B += H
                blocks.append(B)
            P = np.zeros(n*n)
            for H in reversed(pulses):
                def rhs(t, y):
                    A = y.reshape(n, n)
                    return (H - A @ H @ A).ravel()
                sol = solve_ivp(rhs, [0, 1], P, method="DOP853",
                                atol=2e-14, rtol=2e-12)
                assert sol.success
                P = sol.y[:, -1]
            R = solve(I + T.T @ T, gram_loss(T))
            worst = max(worst, norm(P.reshape(n, n) - R))
            Q = riccati(blocks)
            assert eigvalsh(Q - R/3)[0] >= -1e-11
            assert eigvalsh(3*R - Q)[0] >= -1e-11
    assert worst < 2e-10
    print(f"12 Riccati comparisons, largest residual {worst:.3g}")


def pair_test():
    for n in range(2, 8):
        I = np.eye(n)
        for _ in range(60):
            X, Y = rng.normal(size=(2, n, 2))
            B, E = [Z @ Z.T / norm(Z, 'fro')**2 for Z in (X, Y)]
            T = (I - E/2) @ (I - B/2)
            D = gram_loss(T)
            assert eigvalsh(D - 3*(B+E)/8)[0] >= -1e-12
            assert eigvalsh(2*(B+E)-D)[0] >= -1e-12
            vals = eigvalsh(D)
            sig = svd(T, compute_uv=False)
            for k in range(1, n):
                # Form the exterior power directly from minors.
                ix = list(combinations(range(n), k))
                W = np.array([[np.linalg.det(T[np.ix_(a,b)]) for b in ix]
                              for a in ix])
                lead = svd(W, compute_uv=False)[0]
                assert abs(lead - sig[:k].prod()) < 1e-11
                loss, score = 1-lead**2, vals[:k].sum()
                assert score/k-1e-11 <= loss <= score+1e-11
    print("360 double-block comparisons and 1260 exterior-power checks passed")


def stress_test():
    # The 3-axis sequence defeats all two-step least-eigenvalue tests.
    n = 3
    letters = [np.outer(v, v) for v in np.eye(n)]
    blocks = [P for j in range(7) for P in letters for _ in range(3**j)]
    assert max(eigvalsh(A+B)[0] for A,B in zip(blocks, blocks[1:])) == 0
    scores = list(adaptive(blocks))
    assert min(s[-1] for s in scores) >= .75-1e-12
    print(f"3-axis: {len(blocks)} blocks, raw score 0, "
          f"{len(scores)} adaptive pairs, total {sum(s[-1] for s in scores):.6g}")
    # Rank d: exactly n-d active axes. The first test with a converging
    # sum is not used as a finite certificate of convergence.
    for n in range(2, 8):
        for d in range(n):
            seq = [np.outer(v, v) for v in np.eye(n)[:n-d]] * 15
            for k in range(1, n):
                pairs = list(adaptive(seq, k))
                if k < d:
                    assert not pairs
                elif k == d:
                    assert pairs and all(abs(p[-1]) < 1e-13 for p in pairs)
                else:
                    # Some adjacent pairs may miss an axis when k is large.
                    # In this cyclic example the score is positive.
                    assert pairs and all(p[-1] > .74 for p in pairs)
    # One singular step erases the only survivor.
    assert norm((np.eye(2)-np.diag([1.,0.])) @ np.array([1.,0.])) == 0
    assert np.exp(-1) > 0
    print("All diagonal rank cases in dimensions 2 through 7 passed")


def perturbation_test():
    largest = 0.
    for trial in range(150):
        n, p = 2 + trial % 4, 1 + trial % 3
        A = B = np.eye(n)
        energy = 0
        for j in range(8):
            F = rng.normal(size=(n,p)) * 10**rng.uniform(-1.5, .5)
            e = rng.normal(size=F.shape) * 10**rng.uniform(-5, -.5)
            G = F + e
            A = expm(-F @ F.T) @ A
            B = expm(-G @ G.T) @ B
            energy += norm(e, 2)**2
            largest = max(largest, norm(A-B, 2)/np.sqrt(energy))
    assert largest <= np.sqrt(2) + 1e-10
    print(f"1200 propagator bounds, largest observed ratio {largest:.6g}")
    # Test transverse excitation with a slowly moving rank-k plane.
    for k in (1,2,3):
        n, m, N = 4, 200, 3000
        I = np.eye(n)
        def plane(j):
            R = I.copy()
            a = np.log(1.+j)
            R[0,0] = R[-1,-1] = np.cos(a)
            R[0,-1], R[-1,0] = np.sin(a), -np.sin(a)
            return R[:,:k]
        V = plane(m)
        X = V.copy()
        drift = 0
        for j in range(m, N):
            P = V @ V.T
            V = plane(j+1)
            drift += norm(V @ V.T-P, 2)**2
            X = (P+np.exp(-1)*(I-P)) @ X
        lower = 1-2*np.sqrt(drift/(np.exp(2)-1))-drift
        assert svd(X, compute_uv=False)[-1]**2 >= lower > .9
    print("Moving subspace check passed for ranks 1, 2, 3 in dimension 4")


def optimal_test():
    from scipy.special import expit
    from scipy.optimize import brentq
    from scipy.integrate import quad

    def quotient(signals, lo, hi, eps=1.e-4):
        # Compute centered differences using only the original equation.
        def endpoint(h):
            def rhs(r, state):
                F, E = signals(r)
                G = F + h*E
                return (-G @ G.T @ state.reshape(2, 2)).ravel()
            sol = solve_ivp(rhs, (lo, hi), np.eye(2).ravel(),
                            method="DOP853", rtol=1e-11, atol=2e-13)
            assert sol.success
            return sol.y[:, -1].reshape(2, 2)
        mass = quad(lambda r: norm(signals(r)[1], 2)**2,
                    lo, hi, epsabs=2.e-10, limit=200)[0]
        return norm(endpoint(eps)-endpoint(-eps), 2)/(2*eps*np.sqrt(mass))

    def diagonal(r):
        p = expit(r)
        F = np.diag([p,1-p])/np.sqrt(2.)
        E = np.sqrt(p*(1-p))*np.array([[0.,1.],[1.,0.]])
        return F,E

    M = quotient(diagonal, -16., 16.)
    print(f"Two-channel ratio {M:.9f}, optimum {np.sqrt(np.e/2):.9f}")
    assert abs(M-np.sqrt(np.e/2)) < 1.e-6

    def D(z):
        return (1+z+np.sqrt((1-z)**2+z))/2

    z = brentq(lambda z: 1-2*D(z)+.25*np.log((D(z)-z)/(D(z)-1)),
               1.e-7, 1.-1.e-7)
    d = D(z)
    sharp = np.sqrt(d*(1-z)+z/4*np.log((d-z)/(d-1)))
    lo, hi = 1.e-6, 1-z-1.e-6
    def ab(r):
        return 1-r, d-z/(4*(d-1+r))
    def fg(r):
        return np.array([1.,np.sqrt(z)/(2*(d-1+r))])/np.sqrt(2)
    def frames(r, y):
        a, b = fg(r)
        F = solve(y.reshape(2,2).T, [a,b])
        return np.outer(F,[-a,b]).ravel()
    a, b = ab(lo)
    X0 = np.linalg.cholesky([[a,np.sqrt(z)],[np.sqrt(z),b]]).T
    sol = solve_ivp(frames, (lo,hi), X0.ravel(), dense_output=True,
                    rtol=2.e-13, atol=1.e-15, method="DOP853")
    assert sol.success
    def planar(r):
        X = sol.sol(r).reshape(2,2)
        F = solve(X.T, fg(r))
        V = X @ fg(r)[::-1]
        return F[:,None], V[:,None]
    ratio = quotient(planar, lo, hi)
    print(f"Single-channel ratio {ratio:.9f}, optimum {sharp:.9f}, z={z:.9f}")
    assert sharp-2.e-5 < ratio < sharp+1.e-7


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Run without -O so that assertions are active")
    continuous_test()
    pair_test()
    stress_test()
    perturbation_test()
    optimal_test()
