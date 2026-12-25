"""Independent exact identities and numerical stress tests for the two matrix notes."""
import numpy as np
import sympy as sp
from scipy.linalg import expm
from scipy.integrate import solve_ivp, quad_vec
from scipy.special import jn_zeros
from scipy.optimize import brentq

def exact_rotation():
    u = sp.symbols("u", positive=True)
    L, q = sp.log(u), 1/u
    a, b = 2*q/L**2, q/L
    J = sp.Matrix([[0, -1], [1, 0]])
    C = sp.Matrix([[a+a.diff(u)-a*a+b*b, -b-b.diff(u)+2*a*b],
                   [-b-b.diff(u)+2*a*b, q]])
    # Differentiate in the rotating basis without assuming the spring equation.
    f = sp.exp(2/L)*sp.Matrix([1, 0])
    def inertial(g):
        return g.diff(u) + b*J*g
    assert sp.simplify(inertial(inertial(f))+inertial(f)+C*f) == sp.zeros(2, 1)
    D = sp.diag(L, 1)
    target = sp.Matrix([[2, -1], [-1, 1]])
    for i, M in enumerate((C, 2*C-inertial(C)+b*C*J), 1):
        limit = (D*M*D/q).applyfunc(lambda v: sp.limit(v, u, sp.oo))
        assert limit == i*target
    print("Rotating solution and both strict-sign limiting matrices verified exactly")

def rot(theta):
    c, s = np.cos(theta), np.sin(theta)
    return np.array([[c, -s], [s, c]])

def sample_windows():
    # In clock L=log log t. Use the eigenvalues of the actual model.
    def matrices(L):
        q = np.exp(-L)
        a, b = 2*q/L**2, q/L
        au, bu = -a*q*(1+2/L), -b*q*(1+1/L)
        C = np.array([[a+au-a*a+b*b, -b-bu+2*a*b],
                      [-b-bu+2*a*b, q]])/q
        R = rot(np.log(L))
        return np.stack((np.diag(np.linalg.eigvalsh(C)), R@C@R.T))
    for j in [5, 8, 11]:
        # Integrate the third angle concurrently to avoid subtracting huge phases.
        def derivative(L, z):
            D = matrices(L)[0]
            R = rot(z[0])
            return np.r_[np.exp(L)/L**2, (R@D@R.T).ravel()]
        m, err = quad_vec(matrices, j, j+2)
        z = solve_ivp(derivative, (j, j+2), np.zeros(5), method="DOP853",
                      rtol=2e-9, atol=1e-10)
        assert z.success
        eig = np.r_[np.linalg.eigvalsh(m)[:,0],
                    np.linalg.eigvalsh(z.y[1:,-1].reshape(2,2))[0]]
        print("Double windows", j, eig)
        assert np.all((eig[:2] > 0) & (eig[:2] < 6/j**2))
        assert eig[2] > .75
    # A false single-window test and a singular inverse-cost trap.
    P, Q = np.diag([1., 0.]), np.diag([0., 1.])
    assert np.linalg.norm(expm(-Q)@expm(-P)-np.exp(-1)*np.eye(2)) < 1e-14
    assert np.linalg.eigvalsh(P+Q)[0] == 1
    delta = np.array([0., 1.])
    assert delta @ np.linalg.pinv(P) @ delta == 0 and np.linalg.norm(P@delta-delta) == 1

def compare_flows():
    # Piecewise rank-one pulses with abrupt changes, weak surviving direction.
    # Exact exp of the full (x/t,x') dynamics, compared with two first order flows.
    f = np.zeros(2)
    v = np.array([1., 0.])
    y, z = v.copy(), v.copy()
    I = np.eye(2)
    cache = {}
    for j in range(1, 401):
        mass = np.zeros((2, 2))
        for dt, rate, shift in ((.02, .22, 1), (.98, .18, -1)):
            R = rot(np.log1p(j)+shift/(j+1))
            H = R @ np.diag([0., rate]) @ R.T
            mass += dt*H
            full = np.block([[-I, I], [-H, np.zeros_like(I)]])
            f, v = (expm(dt*full) @ np.r_[f,v]).reshape(2,2)
            y = expm(-dt*H) @ y
        z = expm(-mass) @ z
        if j in (100, 400):
            cache[j] = np.linalg.norm([v,y,z], axis=1)
            print("Speed and both gradient norms, same data", j, cache[j])
    assert np.all(cache[400] > 1e-4)
    assert np.max(np.abs(cache[400]/cache[100]-1)) < .15

def run_profile(rate, b, cutoffs):
    # d=0, solve directly for X and X_s in fixed axes from infinity.
    # Integrate unitary evolution separately in rotating axes.
    J = np.array([[0., -1.],[1., 0.]])
    I = np.eye(2)
    B, C = np.diag(b), np.diag(np.sqrt(b))
    CI = np.diag(1/np.sqrt(b))
    def direct(v, Y):
        R = rot(rate*v)
        X, P = Y.reshape(2, 2, 4)
        return np.stack([P, -np.exp(-2*v)*R@B@B@R.T@X]).ravel()
    T = 21.
    data = np.block([[I, T*I], [np.zeros_like(I), I]])
    exact = solve_ivp(direct, (T, -max(cutoffs)), data.ravel(), method="DOP853",
                      rtol=3e-11, atol=3e-12, dense_output=True)
    assert exact.success
    # R^T U has constant skew term -rate*(C J C^-1+C^-1 J C)/2.
    skew = -.5*rate*(C@J@CI+CI@J@C)
    def transport(v, Z):
        return ((skew-1j*np.exp(-v)*B) @ Z.reshape(2, 2)).ravel()
    unit = solve_ivp(transport, (0, -max(cutoffs)), I.astype(complex).ravel(),
                     method="DOP853", rtol=3e-11, atol=3e-12, dense_output=True)
    assert unit.success
    maps = []
    for w in cutoffs:
        X, P = exact.sol(-w).reshape(2,2,4)
        R = rot(-rate*w)
        U = unit.sol(-w).reshape(2,2)
        A = U.conj().T@(np.exp(w/2)*C@R.T@X + 1j*np.exp(-w/2)*CI@R.T@P)
        maps.append(A)
        sympl = np.kron(-J, I)
        assert np.linalg.norm((A.conj().T@A).imag-sympl) < 3e-7
    return maps, exact

def connection():
    cutoffs = [2, 3, 4, 5, 6]
    b = np.array([1., 2.])
    factors = np.sqrt(2/np.pi)*np.exp(1j*(b-np.pi/4))
    analytic = np.hstack((np.diag(factors),np.diag(factors*(
                    np.euler_gamma+np.log(b/2)+1j*np.pi/2))))
    for rate in (0., 1.):
        maps, _ = run_profile(rate, b, cutoffs)
        ref = analytic if rate == 0 else maps[-1]
        errors = [np.linalg.norm(A-ref) for A in maps]
        print("Connection errors", rate, np.array(errors))
        assert max(np.exp(cutoffs)*errors) < 4
        if rate:
            assert np.linalg.norm(maps[-1]-analytic) > .1
    # A double threshold splits, and counting determinant sign alone misses it.
    for gap in (0., .0001):
        b = np.array([1., 1.+gap])
        _, exact = run_profile(0., b, [1.5])
        sample = lambda v: exact.sol(v).reshape(2,2,4)[0,:,:2]
        roots = np.array([brentq(lambda v: sample(v)[i,i],-1.,-.8) for i in range(2)])
        assert np.max(np.abs(roots-np.log(b/jn_zeros(0,1)[0]))) < 1e-9
        assert np.linalg.det(sample(-1.))*np.linalg.det(sample(-.8)) > 0
        print("Two final crossings counted with multiplicity", roots)

def finite_cost():
    # Two independent finite minimizations, using control variables so a
    # rank-deficient mass cannot be bypassed using a null-space increment.
    rng = np.random.default_rng(17)
    for n in (2, 4):
        for rank in (1, n):
            for length in (1, 5, 19):
                roots = []
                for j in range(length):
                    A = rng.normal(size=(n, rank))
                    roots.append(A/np.linalg.norm(A))
                # Forward stacked least squares in all controls.
                Z = np.zeros((n, rank*length))
                mats, rhs = [], []
                for j, A in enumerate(roots):
                    mats.append(A.T@Z)
                    rhs.append(A.T)
                    Z[:, j*rank:(j+1)*rank] = A
                full = np.vstack(mats)
                values = np.vstack(rhs)
                gram = values.T@np.linalg.solve(np.eye(length*rank)+full@full.T,values)
                # Eliminate the last control first.
                Q = np.zeros((n, n))
                for A in reversed(roots):
                    Q = A@A.T+Q-Q@A@np.linalg.solve(np.eye(rank)+A.T@Q@A,A.T@Q)
                assert np.linalg.norm(gram-Q) < 1e-11
                assert np.linalg.eigvalsh(Q)[-1] <= 2+1e-12
    print("Finite minimum via elimination and full least squares verified")

def crossing():
    # Two positive frequencies coincide at v=0 and exchange order.
    # Positive d, varying eigenbasis, integrable affine tail.
    delta = .25
    J = np.array([[0., -1.], [1., 0.]])
    def factors(v):
        C = np.diag([1.+.16*np.tanh(v), 1.-.16*np.tanh(v)])
        R = rot(.6*v)
        return R, C, np.linalg.inv(C)
    def ode(v, z):
        X, P = z.reshape(2, 2, 4)
        R, C, _ = factors(v)
        return np.stack([np.exp(delta*v)*P,
                -np.exp((delta-2)*v)*R@(C**4)@R.T@X]).ravel()
    def unit(v,z):
        R, C, CI = factors(v)
        G = .6*R@(J@C-C@J)@CI@R.T
        skew = .5*(G-G.T)
        return ((skew-1j*np.exp((delta-1)*v)*R@(C**2)@R.T)@z.reshape(2,2)).ravel()
    I = np.eye(2)
    T = 25.
    data = np.block([[I, np.expm1(delta*T)/delta*I], [np.zeros_like(I), I]])
    solve = lambda fun, start, z:solve_ivp(fun, (start,-7.), z.ravel(),
                            method="DOP853", rtol=3e-11, atol=3e-12, dense_output=True)
    exact = solve(ode, T, data)
    U = solve(unit, 0., I.astype(complex))
    assert exact.success and U.success
    maps = []
    for v in (-3.,-5.,-7.):
        R, C, CI = factors(v)
        X, P = exact.sol(v).reshape(2,2,4)
        a = np.exp(-v/2)*R@C@R.T@X+1j*np.exp(v/2)*R@CI@R.T@P
        Z = U.sol(v).reshape(2,2).conj().T@a
        assert np.linalg.norm((Z.conj().T@Z).imag-np.kron(-J,I)) < 5e-7
        maps.append(Z)
    errors = [np.linalg.norm(Z-maps[-1]) for Z in maps[:-1]]
    print("Internal frequency crossing, successive truncations vs W=7", errors)
    assert errors[1] < .1 and errors[0] < .5

if __name__ == "__main__":
    exact_rotation()
    sample_windows()
    compare_flows()
    connection()
    finite_cost()
    crossing()
