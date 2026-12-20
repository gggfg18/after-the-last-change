"""Finite oscillator checks of M-P. No claim of local QFT in a cutoff oscillator."""
import numpy as np

n = 16
ann = np.diag(np.sqrt(np.arange(1, n)), 1)
H = np.arange(n)
vac = np.eye(n)[:, 0]
q = ann + ann.T
p = 1j * (ann.T - ann)


def expi(A, t=1):
    d, U = np.linalg.eigh(A)
    return (U * np.exp(1j*t*d)) @ U.conj().T


def kraus(A):
    W = expi(A, .5)
    return [(W + s*1j*W.conj().T)/2 for s in (-1, 1)]


f, g = .32*q, .13*q+.21*p
K = kraus(f)
joint = np.array([[np.linalg.norm(y @ x @ vac)**2 for y in kraus(g)] for x in K])
corr = np.array([-1,1]) @ joint @ np.array([-1,1])
expected = (expi(g-f)[0,0]-expi(g+f)[0,0]).real/2
assert abs(corr-expected) < 1e-12
for ops in [K, [x.conj().T for x in K]]:
    assert np.allclose(sum(x.conj().T @ x for x in ops), np.eye(n), atol=1e-13)
energy = sum(H @ abs(x @ vac)**2 for x in K)
assert abs(energy-.32**2/4) < 1e-12
print("M N  sequential correlation, field energy", corr, energy)

X = np.array([[0,1],[1,0]])
Y = np.array([[0,-1j],[1j,0]])
# a=5q, b=4p. The single-excitation amplitudes 5 and -4 cancel to 1.
A, B = np.kron(Y,5*q), np.kron(-X,4*p)


def run(m, t):
    U = np.eye(2*n, dtype=complex)
    peak = 0.
    for _ in range(m):
        for generator in (A, B):
            for frac in (.25,.5,.75,1.):
                V = expi(generator, frac*t/m) @ U
                E = np.tile(H,2) @ abs(V[:,0])**2
                peak = max(peak,E)
            U = V
    L0, L1 = U[:n,:n], U[n:,:n]
    Kplus = (L0+L1)/np.sqrt(2)
    effect = Kplus.conj().T @ Kplus
    assert np.linalg.norm(L1[:,0]/t + q @ vac) < .001
    assert np.linalg.norm((effect[:,0]-.5*vac)/t + 5*q @ vac) < .001
    return E/t**2, peak/t**2


single, split = run(1,.0001), run(10,.0001)
assert abs(single[0]-1)<.001 and abs(split[0]-1)<.001
assert abs(single[1]-25)<.001 and abs(split[1]-1.4**2)<.001
print("O P  final and sampled peak energies / t^2", single, split)

# Q2: bounded sine coupling in a finite oscillator.
T=(expi(f)-expi(f,-1))/(2j)
C=(expi(f)+expi(f,-1))/2
for angle in (.1,.2,.3):
    U=expi(np.kron(-Y,T),angle)
    res=U.conj().T@np.kron(X,np.eye(n))@U
    th=(expi(T,2*angle)-expi(T,-2*angle))/(2j)
    assert np.linalg.norm(res[:n,:n]-th)<1e-11
    E=np.tile(H,2)@abs(U[:,0])**2
    assert abs(E-angle**2*.32**2*np.linalg.norm(C[:,0])**2)<1e-10
for width in (0.01,1,100):
    for budget in (.001,.1,10):
        for tau in (1e-4,.1,10):
            b=min(width,1/tau); z=min(.5,budget/b)
            state=np.sqrt([1-z,z]); shifted=state*np.exp(-1j*tau*np.array([0,b]))
            d=np.linalg.eigvalsh(np.outer(state,state)-np.outer(shifted,shifted.conj()))[-1]
            bound=tau*min(b,np.sqrt(b*budget))
            assert .4*bound<d<=bound+1e-13
print("Q: bounded sine and 27 joint energy-bandwidth regimes OK")
