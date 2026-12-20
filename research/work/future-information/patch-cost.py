"""附录 B 的有限核验，只需 Python 与 NumPy，不联网。"""
from math import ceil, cos, exp, expm1, log, pi, sin, sqrt
import numpy as np


def entropy(p):
    x = np.asarray(p)
    return float(-np.sum(x[x > 0] * np.log(x[x > 0])))


def binary(x):
    assert 0 <= x <= 1
    return entropy([x, 1-x])


def eigenvalues(a):
    return np.linalg.eigvalsh((a + a.conj().T) / 2)


def energy(a, h):
    return np.trace(a @ h).real


def checks_matrix():
    """有限 Gibbs 系统的 (B3) 和 (B5)，含选择、非幺正及固定相互作用。"""
    rng = np.random.default_rng(202613)
    dim, beta = 5, 1.25
    h = np.diag([0., 0.2, 0.6, 1.1, 2.1])
    p0 = np.exp(-beta*np.diag(h))
    p0 /= sum(p0)
    eq = np.diag(p0)

    def array(n):
        return rng.normal(size=(n, dim)) + 1j*rng.normal(size=(n, dim))

    def unitary(mat):
        return np.linalg.qr(mat)[0]

    m = array(dim)
    v = 0.04*(m + m.conj().T)
    spread = float(np.ptp(eigenvalues(v)))
    e, q = np.linalg.eigh(h + v)
    cases = 0
    for _ in range(20):
        kraus = np.split(unitary(array(3*dim)), 3)
        for ops in (kraus, kraus[:1], [unitary(array(dim))]):
            output = sum(a @ eq @ a.conj().T for a in ops)
            p = np.trace(output).real
            rho = output/p
            c = eigenvalues(sum(a @ a.conj().T for a in ops))[-1]
            # 在标准纯化上，左边是输出能量，右边由输入和选择效应共同决定。
            right = sum(energy(eq @ a.conj().T @ a, h) for a in ops) / p
            w = energy(rho, h) - right
            bound = beta*w + log(c/p)
            assert bound >= -1e-11
            for t in (0, 0.1, 0.75, 33.0):
                u = (q * np.exp(-1j*e*t)) @ q.conj().T
                evolved = u @ rho @ u.conj().T
                wt = energy(evolved, h) - right
                assert abs((wt-w) - energy(rho-evolved, v)) < 1e-11
                assert wt <= w + spread + 1e-11
                basis = unitary(array(dim))
                actual = np.diag(basis.conj().T @ evolved @ basis).real
                ref = np.diag(basis.conj().T @ eq @ basis).real
                div = sum(actual*np.log(actual/ref))
                assert div <= beta*wt + log(c/p) + 1e-11
                cases += 1
            # 给含指标寄存器的纯化制备 (B4) 作独立熵检查。
            reduced = np.array([[np.trace(a @ eq @ b.conj().T)/p for b in ops]
                                for a in ops])
            k = eigenvalues(sum(a.conj().T @ a for a in ops))[-1]
            entropy_cost = entropy(eigenvalues(reduced))
            assert beta*w + entropy_cost + log(k/p) >= -1e-11
    print("B3-B5 finite measurement checks", cases)


def wavepacket(d):
    """对整个窄带应用上界。用平滑谱包的求积核验缩放。"""
    beta, w, width = 2*pi, 1/d, d**-4
    x, wx = np.polynomial.legendre.leggauss(80)
    shape = np.exp(-2/(1-x*x))*wx
    shape /= sum(shape)
    nbar = float(sum(shape / np.expm1(beta*(w + width*x))))
    assert 1/expm1(beta*(w+width)) <= nbar <= 1/expm1(beta*(w-width))
    p = 1/(1+nbar)
    m = (d-1)/2
    # 两种选择，按未重置的搭档平均占据 0 或 nbar。
    errors = []
    for partner in (0, nbar):
        count = (1+2*nbar)*(m+partner) + 2*nbar
        rem = width*count
        abs_l = w*(m+partner) + rem
        signed = w*(m-partner)
        err = 4*pi*d*rem
        assert abs_l < 1 and err < 0.5
        cost = -log(p) if not partner else log(1+nbar) + nbar*log(1+1/nbar)
        info = log(d) - binary(err) - err*log(d-1)
        assert info <= beta*(signed+rem) + cost
        errors.append(err)
    cutoff = ceil(2*d*log(d))
    tail = exp(-cutoff*log(1+1/nbar))
    assert tail <= d**-3
    return abs_l, errors[-1], info, p, cost


def check_field():
    for d in (64, 256, 4096, 65536):
        energy_bound, err, info, p, cost = wavepacket(d)
        print(f"d={d:5d}  mean|L|<={energy_bound:.6f}  p0={p:.7f}"
              f"  err<={err:.6g}  I>={info:.6f}  S={cost:.6f}")
    # 完美相位钟，直接施加离散傅里叶读头。
    d = 64
    t = 2*pi*np.arange(d)
    levels = np.arange(d)/d
    states = np.exp(-1j*np.outer(levels, t))/sqrt(d)
    read = np.fft.ifft(states, axis=0)*sqrt(d)
    np.testing.assert_allclose(abs(read)**2, np.eye(d), atol=1e-12)
    # 极大的 d 只计算 log d。对充分大 d 由上面各式可用 e_d<=100/d，
    # 此处 k>=3，h2(e_d)+e_d log(d-1) <= 1。
    lower = []
    for k in (3, 5, 8, 12, 16):
        p, choose = 2**-k, 1/(k*(k+1))
        log_d = 4**k * log(2)
        assert 100*exp(-log_d)*log_d + log(2) <= 1
        info = choose*(p*(log_d-1) - binary(p))
        lower.append(info)
    assert all(x < y for x, y in zip(lower, lower[1:]))
    print("B11 one randomized reader, lower bounds", [round(v, 5) for v in lower])


if __name__ == "__main__":
    checks_matrix()
    check_field()
