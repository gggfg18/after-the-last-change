"""Independent high-precision checks of Q1–Q4. These finite tests are not proofs."""
from decimal import Decimal as D, getcontext

getcontext().prec = 94
rt = D(2).sqrt()
N = 20
one = D(1)
B = one / 25
cv = D(2) / 525
f = one / 15


def coeffs(sigma, delta, m, v):
    # Proper time: q=a^{-4}, q''=16q+24q^2. The three z_i/t solve the
    # original time equations before graph elimination or translation.
    q = [one, -4*sigma*rt]
    for j in range(N):
        q.append((16*q[j]+24*sum(q[i]*q[j-i] for i in range(j+1)))/((j+1)*(j+2)))
    out = []
    for p in (v*delta, (v+1)*delta, (v+m)*delta):
        y = [D(0), one]
        for j in range(N):
            qy = sum((q[i]*y[j-i] for i in range(1,j+1)), D(0))
            y.append(-(p*y[j]+3*qy/4)/((j+1)*(j+2)))
        out.append(y[1:])
    return out


def horner(t, co):
    p = dp = D(0)
    for c in reversed(co):
        p, dp = t*p+c, t*dp+p
    return p, dp


def graph(sig, delta, m, v):
    z = coeffs(sig,delta,m,v)
    def evaluate(x):
        t = (x/delta).sqrt()
        for _ in range(4):
            a, da = horner(t,z[0])
            b, db = horner(t,z[1])
            error = -6*(b/a).ln()-x
            t -= error/(-6*(db/b-da/a))
        a, b, c = [horner(t,cs)[0] for cs in z]
        assert abs(-6*(b/a).ln()-x) < D("1e-90")
        return -6*(c/a).ln(), t, [a,b,c]
    return evaluate


def interp(nodes, values):
    # Coefficients of the polynomial, not a least-squares fit.
    out = [D(0)] * 4
    for j, x in enumerate(nodes):
        row = [values[j]]
        for k, y in enumerate(nodes):
            if j == k:
                continue
            row = [(a-b*y)/(x-y) for a,b in zip([D(0)]+row,row+[D(0)])]
        out = [a+b for a,b in zip(out,row)]
    return out


def run(nodes, d):
    s = nodes[2]
    p = interp(nodes,[r**3*r.sqrt() for r in nodes])
    assert -p[2] > s/400
    plus = graph(1,D(".5"),D(2),D("2.5"))
    data = [plus(d*d*r) for r in nodes]
    previous = None
    worst = D(0)
    for h in range(7):
        delta = D('.410')+h*D('.005')
        J = D(4)/175*(1+(D('.5')/delta)**D('1.5'))
        scales = [s**3,s**2,B*s,cv]
        pars = [-J*a/b for a,b in zip(p,scales)]
        for _ in range(8):
            R,M,l,n = pars
            assert l > 0
            lam = d**3*s*l
            m = 2-2*f*lam+d**5*s*s*M
            v = D('2.5')+d*n
            assert v*delta > 1 and (v+m)*delta < D('2.5')
            minus = graph(-1,delta,m,v)
            rho = -minus(lam)[0]+d**7*s**3*R
            other = [minus(d*d*r+lam) for r in nodes]
            vals = [(b[0]+rho-a[0])/d**7 for a,b in zip(data,other)]
            correction = interp(nodes,vals)
            pars = [a-b/c for a,b,c in zip(pars,correction,scales)]
        gains = [one,(lam/6).exp(),(-rho/6).exp()]
        for i,(a,b) in enumerate(zip(data,other)):
            assert b[1] > a[1]
            if previous is not None:
                assert b[1] < previous[i][1]
            for j in range(3):
                err = abs(a[2][j]/a[2][0]-gains[j]*b[2][j]/b[2][0])
                worst = max(worst,err)
        previous = other
    assert worst < d**7*D('1e-15')
    print('Four-point matches, seven spectra, r3 =',s,'largest ratio discrepancy:',f'{worst:.2E}')


if __name__ == "__main__":
    for row in [
        ('.05','.2','.7','1'),
        ('1e-18','1e-10','1e-7','1'),
        ('.999999','.9999999','.99999999','1')
    ]:
        run(list(map(D,row)),D('1e-6'))
