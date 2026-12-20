"""Numerical cross-check of the four-state witness (not an interval proof).

Run "python independent.py" in this directory. Requires only Python 3.10+.
Independent Poisson uniformization with 84 decimal digits. This calculation
does not import verify4 or read its output. The final comparison uses a few
rounded reference numbers copied from the certified enclosing intervals.
"""
from decimal import Decimal as D, getcontext

getcontext().prec = 84
Z, O = D(0), D(1)
s, ell = D('0.1'), D(2)
u, e, v = D('1.575'), D('0.0002'), D('1.57499987860245')
r = (ell/s).ln()/(ell-s)
d = (-s*r).exp() - (-ell*r).exp()
q = O/u - O/(u.exp()-1)
p = O/(1+(O/q-1)*(-u).exp())
pi = [D(22)/63*e, D(41)/63*e, q-e, 1-q]


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


def nearly(a, b, label, tolerance=D('1e-72')):
    check(abs(a-b) < tolerance, f'{label}: {a} vs {b}')


def entropy(mu, reference):
    return sum(x*(x/y).ln() for x, y in zip(mu, reference) if x > 0)


def valid(law):
    check(min(law) >= 0, 'negative mass')
    nearly(sum(law), O, 'total probability')


budget = entropy([p, 1-p], [q, 1-q])
binary = (1+(p-q)*d)/2
# Construct the generator directly, including the reverse rates.
c32 = 302*pi[1]/pi[2]
c34 = (1-q)*r*q/pi[2]
c43 = r*q
L = [
    [D(-82), D(82), Z, Z],
    [D(44), D(-346), D(302), Z],
    [Z, c32, -c32-c34, c34],
    [Z, Z, c43, -c43],
]
valid(pi)
check(min(pi) > 0, 'full support')
for i in range(4):
    nearly(sum(L[i]), Z, 'generator row sum')
    for j in range(4):
        check(i == j or L[i][j] >= 0, 'nonnegative rates')
        nearly(pi[i]*L[i][j], pi[j]*L[j][i], 'detailed balance')
    nearly(sum(pi[j]*L[j][i] for j in range(4)), Z, 'stationarity')

# Make a discrete stochastic matrix with a common rate 350 per second.
rate = D(350)
W = [[D(int(i == j)) + L[i][j]/rate for j in range(4)] for i in range(4)]
for row in W:
    valid(row)


def advance(initial, t):
    """Compute initial * exp(t L) using only stochastic matrix products."""
    z = t*rate
    mass = (-z).exp()
    term = initial[:]
    acc = [Z]*4
    for k in range(2500):
        acc = [a+mass*x for a, x in zip(acc, term)]
        # For Poisson weights beyond k, the ratio is at most z/(k+1).
        # Consequently, the omitted tail is at most the expression below
        # in exact arithmetic. Decimal rounding is checked independently.
        if k+1 > z and mass*z/(k+1-z) < D('1e-81'):
            valid(acc)
            return acc
        term = [sum(x*y for x, y in zip(term, col)) for col in zip(*W)]
        mass *= z/(k+1)
    raise ArithmeticError('uniformization failed to converge')


# Compute P(time to observe a "short" decision | starting state i).
diff = []
for i in range(4):
    unit = [D(int(i == j)) for j in range(4)]
    diff.append(sum(advance(unit, s)[:3]) - sum(advance(unit, ell)[:3]))
weights = [x*(v*z/d).exp() for x, z in zip(pi, diff)]
mu = [a/sum(weights) for a in weights]
valid(mu)
check(min(mu)>0, 'positive tilted distribution')
cost = entropy(mu, pi)

# Independent second pass starts with mu, propagating its full law.
short, long = advance(mu, s), advance(mu, ell)
rule = (sum(short[:3])+long[3])/2
optimal = D('0.5') + sum(abs(x-y) for x, y in zip(short, long))/4
nearly(rule, optimal, 'decision set is optimal')
nearly(rule, (1+sum(x*z for x, z in zip(mu, diff)))/2, 'checked from rows')
check(cost < budget and rule > binary, 'strict gain at lower cost')
for key, val in [('L', L), ('pi', pi), ('mu', mu), ('mu P_s', short),
                 ('mu P_l', long), ('b', budget), ('KL', cost),
                 ('b - KL', budget-cost), ('A_2', binary), ('A_rule', rule),
                 ('A_rule - A_2', rule-binary)]:
    print(key, val)

# Compare with the rigorous enclosures from verify4.py to 56 decimals.
references = [
    (budget, '0.28074471603355499265285119679481731208261212635184055727395'),
    (cost, '0.28074471603352270491855055230414665546253515407169276797212'),
    (binary, '0.64958435647144329180346293003580452572385917162754598810600'),
    (rule, '0.64958435647252210848303308081628234235467894821869311287835'),
]
for observed, expected in references:
    nearly(observed, D(expected), 'reference comparison', D('1e-56'))
print('PASS: independent uniformization agrees to absolute error < 1e-56.')

