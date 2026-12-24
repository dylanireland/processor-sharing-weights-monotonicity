#!/usr/bin/env python3
"""Checks the theorems of the paper

    Mean sojourn times in discriminatory processor sharing are monotone in the weights

on many examples. Python 3, no other packages. The numbers of theorems, lemmas and equations are those of the paper.
Run it with  python3 verify.py . The last line is CONFIRMED, or the program stops with an error.

The queue. One server works at speed 1. Jobs of K classes arrive at random moments. A job of class k brings an
exponential amount of work with mean 1/mu[k], and the class k jobs together bring the amount rho[k] of work per unit of
time. If N[0], ..., N[K-1] jobs of the classes are present, every job of class k is served at the speed
g[k] / (g[0] N[0] + ... + g[K-1] N[K-1]). The numbers g[k] > 0 are the weights. T[k] is the mean time that a job of
class k spends in the queue.

The claims. (1) If the weight of one class grows, T of this class falls and T of every other class grows.
(2) Let the classes be numbered such that c[k] mu[k] does not increase with k, where c[k] is what a job of class k costs
per unit of time. If the ratios g[k]/g[k+1] grow, the mean cost does not grow.
(3) T is given by a formula with random variables U and L (Theorem 1.5).
(4) The same holds for the mean waiting times in a queue that serves one customer after the other and chooses the next one at
random, a given customer of class k with a probability proportional to g[k] (Theorem 7.1).

How it is tested. T solves the linear equations (1.3) of Fayolle, Mitrani and Iasnogorodski, and the waiting times solve the
equations (7.1) of Haviv and van der Wal. The program solves them with fractions, without rounding, for random queues
with 2 to 6 classes, and tests (1), (2) and (4) on the results. For (1) it also computes the derivatives of T exactly. Then
it compares the formula in (3), which it evaluates by numerical integration, with the exact T.
"""
import json
import math
import os
import random
from fractions import Fraction as F

QUEUES = 600            # random queues for the claims (1), (2) and (4)
QUEUES_FORMULA = 40     # random queues for the formula
random.seed(1980)


# ------------------------------------------------------------------ the equations

def solve(A, columns):
    """Solves A X = B exactly. columns is the list of the columns of B, the result is the list of the columns of X."""
    n = len(A)
    M = [list(A[i]) + [b[i] for b in columns] for i in range(n)]
    for c in range(n):
        p = next(r for r in range(c, n) if M[r][c] != 0)
        M[c], M[p] = M[p], M[c]
        d = M[c][c]
        M[c] = [v / d for v in M[c]]
        for r in range(n):
            if r != c and M[r][c] != 0:
                f = M[r][c]
                M[r] = [u - f * v for u, v in zip(M[r], M[c])]
    return [[M[i][n + j] for i in range(n)] for j in range(len(columns))]


def matrix(lam, mu, g):
    """The matrix of the equations (1.3), as they are written there."""
    K = range(len(mu))
    share = [[lam[j] * g[j] / (mu[j] * g[j] + mu[k] * g[k]) for j in K] for k in K]
    return [[(1 - sum(share[k]) if j == k else 0) - share[k][j] for j in K] for k in K]


def sojourn_times(rho, mu, g):
    lam = [r * m for r, m in zip(rho, mu)]
    return solve(matrix(lam, mu, g), [[1 / m for m in mu]])[0]


def derivatives(rho, mu, g):
    """T, and D with D[i][l] = g[i] * dT[l]/dg[i]. The equations are differentiated: (matrix) (dT) = right side."""
    K = range(len(mu))
    lam = [r * m for r, m in zip(rho, mu)]
    A = matrix(lam, mu, g)
    T = solve(A, [[1 / m for m in mu]])[0]
    right = []
    for i in K:
        column = []
        for k in K:
            total = F(0)
            for j in K:
                if j != k and i in (j, k):
                    s = mu[j] * g[j] + mu[k] * g[k]
                    change = lam[j] * g[j] * mu[k] * g[k] / (s * s)     # of lam_j g_j / (mu_j g_j + mu_k g_k)
                    total += (change if i == j else -change) * (T[j] + T[k])
            column.append(total)
        right.append(column)
    return T, solve(A, right)


def waiting_times(rho, first, g):
    """The equations (7.1) for the queue with relative priorities. first is W_0, the mean remaining service time of the customer
    in service that an arriving customer finds."""
    K = range(len(g))
    A = [[(1 - sum(rho[i] * g[i] / (g[i] + g[k]) for i in K) if j == k else 0) - rho[j] * g[j] / (g[j] + g[k]) for j in K]
         for k in K]
    return solve(A, [[first] * len(g)])[0]


# ------------------------------------------------------------------ random queues

def random_fraction(big):
    return F(random.randint(1, big), random.randint(1, big))


def random_queue(K):
    mu = [random_fraction(30) for _ in range(K)]
    g = [random_fraction(60) for _ in range(K)]
    if random.random() < 0.3:                       # equal values of mu_k g_k are allowed: make two of them equal
        i, j = random.sample(range(K), 2)
        g[i] = mu[j] * g[j] / mu[i]
    parts = [random.randint(1, 40) for _ in range(K)]
    load = F(random.randint(1, 99), 100) if random.random() < 0.7 else 1 - F(1, random.randint(100, 10000))
    return [load * p / sum(parts) for p in parts], mu, g


def raised(g, i):
    return [w * (1 + random_fraction(20)) if k == i else w for k, w in enumerate(g)]


def with_larger_ratios(g):
    """Weights with g_k / g_{k+1} at least as large as before for all k, and whether one of these ratios is larger."""
    alpha, grown = list(g), False
    for i in range(len(g) - 1):
        if random.random() < 0.6:
            factor, grown = 1 + random_fraction(20), True
            alpha = [a * factor if k <= i else a for k, a in enumerate(alpha)]
    assert all(alpha[k] / alpha[k + 1] >= g[k] / g[k + 1] for k in range(len(g) - 1))
    return alpha, grown


# ------------------------------------------------------------------ the claims, with fractions

def test_conservation(rho, mu, T):
    """Lemma 2.1: rho_1 T_1 + ... + rho_K T_K does not depend on the weights."""
    assert sum(r * t for r, t in zip(rho, T)) == sum(r / m for r, m in zip(rho, mu)) / (1 - sum(rho))


def test_one_weight(rho, mu, g, T, D):
    """Theorem 1.2, with the derivatives and with a finite change of one weight."""
    K = len(mu)
    for i in range(K):
        assert all(D[i][l] < 0 if l == i else D[i][l] > 0 for l in range(K)), ('Theorem 1.2', rho, mu, g)
    i = random.randrange(K)
    new = sojourn_times(rho, mu, raised(g, i))
    assert all(new[l] < T[l] if l == i else new[l] > T[l] for l in range(K)), ('Theorem 1.2', rho, mu, g)


def test_costs(rho, mu, g, T):
    """Theorem 1.3: beta = g, and alpha arises from it when some of the ratios g_k / g_{k+1} grow."""
    K = len(mu)
    alpha, grown = with_larger_ratios(g)
    w = sorted((F(random.randint(0, 6)) for _ in range(K)), reverse=True)       # w_k = c_k mu_k

    def cost(times):                                                            # sum of c_k E N_k, E N_k = lam_k T_k
        return sum((w[k] / mu[k]) * (rho[k] * mu[k]) * times[k] for k in range(K))
    before, after = cost(T), cost(sojourn_times(rho, mu, alpha))
    if grown and w[0] != w[-1]:
        assert after < before, ('Theorem 1.3', rho, mu, g, alpha, w)
        return 1
    assert after == before, ('Theorem 1.3, equality', rho, mu, g, alpha, w)
    return 0


def test_two_vectors(rho, mu, g, T):
    """Corollary 1.4: T is longer for the classes with the smallest ratio (new weight)/(old weight), shorter for those
    with the largest one."""
    K = len(mu)
    ratio = [random_fraction(3) for _ in range(K)]
    if len(set(ratio)) == 1:
        return
    new = sojourn_times(rho, mu, [a * b for a, b in zip(g, ratio)])
    for l in range(K):
        assert ratio[l] != min(ratio) or new[l] > T[l], 'Corollary 1.4'
        assert ratio[l] != max(ratio) or new[l] < T[l], 'Corollary 1.4'


def test_relative_priorities(rho, g):
    """Theorem 7.1: one weight, and the mean cost of the waiting customers. Conservation: sum rho_k W_k = rho W_0/(1-rho)."""
    K = len(g)
    mean = [random_fraction(9) for _ in range(K)]                               # mean service times
    second = [m * m * (1 + random_fraction(5)) for m in mean]                   # second moments
    first = sum(r / m * s for r, m, s in zip(rho, mean, second)) / 2
    W = waiting_times(rho, first, g)
    assert sum(r * w for r, w in zip(rho, W)) == sum(rho) * first / (1 - sum(rho))
    i = random.randrange(K)
    new = waiting_times(rho, first, raised(g, i))
    assert all(new[l] < W[l] if l == i else new[l] > W[l] for l in range(K)), ('Theorem 7.1', rho, g)
    alpha, grown = with_larger_ratios(g)
    w = sorted((F(random.randint(0, 6)) for _ in range(K)), reverse=True)       # w_k = c_k / (mean service time)
    before, after = (sum(w[k] * rho[k] * v[k] for k in range(K)) for v in (W, waiting_times(rho, first, alpha)))
    assert after < before if grown and w[0] != w[-1] else after == before, ('Theorem 7.1', rho, g, alpha)


def test_known_cases():
    """Equal weights, two classes, and the limit in which the weights become priorities."""
    rho, mu = [F(1, 5), F(1, 4), F(1, 3)], [F(3), F(1, 2), F(2)]
    assert sojourn_times(rho, mu, [F(7)] * 3) == [1 / (m * (1 - sum(rho))) for m in mu]
    assert waiting_times(rho, F(5), [F(7)] * 3) == [5 / (1 - sum(rho))] * 3
    T = sojourn_times(rho, mu, [F(10) ** 24, F(10) ** 12, F(1)])
    assert all(abs(t / p - 1) < F(1, 10 ** 9) for t, p in zip(T, priorities(rho, mu)))
    T = sojourn_times(rho, mu, [F(1), F(1, 10 ** 12), F(2)])                    # class 2 gets the lowest priority
    work = sum(r / m for r, m in zip(rho, mu)) / (1 - sum(rho))
    assert abs(T[1] / ((1 / mu[1] + work) / (1 - sum(rho) + rho[1])) - 1) < F(1, 10 ** 9)
    rho, mu, g = [F(1, 5), F(3, 7)], [F(3), F(1, 2)], [F(5), F(2)]              # the known solution for two classes
    bottom = mu[0] * g[0] * (1 - rho[0]) + mu[1] * g[1] * (1 - rho[1])
    known = [1 / (mu[k] * (1 - sum(rho))) * (1 + mu[k] * rho[1 - k] * (g[1 - k] - g[k]) / bottom) for k in (0, 1)]
    assert sojourn_times(rho, mu, g) == known


def priorities(rho, mu):
    """Equation (6.2): mean sojourn times if class 1 has priority over class 2, class 2 over class 3, and so on."""
    out, load, work = [], F(0), F(0)
    for r, m in zip(rho, mu):
        out.append((1 / m + work) / (1 - load - r))
        load += r
        work += r * out[-1]
    return out


# ------------------------------------------------------------------ the formula, by numerical integration

def formula(rho, x, b):
    """Both forms of the formula in Proposition 4.2 for the solution of (2.2). E exp(-x |L_p + U - U'|) is (1/pi) times the integral
    over all t of x/(x^2+t^2) * x_p^2/(x_p^2+t^2) * (1-rho)^2 / |R(it)|^2. The trapezoidal rule in log t is used."""
    rho, x, b = ([float(v) for v in w] for w in (rho, x, b))
    K = range(len(x))
    idle = 1 - sum(rho)

    def R(s):
        return 1 - sum(r * y / (y + s) for r, y in zip(rho, x))
    mean = [[0.0] * len(x) for _ in K]               # mean[l][p] = E exp(-x_l |L_p + U - U'|)
    middle, step = math.exp(sum(math.log(y) for y in x) / len(x)), 0.05
    for m in range(-800, 801):
        t = middle * math.exp(m * step)
        size = abs(R(1j * t)) ** 2
        for l in K:
            for p in K:
                mean[l][p] += (2 / math.pi) * step * t * x[l] / (x[l] ** 2 + t * t) * x[p] ** 2 / (x[p] ** 2 + t * t) \
                    * idle ** 2 / size
    first = [b[l] / R(x[l]) + sum(rho[p] * b[p] * mean[l][p] for p in K) / idle ** 2 for l in K]
    second = [b[l] / idle + sum(rho[p] * (b[p] - b[l] * x[l] / x[p]) * mean[l][p] for p in K) / idle ** 2 for l in K]
    return first, second


def test_formula(rho, mu, g):
    """For processor sharing x_k = mu_k g_k and b_k = 1/mu_k, for relative priorities x_k = g_k and b_k = W_0 (here 1)."""
    worst = 0
    for exact, x, b in ((sojourn_times(rho, mu, g), [m * w for m, w in zip(mu, g)], [1 / m for m in mu]),
                        (waiting_times(rho, F(1), g), g, [F(1)] * len(g))):
        for form in formula(rho, x, b):
            worst = max([worst] + [abs(v / float(t) - 1) for v, t in zip(form, exact)])
    assert worst < 1e-9, ('Proposition 4.2', rho, mu, g, worst)
    return worst


# ------------------------------------------------------------------ the example in the paper

def test_example():
    """Table 1. The file example.json has the exact values and the decimals that are printed in the paper."""
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'example.json')) as f:
        data = json.load(f)
    rho, mu = [F(v) for v in data['rho']], [F(v) for v in data['mu']]
    lam = [r * m for r, m in zip(rho, mu)]
    print('Table 1: loads', ', '.join(data['rho']), ' rates', ', '.join(data['mu']))
    for row in data['table']:
        T = priorities(rho, mu) if row['weights'] == 'priority' else sojourn_times(rho, mu, [F(v) for v in row['weights']])
        jobs = sum(a * t for a, t in zip(lam, T))
        assert T == [F(v) for v in row['T']] and jobs == F(row['jobs'])
        assert ['%.3f' % float(v) for v in T + [jobs]] == row['printed']
        name = row['weights'] if row['weights'] == 'priority' else ' : '.join(row['weights'])
        print('  weights %-12s mean sojourn times %7s %7s %7s   mean number of jobs %s' % ((name,) + tuple(row['printed'])))


def main():
    test_example()
    test_known_cases()
    strict = 0
    for _ in range(QUEUES):
        rho, mu, g = random_queue(random.randint(2, 6))
        T, D = derivatives(rho, mu, g)
        test_conservation(rho, mu, T)
        test_one_weight(rho, mu, g, T, D)
        strict += test_costs(rho, mu, g, T)
        test_two_vectors(rho, mu, g, T)
        test_relative_priorities(rho, g)
    print('Lemma 2.1, Theorems 1.2 and 1.3, Corollary 1.4 and Theorem 7.1 hold for', QUEUES, 'random queues with 2 to 6 classes;')
    print('  in', strict, 'of them the cost has to fall strictly, in the others it has to stay the same')
    worst = max(test_formula(*random_queue(random.randint(2, 5))) for _ in range(QUEUES_FORMULA))
    print('Proposition 4.2, both forms, for', QUEUES_FORMULA, 'random queues of each kind: largest relative difference %.1e' % worst)
    print('CONFIRMED')


main()
