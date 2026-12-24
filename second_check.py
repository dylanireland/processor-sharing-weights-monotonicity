#!/usr/bin/env python3
"""A second check of the paper

    Mean sojourn times in discriminatory processor sharing are monotone in the weights

that shares no code with verify.py and does not use the linear equations (1.3) and (7.1). Python 3, no other packages,
floating point numbers. Run it with  python3 second_check.py . The last line is CONFIRMED, or the program stops with an
error.

1. The queues themselves. For exponential sizes the numbers of jobs of the classes form a Markov chain. The program computes
   its stationary distribution, cut off at a large total number of jobs, and from it the mean times by Little's law. It does
   this for discriminatory processor sharing and for the queue with relative priorities of Section 7.
2. The formula is evaluated without integration: the zeros of the function R give the law of U (Lemma 3.1), and the
   expectations are finite sums. The results have to agree with the chains, and the chains have to show the changes that
   Theorems 1.2 and 7.1 claim when a weight is raised.
3. The formula of Theorem 8.1 for general job sizes is compared with chains in which one class has sizes that are the sum of
   two exponential variables, and with the closed form that is known for exponential sizes.
4. The densities that Lemma 3.3 says to decrease are computed at many points, and the example with a finite time in Section 6 is
   recomputed.
"""
import json
import math
import os
from random import Random

dice = Random(2022)


# ------------------------------------------------------------------ 1. the Markov chains

def stationary(moves, start):
    """The stationary distribution of a finite Markov chain. moves(state) is a list of (next state, rate). The states are
    found from the state start. Gauss-Seidel sweeps, forward and backward, until the largest relative change is small."""
    number, states = {start: 0}, [start]
    incoming, leaving = [[]], []
    for s in states:                                     # the list grows while we go through it
        total = 0.0
        for t, rate in moves(s):
            if t not in number:
                number[t] = len(states)
                states.append(t)
                incoming.append([])
            incoming[number[t]].append((number[s], rate))
            total += rate
        leaving.append(total)
    p = [1.0 / len(states)] * len(states)
    for sweep in range(5000):
        change = 0.0
        for i in (range(len(p)) if sweep % 2 else range(len(p) - 1, -1, -1)):
            new = sum(p[j] * rate for j, rate in incoming[i]) / leaving[i]
            change = max(change, abs(new - p[i]) / new)
            p[i] = new
        total = sum(p)
        p = [v / total for v in p]
        if change < 1e-10:
            return list(zip(states, p))
    raise AssertionError('no convergence')


def add(s, k, d):
    return s[:k] + (s[k] + d,) + s[k + 1:]


def sharing_moves(kinds, limit):
    """The transitions under discriminatory processor sharing. kinds is a list of (arrival rate, rate, weight, next), one entry
    for each kind of job: a job is served at the speed weight / (sum of the weights of all jobs), and after an exponential
    amount of work with this rate it leaves (next is None) or becomes a job of the kind next. Arrivals are refused when
    limit jobs are present; the limit is so large that this does not matter."""
    n = range(len(kinds))

    def moves(s):
        out = [(add(s, k, 1), kinds[k][0]) for k in n if kinds[k][0] and sum(s) < limit]
        weight = sum(kinds[k][2] * s[k] for k in n)
        for k in n:
            if s[k]:
                t = add(s, k, -1)
                out.append((t if kinds[k][3] is None else add(t, kinds[k][3], 1), kinds[k][1] * kinds[k][2] * s[k] / weight))
        return out
    return moves


def sharing_chain(kinds, limit):
    """Mean numbers of jobs of every kind in the stationary state."""
    law = stationary(sharing_moves(kinds, limit), (0,) * len(kinds))
    return [sum(v * s[k] for s, v in law) for k in range(len(kinds))]


def random_order_chain(lam, phases, rate, weight, limit):
    """Mean numbers of waiting customers with relative priorities. A service of class k consists of phases[k] exponential
    phases with the rate rate[k]. State: (class in service, phase, numbers of waiting customers), or None for the empty queue."""
    n = range(len(lam))

    def moves(state):
        if state is None:
            return [((k, 0, (0,) * len(lam)), lam[k]) for k in n]
        c, phase, s = state
        out = [((c, phase, add(s, k, 1)), lam[k]) for k in n if sum(s) < limit]
        if phase + 1 < phases[c]:
            out.append(((c, phase + 1, s), rate[c]))
        elif sum(s) == 0:
            out.append((None, rate[c]))
        else:
            total = sum(weight[k] * s[k] for k in n)
            out += [((k, 0, add(s, k, -1)), rate[c] * weight[k] * s[k] / total) for k in n if s[k]]
        return out
    law = stationary(moves, None)
    return [sum(v * s[2][k] for s, v in law if s) for k in n]


def mean_after(moves, start, time, rate):
    """The mean total number of jobs at the given time, by uniformization. No state is left at a higher rate than rate."""
    p, weight, out = {start: 1.0}, math.exp(-rate * time), 0.0
    for step in range(1, int(rate * time + 12 * math.sqrt(rate * time) + 30)):
        out += weight * sum(v * sum(s) for s, v in p.items())
        new = {}
        for s, v in p.items():
            stay = 1.0
            for t, r in moves(s):
                new[t] = new.get(t, 0.0) + v * r / rate
                stay -= r / rate
            new[s] = new.get(s, 0.0) + v * stay
        p, weight = new, weight * rate * time / step
    return out


# ------------------------------------------------------------------ 2. the formula, from the zeros of R

def law_of_U(load, x):
    """Lemma 3.1: the law of U is (1-rho) (atom 1 at 0, density sum_j d_j exp(-r_j u)). Returns the pairs (r_j, d_j)."""
    poles = {}
    for r, y in zip(load, x):
        poles[y] = poles.get(y, 0.0) + r
    ys = sorted(poles)

    def R(s):
        return 1 - sum(r * y / (y + s) for y, r in poles.items())
    out = []
    for low, high in zip([0.0] + ys[:-1], ys):           # one zero -r of R with low < r < high
        a, b = low, high
        for _ in range(200):
            c = (a + b) / 2
            if c in (a, b):
                break
            if R(-c) > 0:
                a = c
            else:
                b = c
        r = (a + b) / 2
        out.append((r, 1 / sum(q * y / (y - r) ** 2 for y, q in poles.items())))
    idle = 1 - sum(load)
    assert all(b > 0 for r, b in out) and abs(idle * (1 + sum(b / r for r, b in out)) - 1) < 1e-9     # the total mass is 1
    for s in (0.3, 2.0, 11.0):
        assert abs(R(s) * (1 + sum(b / (s + r) for r, b in out)) - 1) < 1e-9
    return out


def symmetric_part(law):
    """The law of U - U' is (1-rho)^2 (atom 1 at 0, density sum_j D_j exp(-r_j |u|)). Returns the pairs (r_j, D_j)."""
    return [(r, b + sum(b * c / (r + q) for q, c in law)) for r, b in law]


def mean_of_exp(z, y, law, idle):
    """E exp(-z |L + U - U'|) for L with the density (y/2) exp(-y |u|). A convolution of three functions exp(-a|u|),
    exp(-b|u|), exp(-c|u|) has at 0 the value 4 (a+b+c) / ((a+b)(b+c)(c+a))."""
    return idle ** 2 * (y / (z + y) + sum(B * (y / 2) * 4 * (z + y + r) / ((z + y) * (y + r) * (r + z))
                                          for r, B in symmetric_part(law)))


def times_from_formula(load, x, b):
    """Proposition 4.2. Processor sharing: x_k = mu_k g_k, b_k = 1/mu_k. Relative priorities: x_k = g_k, b_k = W_0."""
    n, idle, law, out = range(len(x)), 1 - sum(load), law_of_U(load, x), []
    for l in n:
        mean = [mean_of_exp(x[l], x[p], law, idle) for p in n]
        first = b[l] * (1 + sum(c / (x[l] + r) for r, c in law)) + sum(load[p] * b[p] * mean[p] for p in n) / idle ** 2
        second = b[l] / idle + sum(load[p] * (b[p] - b[l] * x[l] / x[p]) * mean[p] for p in n) / idle ** 2
        assert abs(first / second - 1) < 1e-9
        out.append(second)
    return out


def sharing_formula(load, rate, weight):
    return times_from_formula(load, [m * w for m, w in zip(rate, weight)], [1 / m for m in rate])


def largest_difference(one, two):
    return max(abs(a / b - 1) for a, b in zip(one, two))


def check_sharing():
    def times(load, rate, weight):
        lam = [r * m for r, m in zip(load, rate)]
        return [m / a for m, a in zip(sharing_chain([(a, m, w, None) for a, m, w in zip(lam, rate, weight)], 24), lam)]
    cases = [([0.1, 0.15, 0.1], [1.5, 1.0, 0.8], [1.0, 3.0, 0.7]), ([0.1, 0.1, 0.15], [1.0, 1.6, 1.3], [5.0, 0.2, 1.0]),
             ([0.1, 0.08, 0.12], [1.0, 2.0, 1.5], [2.0, 1.0, 0.1])]          # in the last case mu_1 g_1 = mu_2 g_2
    worst = 0
    for i, (load, rate, weight) in enumerate(cases):
        T = times(load, rate, weight)
        worst = max(worst, largest_difference(T, sharing_formula(load, rate, weight)))
        new = times(load, rate, [w * 1.5 if k == i else w for k, w in enumerate(weight)])
        assert all(new[l] < T[l] if l == i else new[l] > T[l] for l in range(3)), 'Theorem 1.2'
    assert worst < 1e-6, worst
    print('Processor sharing, formula against the Markov chain, 3 queues with 3 classes: largest relative difference %.1e' % worst)


def check_relative_priorities():
    worst = 0
    for i, (load, phases, mean, weight) in enumerate([([0.15, 0.1, 0.12], [1, 1, 1], [1.0, 0.8, 1.3], [3.0, 1.0, 0.4]),
                                                      ([0.12, 0.13, 0.1], [2, 1, 1], [1.2, 1.0, 0.9], [0.5, 1.0, 4.0])]):
        lam = [r / m for r, m in zip(load, mean)]
        rate = [n / m for n, m in zip(phases, mean)]
        first = sum(a * m * m * (1 + 1 / n) for a, m, n in zip(lam, mean, phases)) / 2       # W_0

        def times(g):
            return [m / a for m, a in zip(random_order_chain(lam, phases, rate, g, 20), lam)]
        W = times(weight)
        worst = max(worst, largest_difference(W, times_from_formula(load, weight, [first] * 3)))
        new = times([w * 2 if k == i else w for k, w in enumerate(weight)])
        assert all(new[l] < W[l] if l == i else new[l] > W[l] for l in range(3)), 'Theorem 7.1'
    assert worst < 1e-6, worst
    print('Relative priorities, formula against the Markov chain, 2 queues with 3 classes: largest relative difference %.1e' % worst)


def check_finite_time():
    """The example at the end of Section 6. With the weights (200,1,1) the mean number of jobs is smaller than with (2,1,1) in the
    stationary state, but larger at time 13 if 3 jobs of class 1 and 6 of class 2 are present at time 0."""
    lam, rate = [0.01, 0.01, 0.02], [1.02, 1.01, 0.1]
    found = []
    for g in ([2.0, 1.0, 1.0], [200.0, 1.0, 1.0]):
        moves = sharing_moves([(a, m, w, None) for a, m, w in zip(lam, rate, g)], 16)
        T = sharing_formula([a / m for a, m in zip(lam, rate)], rate, g)
        found += [mean_after(moves, (3, 6, 0), 13.0, 1.1), sum(a * t for a, t in zip(lam, T))]
    assert found[0] < found[2] and found[1] > found[3]
    assert all(abs(a - b) < 0.000051 for a, b in zip(found, (0.4855, 0.2805, 0.4864, 0.2793))), found
    print('Section 6: mean number of jobs at time 13: %.5f and %.5f, in the stationary state: %.5f and %.5f'
          % (found[0], found[2], found[1], found[3]))


def check_table():
    """The decimals of Table 1, from the formula."""
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'example.json')) as f:
        data = json.load(f)

    def number(text):
        a, _, b = text.partition('/')
        return int(a) / int(b or 1)
    load, rate = [number(v) for v in data['rho']], [number(v) for v in data['mu']]
    for row in data['table']:
        weight = [1e16, 1e8, 1.0] if row['weights'] == 'priority' else [number(v) for v in row['weights']]
        T = sharing_formula(load, rate, weight)
        T.append(sum(r * m * t for r, m, t in zip(load, rate, T)))
        assert all(abs(a - float(b)) < 0.00051 for a, b in zip(T, row['printed'])), row
    print('Table 1: all', len(data['table']), 'rows agree with the formula')


# ------------------------------------------------------------------ 3. general job sizes

def general_formula(kinds):
    """Theorem 8.1, second form, averaged over the size. kinds: (load, mean size, number n of phases, weight). The size of a
    class is the sum of n independent exponential variables. The mean of the probability P(|L_p + U - U'| <= S_l/g_l) is an
    integral over the product of the characteristic functions; the midpoint rule is used with t = c tan(v)."""
    lam = [a / m for a, m, n, g in kinds]
    y = [n * g / m for a, m, n, g in kinds]              # rate of a phase, measured in clock time
    idle = 1 - sum(k[0] for k in kinds)
    scale = math.exp(sum(math.log(v) for v in y) / len(y))
    steps, out = 6000, []

    def values(v):
        t = scale * math.tan(v)
        back = [(y[j] / (y[j] - 1j * t)) ** kinds[j][2] for j in range(len(y))]            # E exp(i t S_j / g_j)
        R = 1 - sum(lam[j] * kinds[j][3] * (back[j] - 1) / (1j * t) for j in range(len(y)))
        return t, back, scale / math.cos(v) ** 2 / abs(R) ** 2
    table = [values(math.pi / 2 * (i + 0.5) / steps) for i in range(steps)]
    for l, (a, m, n, g) in enumerate(kinds):
        total = 0.0
        for t, back, width in table:
            jobs = sum(lam[p] * kinds[p][3] * (kinds[p][3] - g) * 2 * (1 - back[p].real) / (t * t) for p in range(len(y)))
            total += jobs * 2 * back[l].imag / t * width
        out.append(m / idle + total * (math.pi / 2 / steps) / (2 * math.pi))
    return out


def check_general_sizes():
    worst = 0
    for (a1, m1, g1), (a2, m2, g2) in [((0.2, 1.0, 1.0), (0.15, 0.7, 3.0)), ((0.2, 0.8, 4.0), (0.15, 1.2, 0.5))]:
        # class 1: two phases with mean m1/2 each, class 2: exponential
        N = sharing_chain([(a1 / m1, 2 / m1, g1, 1), (0.0, 2 / m1, g1, None), (a2 / m2, 1 / m2, g2, None)], 24)
        T = [(N[0] + N[1]) * m1 / a1, N[2] * m2 / a2]
        worst = max(worst, largest_difference(T, general_formula([(a1, m1, 2, g1), (a2, m2, 1, g2)])))
    assert worst < 1e-6, worst
    print('Theorem 8.1 against the Markov chain, 2 queues with sizes of two phases: largest relative difference %.1e' % worst)


def check_known_closed_form():
    """Exponential sizes: Theorem 8.1 against the closed form of Fayolle, Mitrani and Iasnogorodski for the mean sojourn time of a
    job of given size, as stated in Theorem 5 of the survey of Altman, Avrachenkov and Ayesta. Both are averaged over sizes with
    the density z exp(-z y), for several z."""
    worst = 0
    for _ in range(200):
        K = dice.randint(2, 5)
        rate, weight = ([10 ** dice.uniform(-1, 1) for _ in range(K)] for _ in range(2))
        part = [dice.uniform(0.05, 1) for _ in range(K)]
        load = [dice.uniform(0.1, 0.95) * p / sum(part) for p in part]
        lam, x = [a * m for a, m in zip(load, rate)], [m * w for m, w in zip(rate, weight)]
        idle, law = 1 - sum(load), law_of_U(load, x)
        zeros = [r for r, b in law]
        for g in weight:
            z = 10 ** dice.uniform(-1, 1)
            ours = known = 1 / (z * idle)
            for p in range(K):
                ours += load[p] / rate[p] * (1 - g / weight[p]) * mean_of_exp(z * g, x[p], law, idle) / idle ** 2
            for r in zeros:
                others = [q for q in zeros if q != r]
                c = math.prod(y - r for y in x) / (-r * math.prod(q - r for q in others))
                d = sum(a * w * w / (y * y - r * r) for a, w, y in zip(lam, weight, x)) \
                    * math.prod(y * y - r * r for y in x) / math.prod(q * q - r * r for q in others)
                known += (g * c * r + d) / r ** 2 * (1 - z / (z + r / g))
            worst = max(worst, abs(ours / known - 1))
    assert worst < 1e-6, worst
    print('Theorem 8.1 against the known closed form for exponential sizes, 200 queues: largest relative difference %.1e' % worst)


# ------------------------------------------------------------------ 4. decreasing densities

def check_densities():
    points = 0
    for _ in range(100):
        K = dice.randint(1, 5)
        x = [10 ** dice.uniform(-1, 1) for _ in range(K)]
        part = [dice.uniform(0.05, 1) for _ in range(K)]
        load = [dice.uniform(0.1, 0.95) * p / sum(part) for p in part]
        parts = symmetric_part(law_of_U(load, x))
        for y in x:
            def density(u):                              # of L + U - U', without the factor (1-rho)^2
                total = y / 2 * math.exp(-y * u)
                for r, B in parts:                       # convolution of (y/2) exp(-y|u|) and exp(-r|u|)
                    total += B * y * (y * math.exp(-r * u) - r * math.exp(-y * u)) / (y * y - r * r)
                return total
            heights = [density(k * 0.05 / y) for k in range(200)]
            assert all(a > b > 0 for a, b in zip(heights, heights[1:])), 'Lemma 3.3'
            points += len(heights)
    print('Lemma 3.3: the densities of L_p + U - U\' decrease at', points, 'points')


check_table()
check_sharing()
check_relative_priorities()
check_general_sizes()
check_known_closed_form()
check_densities()
check_finite_time()
print('CONFIRMED')
