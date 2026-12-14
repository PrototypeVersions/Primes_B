"""Independent exact checks for the reflected divisor weight

    W(n) = sum_{d | n, d^2 < n} mu(d) log(n / d^2)

used in Primes_A/REFLECTION.md. Everything here is exact integer arithmetic on
exp(W(n)), so no floating-point tolerance is involved in the sign checks.

Checked for every squarefree n <= N (default N = 300000):
  1. reflection identity        (1 - mu(n)) W(n) = 2 Lambda(n)
  2. semiprimes p < q           W(pq) = 2 log p
  3. odd factor count k >= 3    W(n) = 0
  4. k >= 3 with largest prime above sqrt(n)        W(n) = 0
  5. k = 4                      W(n) = -2 max(0, min(2a, T - 2d))
  6. sign table by k, including k = 6, where BOTH signs occur
     (first negative case: 182490 = 2*3*5*7*11*79, just above Primes_A's
      check range of 100000)
Also:
  7. an explicit 6-factor example with all primes >= 11 and W < 0
  8. the box-spline form  W(n) = 2 G^{(k-2)}(log n / 2), checked numerically,
     where G(s) = sum_S (-1)^|S| (s - s_S)_+^{k-1} / (k-1)!  is
     (prod log p) x (density of a sum of independent uniforms on [0, log p]).

Run:  python3 check_reflection_b.py [N]
"""
import math
import sys
from collections import Counter
from itertools import combinations


def factor_table(nmax):
    f = [[] for _ in range(nmax + 1)]
    for p in range(2, nmax + 1):
        if not f[p]:
            for n in range(p, nmax + 1, p):
                f[n].append(p)
    return f


def exp_W_parts(nmax, f):
    """Return A[n] = sum mu(d), POS[n] = prod_{mu(d)=+1} d^2, NEG[n] = prod_{mu(d)=-1} d^2
    over squarefree d | n with d^2 < n, so that exp(W(n)) = n^A * NEG / POS."""
    A = [0] * (nmax + 1)
    POS = [1] * (nmax + 1)
    NEG = [1] * (nmax + 1)
    for d in range(1, math.isqrt(nmax) + 1):
        if math.prod(f[d]) != d:
            continue
        mu = (-1) ** len(f[d])
        for n in range(d * d + d, nmax + 1, d):  # multiples n of d with n > d^2
            A[n] += mu
            if mu == 1:
                POS[n] *= d * d
            else:
                NEG[n] *= d * d
    return A, POS, NEG


def exp_W_fraction(n, A, POS, NEG):
    """exp(W(n)) as an exact (numerator, denominator) pair of positive integers."""
    a = A[n]
    if a >= 0:
        return n ** a * NEG[n], POS[n]
    return NEG[n], POS[n] * n ** (-a)


def W_float(ps):
    n = math.prod(ps)
    T = math.log(n)
    s = 0.0
    for r in range(len(ps) + 1):
        for S in combinations(ps, r):
            t = sum(math.log(p) for p in S)
            if 2 * t < T:
                s += (-1) ** r * (T - 2 * t)
    return s


def exact_sign(ps):
    n = math.prod(ps)
    num = den = 1
    for r in range(len(ps) + 1):
        for S in combinations(ps, r):
            d = math.prod(S)
            if d * d < n:
                if r % 2 == 0:
                    num *= n
                    den *= d * d
                else:
                    den *= n
                    num *= d * d
    return (num > den) - (num < den)


def box_spline_check(ps):
    """Check W(n)/2 = G^{(k-2)}(T/2) for G(s) = sum_S (-1)^|S| (s - s_S)_+^{k-1}/(k-1)!.
    The logs are rounded to floats and then handled as exact rationals, so the
    finite-difference comparison is exact. G is a polynomial of degree k-1 between
    consecutive subset sums, so a central difference whose stencil avoids those
    breakpoints gives the derivative exactly. Also compares G(T/2) with a Monte Carlo
    estimate of (prod a_i) x (density at T/2 of a sum of uniforms on [0, a_i])."""
    import random
    from fractions import Fraction as Fr
    k = len(ps)
    a = [Fr(math.log(p)) for p in ps]
    T = sum(a)
    subs = []
    for r in range(k + 1):
        for S in combinations(range(k), r):
            subs.append(((-1) ** r, sum((a[i] for i in S), Fr(0))))

    def G(x):
        return sum((sg * (x - t) ** (k - 1) for sg, t in subs if x > t), Fr(0)) / math.factorial(k - 1)

    w_half = sum((sg * (T / 2 - t) for sg, t in subs if T / 2 > t), Fr(0))
    m = k - 2
    if m == 0:
        deriv = G(T / 2)
    else:
        gap = min(abs(T / 2 - t) for _, t in subs)
        h = gap * Fr(9, 10) / Fr(m, 2)
        deriv = sum((-1) ** j * math.comb(m, j) * G(T / 2 + (Fr(m, 2) - j) * h) for j in range(m + 1)) / h ** m
    random.seed(1)
    af = [float(x) for x in a]
    Tf = float(T)
    N, eps, hits = 400000, 0.02 * Tf, 0
    for _ in range(N):
        x = sum(random.random() * ai for ai in af)
        if abs(x - Tf / 2) < eps:
            hits += 1
    mc = hits / N / (2 * eps) * math.prod(af)
    return float(w_half), float(deriv), w_half == deriv, float(G(T / 2)), mc


def main():
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 300000
    f = factor_table(nmax)
    A, POS, NEG = exp_W_parts(nmax, f)
    signs = Counter()
    first_neg6 = None
    for n in range(2, nmax + 1):
        ps = f[n]
        if math.prod(ps) != n:
            continue
        k = len(ps)
        num, den = exp_W_fraction(n, A, POS, NEG)
        sg = (num > den) - (num < den)
        signs[k, sg] += 1
        # 1. reflection identity: (1 - mu) W = 2 Lambda  <=>  exp((1-mu)W) = exp(2 Lambda)
        mu = (-1) ** k
        if mu == -1:  # odd k: 2W = 2 Lambda
            target = n if k == 1 else 1  # exp(Lambda(n)) = p for primes, 1 otherwise
            assert num == target * den, n
        # 2. semiprimes
        if k == 2:
            assert num == ps[0] ** 2 * den, n
        # 4. largest prime above sqrt(n)
        if k >= 3 and ps[-1] ** 2 > n:
            assert num == den, n
        # 5. four factors: exp(W) = 1 / max(1, min(p1^4, (n/p4^2)^2))
        if k == 4:
            p1, p4 = ps[0], ps[-1]
            # compare num/den with 1/max(1, min(p1^4, n^2/p4^4)) using integers
            if p4 ** 2 >= n:
                assert num == den, n
            else:
                small = min(p1 ** 4 * p4 ** 4, n * n)  # = p4^4 * min(p1^4, n^2/p4^4)
                # exp(W) = p4^4 / small  when small > p4^4, else 1
                if small > p4 ** 4:
                    assert num * small == den * p4 ** 4, n
                else:
                    assert num == den, n
        if k == 6 and sg < 0 and first_neg6 is None:
            first_neg6 = n
    print(f"Checked all squarefree n <= {nmax}.")
    print("Counts by (number of prime factors k, sign of W):")
    for key in sorted(signs):
        print("   ", key, signs[key])
    assert signs[6, 1] > 0 and signs[6, -1] > 0
    print("First 6-factor n with W(n) < 0:", first_neg6, "=", "*".join(map(str, f[first_neg6])))
    assert first_neg6 == 182490

    # 7. a 6-factor example with every prime >= 11
    ex = [11, 13, 17, 19, 23, 1031]
    assert exact_sign(ex) == -1
    print("Rough 6-factor example with W < 0:", "*".join(map(str, ex)), "=", math.prod(ex),
          " W = %.6f" % W_float(ex))
    # an 8-factor example of each sign
    for ex8 in ([2, 3, 5, 7, 11, 13, 17, 19], [2, 3, 5, 7, 11, 13, 17, 1009]):
        print("8-factor", "*".join(map(str, ex8)), "sign", exact_sign(ex8), " W = %.6f" % W_float(ex8))

    # 8. box-spline form
    for ps in ([3, 7], [5, 11, 13, 17], [7, 11, 13, 17, 19, 23], [11, 13, 17, 19, 23, 1031]):
        w2, d, same, g, mc = box_spline_check(ps)
        print(f"box spline {ps}: W/2 = {w2:+.6f}, G^(k-2)(T/2) = {d:+.6f} (exactly equal: {same});"
              f"  G(T/2) = {g:.4f} vs Monte Carlo {mc:.4f}")
        assert same
        assert abs(g - mc) < 0.05 * g

    # limiting energy constants quoted in REFLECTION.md section 4
    c2 = 4 * (math.log(2) - 0.5)
    print("4*int_0^{1/2} t/(1-t) dt = %.6f ;  3 - 4 log 2 = %.6f ; sum = %.6f" % (c2, 3 - 4 * math.log(2), c2 + 3 - 4 * math.log(2)))
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
