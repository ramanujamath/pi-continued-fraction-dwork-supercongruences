#!/usr/bin/env python3
"""Exact checks for "Dwork-type supercongruences for the convergents of a
Ramanujan Machine continued fraction for pi" (Anonymous).

Standard library only.  Run:  python3 verify.py
These are numerical safeguards; the proofs are in the paper.
"""
from fractions import Fraction as F
from math import comb, factorial, isqrt

HALF = F(1, 2)
MAX = 760  # largest index used for the Dwork-type checks


def is_prime(n):
    return n > 1 and all(n % d for d in range(2, isqrt(n) + 1))


def vp(x, p):
    """p-adic valuation of a rational number (a large number for 0)."""
    x = F(x)
    if x == 0:
        return 10**9
    v, a, b = 0, x.numerator, x.denominator
    while a % p == 0:
        a //= p
        v += 1
    while b % p == 0:
        b //= p
        v -= 1
    return v


def chi(p):
    return (-1) ** ((p - 1) // 2)


def hyp3f2(upper, lower, terms):
    """Sum of the first terms+1 terms of 3F2(upper; lower; 1)."""
    t = s = F(1)
    for k in range(terms):
        for u in upper:
            t *= u + k
        for l in lower:
            t /= l + k
        t /= k + 1
        s += t
    return s


def solutions(limit):
    """U_m and N_m for m < limit, from the normalised recurrence."""
    U, N = [F(1), F(14)], [F(3), F(44)]
    for m in range(2, limit):
        a = m * (2 * m + 1) * (5 * m - 4)
        b = 220 * m**3 - 176 * m**2 - 7 * m + 5
        c = 4 * (m - 1) * (2 * m - 1) * (5 * m + 1)
        for y in (U, N):
            y.append((b * y[-1] + c * y[-2]) / a)
    return U, N


U, N = solutions(MAX + 1)


def check_continued_fraction():
    """Recurrence for U, N agrees with the convergents of the fraction."""
    p0, p1, q0, q1, d = 1, -42, 0, 1, 1
    for m in range(1, 80):
        d *= m * (2 * m + 1) * (5 * m - 4)
        u, v = F((-1) ** m * p1, d), F((-1) ** m * q1, d)
        if u != U[m] or 3 * u - 6 * v != N[m]:
            return False
        a = -220 * m**3 - 484 * m**2 - 301 * m - 42
        b = 4 * m**2 * (2 * m + 1) ** 2 * (5 * m - 4) * (5 * m + 6)
        p0, p1 = p1, a * p1 + b * p0
        q0, q1 = q1, a * q1 + b * q0
    return True


def check_closed_forms():
    for m in range(80):
        u = (m + 1) * 2**m * hyp3f2([F(-m), -m - HALF, m + 3 * HALF], [F(1), 3 * HALF], m)
        poch = F(1)
        for j in range(m):
            poch *= 3 * HALF + j
        n = 2**m * factorial(m) / poch * hyp3f2([F(-m - 1), -m - HALF, F(m + 1)], [HALF, HALF], m + 1)
        if u != U[m] or n != N[m]:
            return False
    return True


def check_mod_p3():
    """Theorem 1.3 and Corollary 1.4 for 5 <= p < 200."""
    E = [1]  # E[i] is the Euler number E_{2i}
    for i in range(1, 100):
        E.append(-sum(comb(2 * i, 2 * j) * E[j] for j in range(i)))
    for p in filter(is_prime, range(5, 200)):
        c, e, t = chi(p), E[(p - 3) // 2], 2 ** (p - 1)
        leg2 = (-1) ** ((p * p - 1) // 8)
        diffs = (
            U[p - 1] - c * 8 ** (p - 1) + 5 * p**2 * e,
            U[(p - 1) // 2] - leg2 * (t - F((t - 1) ** 2, 8)),
            p * N[p - 1] - 3 * 8 ** (p - 1) + 16 * c * p**2 * e,
            p * N[p - 1] / U[p - 1] - 3 * c + p**2 * e,
        )
        if min(vp(x, p) for x in diffs) < 3:
            return False
    return True


def check_mod_p4():
    """Theorem 10.1 for 5 <= p < 200."""
    for p in filter(is_prime, range(5, 200)):
        q, h = p**4, p // 2

        def r(a, b=1):
            return a * pow(b, -1, q) % q

        def red(x):
            return r(x.numerator, x.denominator)

        t = sum(r(1, k * k) for k in range(1, p // 4 + 1))
        # H_{p-1} = -p^2 B_{p-3}/3 (mod p^3)
        b = -3 * (sum(pow(k, -1, p**3) for k in range(1, p)) % p**3 // p**2)
        hk = rr = 0
        for k in range(1, h + 1):
            hk += r(1, k)
            rr += (-1) ** k * hk * r(1, k * k)
        u = red(chi(p) * U[p - 1] / F(8) ** (p - 1))
        n = red(p * N[p - 1] / F(8) ** (p - 1))
        if (u - 1 + r(5, 4) * p**2 * t - p**3 * (r(81, 8) * b - 5 * rr)) % q:
            return False
        if (n - 3 + 4 * p**2 * t - p**3 * (r(94, 3) * b - 16 * rr)) % q:
            return False
    return True


def S(x):
    return U[x - 1] / F(8) ** (x - 1)


def S_star(x):
    return x * N[x - 1] / F(8) ** (x - 1)


def check_dwork():
    """Theorem 1.6 and Corollary 1.7 (m <= 60 when r = 1)."""
    for p in filter(is_prime, range(3, 380)):
        r = 1
        while p**r <= MAX:
            for m in range(1, MAX // p**r + 1):
                if r == 1 and m > 60:
                    break
                x, y = m * p**r, m * p ** (r - 1)
                if vp(S(x) - chi(p) * S(y), p) < 2 * r:
                    return False
                if 2 * m < p and vp(S_star(x) - S_star(y), p) < 2 * r:
                    return False
                if m == 1 and vp(S_star(x) / S(x) - chi(p) * S_star(y) / S(y), p) < 2 * r:
                    return False
            r += 1
    return True


def check_step_law():
    """Theorem 11.1 for 5 <= p < 200 and p^r <= MAX."""
    E = [1]
    for i in range(1, 100):
        E.append(-sum(comb(2 * i, 2 * j) * E[j] for j in range(i)))
    for p in filter(is_prime, range(5, 200)):
        c, r = chi(p), 1
        while p**r <= MAX:
            x, y = p**r, p ** (r - 1)
            t = c**r * p ** (2 * r) * E[(p - 3) // 2]
            diffs = (
                c**r * S(x) - c ** (r - 1) * S(y) + 5 * t,
                S_star(x) - S_star(y) + 16 * t,
                c**r * S_star(x) / S(x) - c ** (r - 1) * S_star(y) / S(y) + t,
            )
            if min(vp(d, p) for d in diffs) < 2 * r + 1:
                return False
            r += 1
    return True


# --- q-congruences modulo Phi_n(q)^2 -------------------------------------
# Work in F_l[[eps]] with q = z + eps and z of exact order n in F_l.
# A series is (v, c): eps^v * (c[0] + c[1] eps + ...).
PREC = 5


class Local:
    def __init__(self, n):
        self.n = n
        l = 10**6 // n * n + 1
        while not is_prime(l):
            l += n
        self.l = l
        for g in range(2, l):
            z = pow(g, (l - 1) // n, l)
            if all(pow(z, n // d, l) != 1 for d in range(2, n + 1) if n % d == 0 and is_prime(d)):
                self.z = z
                break

    def qpow(self, e):
        out, b = [], 1
        for j in range(PREC):
            out.append(b * pow(self.z, (e - j) % self.n, self.l) % self.l)
            b = b * ((e - j) % self.l) * pow(j + 1, -1, self.l) % self.l
        return 0, out

    def one_minus(self, e):
        """1 - q^e for e != 0."""
        c = [-x % self.l for x in self.qpow(e)[1]]
        c[0] = (c[0] + 1) % self.l
        v = 0
        while c[0] == 0:
            c = c[1:] + [0]
            v += 1
            assert v < PREC
        return v, c

    def mul(self, a, b):
        return a[0] + b[0], [sum(a[1][i] * b[1][j - i] for i in range(j + 1)) % self.l for j in range(PREC)]

    def inv(self, a):
        i0 = pow(a[1][0], -1, self.l)
        r = [i0]
        for j in range(1, PREC):
            r.append(-i0 * sum(a[1][i] * r[j - i] for i in range(1, j + 1)) % self.l)
        return -a[0], r

    def series(self, factors, terms, scale):
        """First two coefficients of sum_k q^{2k} prod(factors), q -> q^scale."""
        tot, t = [0, 0], (0, [1] + [0] * (PREC - 1))
        for k in range(terms + 1):
            u = self.mul(t, self.qpow(2 * k * scale))
            assert u[0] >= 0
            for j in range(u[0], 2):
                tot[j] = (tot[j] + u[1][j - u[0]]) % self.l
            if k == terms:
                break
            for e, power in factors(k):
                f = self.one_minus(scale * e)
                f = f if power > 0 else self.inv(f)
                for _ in range(abs(power)):
                    t = self.mul(t, f)
        return tot

    def S_q(self, x, scale=1):
        return self.series(
            lambda k: ((2 - 2 * x + 2 * k, 1), (1 - 2 * x + 2 * k, 2), (2 + 2 * k, -2), (2 - 4 * x + 2 * k, -1)),
            x - 1, scale)

    def S_star_q(self, x, scale=1):
        tot = self.series(
            lambda k: ((-2 * x + 2 * k, 1), (2 * x + 2 * k, 1), (1 - 2 * x + 2 * k, 1), (1 + 2 * k, -2), (2 + 2 * k, -1)),
            x, scale)
        b = (0, [1] + [0] * (PREC - 1))
        for i in range(1, x + 1):
            b = self.mul(b, self.one_minus(2 * i * scale))
            b = self.mul(b, self.inv(self.one_minus(2 * (x + i) * scale)))
        assert b[0] == 0
        return [2 * tot[0] * b[1][0] % self.l, 2 * (tot[0] * b[1][1] + tot[1] * b[1][0]) % self.l]


def check_q_congruences():
    """Theorem 7.2 at a primitive n-th root of unity in a finite field."""
    for n in (3, 5, 7, 9, 11, 15, 21):
        L = Local(n)
        for m in range(1, 7):
            c = L.qpow((n * n - 1) // 4 - m * n * (n - 1))[1]
            s = (-1) ** ((n - 1) // 2)
            r = L.S_q(m, n * n)
            if L.S_q(m * n) != [s * c[0] * r[0] % L.l, s * (c[0] * r[1] + c[1] * r[0]) % L.l]:
                return False
            if m <= 4 and L.S_star_q(m * n) != L.S_star_q(m, n * n):
                return False
    return True


if __name__ == "__main__":
    ok = True
    for name, test in (
        ("recurrence agrees with the continued fraction (m < 80)", check_continued_fraction),
        ("closed forms, Theorem 1.1 (m < 80)", check_closed_forms),
        ("congruences mod p^3, Theorem 1.3 and Corollary 1.4 (p < 200)", check_mod_p3),
        ("congruences mod p^4, Theorem 10.1 (p < 200)", check_mod_p4),
        ("Dwork-type congruences, Theorem 1.6 and Corollary 1.7", check_dwork),
        ("step law, Theorem 11.1 (p < 200)", check_step_law),
        ("q-congruences mod Phi_n(q)^2, Theorem 7.2", check_q_congruences),
    ):
        result = test()
        ok &= result
        print(("PASS  " if result else "FAIL  ") + name, flush=True)
    raise SystemExit(0 if ok else 1)
