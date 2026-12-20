#!/usr/bin/env python3
"""
Generate the coefficients of the geodesic series used in `src/geodesic_module.F90`.

The series are described in C. F. F. Karney, "Algorithms for geodesics",
J. Geodesy 87(1), 43-55 (2013), https://doi.org/10.1007/s00190-012-0578-z.
Here, they are expanded to any order, using exact (rational) arithmetic.

The layout of the coefficients is the same as in GeographicLib: each polynomial is
the integer numerators (highest power first), followed by the common denominator.

Usage:

    geodesic_series.py --check FILE         check the 6th order coefficients in FILE
    geodesic_series.py --update FILE ORDER  replace the REAL128 coefficients in FILE

Only the Python standard library is required.
"""

import re
import sys
from fractions import Fraction as Fr
from math import lcm

# A bivariate series is a dict {(i,j): c}, for the terms c * eps**i * n**j.
# All of them are truncated to i+j <= deg. The univariate ones just have j=0.


def add(a, b, s=1):
    c = dict(a)
    for k, v in b.items():
        c[k] = c.get(k, 0) + s * v
    return c


def mul(a, b, deg):
    c = {}
    for (i, j), v in a.items():
        if v:
            for (k, l), w in b.items():
                if i + j + k + l <= deg:
                    c[i + k, j + l] = c.get((i + k, j + l), 0) + v * w
    return c


def scale(a, s):
    return {k: v * s for k, v in a.items()}


def inverse(a, deg):
    """1/a, where the constant term of a is 1"""
    u = scale(add(a, {(0, 0): Fr(1)}, -1), -1)
    c = p = {(0, 0): Fr(1)}
    for _ in range(deg):
        p = mul(p, u, deg)
        c = add(c, p)
    return c


def binomials(p, deg):
    """coefficients of (1-x)**p"""
    b = [Fr(1)]
    for j in range(deg):
        b.append(-b[-1] * (p - j) / (j + 1))
    return b


def modulus(p, deg):
    """Fourier coefficients g[l] of |1-eps*z|**(2*p) = g[0] + sum(g[l]*(z**l + z**-l)), z = exp(2*i*sigma)"""
    b = binomials(p, deg)
    return [{(2 * j + l, 0): b[j] * b[j + l] for j in range((deg - l) // 2 + 1)} for l in range(deg + 1)]


def fourier_mul(a, b, deg):
    """product of two series of the form a[0] + sum(a[l]*(z**l + z**-l))"""
    c = [{} for _ in range(deg + 1)]
    for l in range(deg + 1):
        for k in range(-deg, deg + 1):
            if abs(l - k) <= deg:
                c[l] = add(c[l], mul(a[abs(k)], b[abs(l - k)], deg))
    return c


def series(N):
    """All of the series to order N, as {name: [polynomials]}, where a polynomial is a list of coefficients, highest power first"""
    out = {}

    def eps2_poly(a, first):  # polynomial in eps**2, for the powers of eps first, first+2, ...
        return [a.get((i, 0), Fr(0)) for i in range(first, N + 1, 2)][::-1]

    # I1, with the integrand sqrt(1+k2*sin(sigma)**2) = |1-eps*z|/(1-eps)
    g = modulus(Fr(1, 2), N)
    out['A1m1f'] = [eps2_poly(add(g[0], {(0, 0): Fr(1)}, -1), 0)]
    gi = inverse(g[0], N)
    C1 = {l: scale(mul(g[l], gi, N), Fr(1, l)) for l in range(1, N + 1)}
    out['C1f'] = [eps2_poly(C1[l], l) for l in C1]

    # reversion of tau = sigma + sum(C1[l]*sin(2*l*sigma)), using the Lagrange inversion theorem
    C1p = {l: {} for l in range(1, N + 1)}
    base = {s * l: scale(C1[l], s) for l in C1 for s in (1, -1)}
    power = {0: {(0, 0): Fr(1)}}
    fact = 1
    for k in range(1, N + 1):
        new = {}
        for m1, a in power.items():
            for m2, b in base.items():
                if abs(m1 + m2) <= N:
                    new[m1 + m2] = add(new.get(m1 + m2, {}), mul(a, b, N))
        power = new
        fact *= k
        # power = (2*i*B)**k ; the derivative d^(k-1)/dtau^(k-1) multiplies z**m by (2*i*m)**(k-1)
        for m in C1p:
            C1p[m] = add(C1p[m], scale(power.get(m, {}), Fr((-1)**k * m**(k - 1), fact)))
    out['C1pf'] = [eps2_poly(C1p[l], l) for l in C1p]

    # I2, with the integrand 1/sqrt(1+k2*sin(sigma)**2)
    h = modulus(Fr(-1, 2), N)
    t = mul(h[0], {(0, 0): Fr(1), (2, 0): Fr(-1)}, N)
    out['A2m1f'] = [eps2_poly(add(t, {(0, 0): Fr(1)}, -1), 0)]
    hi = inverse(h[0], N)
    out['C2f'] = [eps2_poly(scale(mul(h[l], hi, N), Fr(1, l)), l) for l in range(1, N + 1)]

    # I3, with the integrand (2-f)/(1+(1-f)*sqrt(1+k2*sin(sigma)**2)) = (1-eps)/(1-u), where
    # u = (eps*(1+n) - (1-n)*(|1-eps*z|-1))/2. The terms are up to degree N-1.
    D = N - 1
    g = modulus(Fr(1, 2), D)
    g[0] = add(g[0], {(0, 0): Fr(1)}, -1)
    u = [mul(x, {(0, 0): Fr(-1, 2), (0, 1): Fr(1, 2)}, D) for x in g]
    u[0] = add(u[0], {(1, 0): Fr(1, 2), (1, 1): Fr(1, 2)})
    one = [{(0, 0): Fr(1)}] + [{} for _ in range(D)]
    s = one
    for _ in range(D):  # 1/(1-u) = 1 + u*(1 + u*(...))
        s = fourier_mul(s, u, D)
        s[0] = add(s[0], {(0, 0): Fr(1)})
    s = [mul(x, {(0, 0): Fr(1), (1, 0): Fr(-1)}, D) for x in s]
    out['A3coeff'] = [[s[0].get((j, i), Fr(0)) for i in range(min(N - j - 1, j), -1, -1)] for j in range(N - 1, -1, -1)]
    si = inverse(s[0], D)
    out['C3coeff'] = []
    for l in range(1, N):
        c = scale(mul(s[l], si, D), Fr(1, l))
        out['C3coeff'] += [[c.get((j, i), Fr(0)) for i in range(min(N - j - 1, j), -1, -1)] for j in range(N - 1, l - 1, -1)]

    # I4, with the integrand -(t(ep2)-t(k2*sin(sigma)**2))/(ep2-k2*sin(sigma)**2)*sin(sigma)/2, where
    # t(x) = x + sqrt(1/x+1)*asinh(sqrt(x)), ep2 = 4*n/(1-n)**2, and k2 = 4*eps/(1-eps)**2
    r = [Fr(1)]  # asinh(sqrt(x))/sqrt(x*(1+x))
    for k in range(1, N + 1):
        r.append(-r[-1] * Fr(2 * k, 2 * k + 1))
    t = [r[0]] + [r[k] + r[k - 1] for k in range(1, N + 1)]
    t[1] += 1
    ep2 = {(0, i): Fr(4 * i) for i in range(1, D + 1)}
    k2 = {(i, 0): Fr(4 * i) for i in range(1, D + 1)}
    pe, pk = [{(0, 0): Fr(1)}], [{(0, 0): Fr(1)}]
    for _ in range(D):
        pe.append(mul(pe[-1], ep2, D))
        pk.append(mul(pk[-1], k2, D))
    C4 = [{} for _ in range(N)]
    sines = [Fr(1)] + [Fr(0)] * D  # sin(sigma)**(2*i+1) = sum(sines[l]*sin((2*l+1)*sigma))
    for i in range(N):
        q = {}  # coefficient of sin(sigma)**(2*i)
        for j in range(i + 1, N + 1):
            q = add(q, mul(pe[j - 1 - i], pk[i], D), t[j])
        for l in range(i + 1):
            C4[l] = add(C4[l], q, sines[l] / (2 * (2 * l + 1)))
        sines = [(2 * sines[l] - (sines[l - 1] if l > 0 else -sines[0]) - (sines[l + 1] if l < D else 0)) / 4
                 for l in range(N)]
    out['C4coeff'] = [[C4[l].get((j, i), Fr(0)) for i in range(N - j - 1, -1, -1)]
                      for l in range(N) for j in range(N - 1, l - 1, -1)]
    return out


def integers(polys):
    """numerators and common denominator of each polynomial"""
    out = []
    for p in polys:
        d = lcm(*(c.denominator for c in p))
        out.append([int(c * d) for c in p] + [d])
    return out


def find_function(text, name):
    i = re.search(r'(subroutine|real\(wp\) function) %s\(' % name, text).start()
    return i, re.compile(r'end (subroutine|function) %s\b' % name).search(text, i).start()


def check(filename):
    """compare with the 6th order coefficients in the source file"""
    text = open(filename).read()
    ok = True
    for name, polys in series(6).items():
        i, j = find_function(text, name)
        body = re.sub(r'#ifdef REAL128.*?#else', '', text[i:j], flags=re.S)
        old = re.search(r':: coeff = \[(.*?)\]', body, re.S).group(1)
        old = [int(x) for x in re.findall(r'-?\d+', old)]
        same = old == [x for p in integers(polys) for x in p]
        ok = ok and same
        print('%-8s %4d coefficients: %s' % (name, len(old), 'ok' if same else 'DIFFERENT'))
    return ok


def update(filename, N):
    """replace the coefficients in the REAL128 blocks of the source file"""
    text = open(filename).read()
    text, n = re.subn(r'(#ifdef REAL128\n  integer,parameter :: ord = )\d+', r'\g<1>%d' % N, text)
    assert n == 1
    for name, polys in series(N).items():
        i, j = find_function(text, name)
        # the arrays are split, since a statement is limited to 255 continuation lines (before Fortran 2023)
        items = ['%d.0_wp' % x for p in integers(polys) for x in p]
        chunks = [[]]
        for k, item in enumerate(items):
            lines = chunks[-1]
            if lines and len(lines[-1]) + len(item) + 4 <= 120:
                lines[-1] += ' ' + item + ','
            elif len(lines) < 200:
                lines.append('        ' + item + ',')
            else:
                chunks.append(['        ' + item + ','])
        new = '#ifdef REAL128\n    ! (generated by tools/geodesic_series.py)\n'
        names = ['coeff'] if len(chunks) == 1 else ['coeff%d' % (k + 1) for k in range(len(chunks))]
        for nm, lines in zip(names, chunks):
            size = 'ncoeff' if len(chunks) == 1 else '*'
            new += '    real(wp),dimension(%s),parameter :: %s = [ &\n' % (size, nm)
            new += ' &\n'.join(lines)[:-1] + ' ]\n'
        if len(chunks) > 1:
            new += '    real(wp),dimension(ncoeff),parameter :: coeff = [%s]\n' % ', '.join(names)
        new += '#else'
        body, n = re.subn(r'#ifdef REAL128.*?#else', lambda m: new, text[i:j], flags=re.S)
        assert n == 1, name
        text = text[:i] + body + text[j:]
    open(filename, 'w').write(text)


if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == '--check':
        sys.exit(0 if check(sys.argv[2]) else 1)
    elif len(sys.argv) == 4 and sys.argv[1] == '--update':
        update(sys.argv[2], int(sys.argv[3]))
    else:
        sys.exit(__doc__)
