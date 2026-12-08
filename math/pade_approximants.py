#!/usr/bin/env python3
"""
Generates the Pade approximants of the loop functions F1C, ..., F4N
and G3, G4 around x = 1 and of f_PS(z) around z = 1/4 (as a function
of x = 4z around x = 1), which are used in src/gm2_ffunctions.cpp .

The approximants are rational functions P(t)/Q(t) in the variable

   t = (x - 1)/(x + 1),

which maps the branch cut of the loop functions at x <= 0 to |t| >= 1.
Compared to an expansion in x - 1, this improves the condition of the
evaluation of P and Q in double precision arithmetic.

For each function the [m/m] approximant with the smallest m is chosen,
such that in the window |x - 1| < w

 * the approximation error is below 1e-16,
 * the error in double precision arithmetic is below 1e-15,
 * the denominator Q has no root with |t| < 0.9 (no spurious poles).

Usage: python3 pade_approximants.py > tables.cpp

Requires mpmath.
"""

import sys
from mpmath import mp, mpf, pade, polyval, polyroots, exp, pi, linspace, log, polylog, sqrt

mp.dps = 80


def Li2(z):
    return polylog(2, z)


# loop functions, Eqs (6.3), (6.4) arxiv:1311.1775 and Eqs (21), (22),
# (49), (50) arxiv:hep-ph/0609168


def G3(x):
    return ((x - 1)*(x - 3) + 2*log(x))/(2*(x - 1)**3)


def G4(x):
    return ((x - 1)*(x + 1) - 2*x*log(x))/(2*(x - 1)**3)


def F1C(x):
    return 2/(1 - x)**4*(2 + 3*x - 6*x**2 + x**3 + 6*x*log(x))


def F2C(x):
    return 3/(2*(1 - x)**3)*(-3 + 4*x - x**2 - 2*log(x))


def F3C(x):
    l = log(x)
    return 4/(141*(1 - x)**4)*((1 - x)*(151*x**2 - 335*x + 592)
                               + 6*(21*x**3 - 108*x**2 - 93*x + 50)*l
                               - 54*x*(x**2 - 2*x - 2)*l**2
                               - 108*x*(x**2 - 2*x + 12)*Li2(1 - x))


def F4C(x):
    l = log(x)
    return -mpf(9)/(122*(1 - x)**3)*(8*(x**2 - 3*x + 2)
                                     + (11*x**2 - 40*x + 5)*l
                                     - 2*(x**2 - 2*x - 2)*l**2
                                     - 4*(x**2 - 2*x + 9)*Li2(1 - x))


def F1N(x):
    return 2/(1 - x)**4*(1 - 6*x + 3*x**2 + 2*x**3 - 6*x**2*log(x))


def F2N(x):
    return 3/(1 - x)**3*(1 - x**2 + 2*x*log(x))


def F3N(x):
    return 4/(105*(1 - x)**4)*((1 - x)*(-97*x**2 - 529*x + 2)
                               + 6*x**2*(13*x + 81)*log(x)
                               + 108*x*(7*x + 4)*Li2(1 - x))


def F4N(x):
    return -mpf(9)/(4*(1 - x)**3)*((x + 3)*(x*log(x) + x - 1)
                                   + (6*x + 2)*Li2(1 - x))


def FPS(x):
    """f_PS(z) with z = x/4, Eq (70) arxiv:hep-ph/0609168, analytic at x = 1"""
    z = x/4
    y = sqrt(1 - 4*z)
    return 2*z/y*(Li2(1 - (1 - y)/(2*z)) - Li2(1 - (1 + y)/(2*z)))


def taylor_t(f, n, r=mpf('0.6'), K=512):
    """Taylor coefficients of f(x(t)) at t = 0 from the Cauchy integral on |t| = r"""
    vals = [f((1 + r*exp(2j*pi*k/K))/(1 - r*exp(2j*pi*k/K))) for k in range(K)]
    return [sum(v*exp(-2j*pi*k*m/K) for k, v in enumerate(vals)).real/K/r**m
            for m in range(n)]


def horner_double(c, t):
    r = 0.0
    for ci in reversed(c):
        r = r*t + ci
    return r


def check(f, c, m, w):
    """returns the coefficients and the errors of the [m/m] approximant"""
    p, q = pade(c, m, m)
    nearest_pole = min(abs(z) for z in polyroots(q[::-1], maxsteps=400, extraprec=400))
    pd, qd = [float(v) for v in p], [float(v) for v in q]
    err_pade = err_double = mpf(0)
    for d in linspace(-w, w, 1601):
        if abs(d) < mpf('1e-3'):
            continue
        exact = f(1 + d)
        x = float(1 + d)
        t = (x - 1)/(x + 1)
        tm = d/(d + 2)
        err_pade = max(err_pade, abs(polyval(p[::-1], tm)/polyval(q[::-1], tm)/exact - 1))
        err_double = max(err_double, abs(horner_double(pd, t)/horner_double(qd, t)/exact - 1))
    return pd, qd, nearest_pole, err_pade, err_double


def cxx_array(name, vals):
    s = [f'{v:+.16e}' for v in vals]
    rows = ['   ' + ', '.join(s[k:k + 4]) for k in range(0, len(s), 4)]
    return f'const double {name}[{len(vals)}] = {{\n' + ',\n'.join(rows) + '\n};\n'


def main():
    funcs = [('G3', G3, 0.5), ('G4', G4, 0.5),
             ('F1C', F1C, 0.4), ('F2C', F2C, 0.4), ('F3C', F3C, 0.4), ('F4C', F4C, 0.4),
             ('F1N', F1N, 0.4), ('F2N', F2N, 0.4), ('F3N', F3N, 0.4), ('F4N', F4N, 0.4),
             ('FPS', FPS, 0.2)]
    out = []

    for name, f, w in funcs:
        c = taylor_t(f, 30)
        for m in range(6, 14):
            pd, qd, pole, err_pade, err_double = check(f, c, m, w)
            ok = err_pade < 1e-16 and err_double < 1e-15 and pole > 0.9
            print(f'{name:4s} [{m}/{m}] |x-1| < {w}: approximation error {float(err_pade):.1e}, '
                  f'double precision error {float(err_double):.1e}, '
                  f'nearest pole |t| = {float(pole):.3f}{"  <-- chosen" if ok else ""}',
                  file=sys.stderr)
            if ok:
                out.append(f'/// [{m}/{m}] Pade approximant of {name}(x) in t = (x - 1)/(x + 1), '
                           f'|x - 1| < {w}\n'
                           + cxx_array(f'{name}_PADE_P', pd) + cxx_array(f'{name}_PADE_Q', qd))
                break
        else:
            sys.exit(f'{name}: no Pade approximant found')

    print('\n'.join(out))


if __name__ == '__main__':
    main()
