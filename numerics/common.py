"""Shared helpers for the reaction-layer computations.

Nothing here is specific to one section of the paper: Linán's extinction
correlation, a golden-section minimizer, the Thomas algorithm, and small
I/O utilities used by run_all.py.
"""

import csv
import json
import math
from pathlib import Path

E = math.e


def trapezoid(y, x):
    """Trapezoidal rule (numpy.trapezoid in NumPy 2, numpy.trapz before)."""
    import numpy as np
    f = getattr(np, "trapezoid", None) or getattr(np, "trapz")
    return f(y, x)


def linan_correlation(gamma):
    """Liñán's closed-form fit for the extinction Damköhler number,
    Da_E = e [x - x^2 + 0.26 x^3 + 0.055 x^4],  x = 1 - |gamma|
    (Liñán 1974, Eq. 82)."""
    x = 1.0 - abs(gamma)
    return E * (x - x * x + 0.26 * x ** 3 + 0.055 * x ** 4)


def golden_section(f, a, b, tol):
    """Minimize a unimodal f on [a, b] by golden-section search.

    Returns (x_min, f(x_min), number_of_iterations).  The bracket is narrowed
    by the golden ratio each iteration until it is shorter than tol.
    """
    gr = (math.sqrt(5.0) - 1.0) / 2.0
    c = b - gr * (b - a)
    d = a + gr * (b - a)
    fc, fd = f(c), f(d)
    it = 0
    while b - a > tol:
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - gr * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + gr * (b - a)
            fd = f(d)
        it += 1
    x = 0.5 * (a + b)
    return x, f(x), it


def thomas(a, b, c, d1, d2):
    """Thomas algorithm for a tridiagonal system with two right-hand sides.

    a: sub-diagonal (a[0] ignored), b: diagonal, c: super-diagonal
    (c[-1] ignored); d1, d2: right-hand sides.  One forward elimination
    sweep and one back substitution serve both right-hand sides, which is
    what the bordered Newton step needs (the residual and the Damkohler
    column).  Plain Python floats are used: for the few thousand unknowns
    here this is faster than looping over NumPy scalars.
    """
    a = list(map(float, a)); b = list(map(float, b)); c = list(map(float, c))
    d1 = list(map(float, d1)); d2 = list(map(float, d2))
    n = len(b)
    cp = [0.0] * n; p1 = [0.0] * n; p2 = [0.0] * n
    beta = b[0]
    cp[0] = c[0] / beta; p1[0] = d1[0] / beta; p2[0] = d2[0] / beta
    for i in range(1, n):
        ai = a[i]
        beta = b[i] - ai * cp[i - 1]
        if i < n - 1:
            cp[i] = c[i] / beta
        p1[i] = (d1[i] - ai * p1[i - 1]) / beta
        p2[i] = (d2[i] - ai * p2[i - 1]) / beta
    x1 = [0.0] * n; x2 = [0.0] * n
    x1[-1] = p1[-1]; x2[-1] = p2[-1]
    for i in range(n - 2, -1, -1):
        x1[i] = p1[i] - cp[i] * x1[i + 1]
        x2[i] = p2[i] - cp[i] * x2[i + 1]
    return x1, x2


class Results(dict):
    """A dict of named results that can be written as JSON."""

    def save(self, path):
        Path(path).write_text(json.dumps(self, indent=1, default=_jsonable),
                              encoding="utf-8")


def _jsonable(o):
    try:
        import numpy as np
        if isinstance(o, np.ndarray):
            return o.tolist()
        if isinstance(o, (np.floating, np.integer)):
            return o.item()
    except ImportError:
        pass
    raise TypeError("not JSON serializable: %r" % type(o))


def write_csv(path, header, rows):
    with open(path, "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        for r in rows:
            w.writerow(r)


def coords(points, fmt=("%.4f", "%.3f")):
    """pgfplots 'coordinates {...}' body from (x, y) pairs."""
    fx, fy = fmt
    return "".join("(" + fx % x + "," + fy % y + ")" for x, y in points)
