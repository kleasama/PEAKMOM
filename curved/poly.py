"""Batch polynomials in two variables.  c[a, b, ...] multiplies r1^a r2^b; trailing axes are the batch."""
import numpy as np


def mul(p, q):
    out = np.zeros((p.shape[0] + q.shape[0] - 1, p.shape[1] + q.shape[1] - 1) + p.shape[2:], np.result_type(p, q))
    for a in range(p.shape[0]):
        for b in range(p.shape[1]):
            out[a:a + q.shape[0], b:b + q.shape[1]] += p[a, b]*q
    return out


def add(p, q):
    out = np.zeros((max(p.shape[0], q.shape[0]), max(p.shape[1], q.shape[1])) + p.shape[2:], np.result_type(p, q))
    out[:p.shape[0], :p.shape[1]] += p
    out[:q.shape[0], :q.shape[1]] += q
    return out


def powers(p, n):
    """[1, p, p^2, ..., p^n]."""
    out = [np.ones((1, 1) + p.shape[2:])]
    for _ in range(n):
        out.append(mul(out[-1], p))
    return out


def linear(c0, c1, c2):
    """c0 + c1 r1 + c2 r2."""
    out = np.zeros((2, 2) + np.shape(c0))
    out[0, 0], out[1, 0], out[0, 1] = c0, c1, c2
    return out


def evaluate(p, r):
    """p (A, A, B) at points r (B, n, 2): (B, n)."""
    x = [r[..., 0]**a for a in range(p.shape[0])]
    y = [r[..., 1]**b for b in range(p.shape[1])]
    out = 0.0
    for a in range(p.shape[0]):
        for b in range(p.shape[1]):
            out = out + p[a, b][:, None]*(x[a]*y[b])
    return out


def _times_linear(q, l):
    """q (c0 + c1 r1 + c2 r2) for l = (c0, c1, c2)."""
    out = np.zeros((q.shape[0] + 1, q.shape[1] + 1) + q.shape[2:], q.dtype)
    out[:-1, :-1] += l[0]*q
    out[1:, :-1] += l[1]*q
    out[:-1, 1:] += l[2]*q
    return out


def compose(p, l1, l2):
    """p(l1, l2) for linear l1, l2 = (c0, c1, c2): Horner in both variables.  Triangular p (a + b < A)."""
    n = p.shape[0]
    outer = np.zeros((1, 1) + p.shape[2:], p.dtype)
    for a in range(n - 1, -1, -1):
        inner = np.zeros((1, 1) + p.shape[2:], p.dtype)
        for b in range(n - 1 - a, -1, -1):
            inner = _times_linear(inner, l2)
            inner[0, 0] += p[a, b]
        outer = add(_times_linear(outer, l1), inner)
    return outer
