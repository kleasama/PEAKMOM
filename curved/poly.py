"""Batch polynomials in two variables.  c[a, b, ...] multiplies r1^a r2^b; trailing axes are the batch."""
import numpy as np


def mul(p, q):
    out = np.zeros((p.shape[0] + q.shape[0] - 1, p.shape[1] + q.shape[1] - 1) + p.shape[2:])
    for a in range(p.shape[0]):
        for b in range(p.shape[1]):
            out[a:a + q.shape[0], b:b + q.shape[1]] += p[a, b]*q
    return out


def add(p, q):
    out = np.zeros((max(p.shape[0], q.shape[0]), max(p.shape[1], q.shape[1])) + p.shape[2:])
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
    out = 0.0
    for a in range(p.shape[0]):
        for b in range(p.shape[1]):
            out = out + p[a, b][:, None]*r[..., 0]**a*r[..., 1]**b
    return out


def compose(p, P1, P2):
    """p(l1, l2) for the power lists P1 = powers(l1, .), P2 = powers(l2, .)."""
    out = np.zeros((1, 1) + p.shape[2:])
    for a in range(p.shape[0]):
        for b in range(p.shape[1]):
            out = add(out, p[a, b]*mul(P1[a], P2[b]))
    return out
