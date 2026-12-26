"""Validated, scale-normalized, piecewise homogeneous geometry for sweeps."""

from __future__ import annotations

from math import comb

import numpy as np
from scipy.interpolate import BSpline, PPoly


def unit(v):
    norm = np.linalg.norm(v, axis=-1, keepdims=True)
    if np.any(~np.isfinite(norm)) or np.any(norm == 0):
        raise ValueError("Sweep requires a regular path and nonzero frame vectors")
    return v / norm


def perpendicular(v, t):
    return unit(v - np.sum(v * t, axis=-1, keepdims=True) * t)


def rotate_about(v, t, angle):
    angle = np.asarray(angle)[..., None]
    return np.cos(angle) * v + np.sin(angle) * np.cross(t, v)


def _bernstein(power):
    """Convert ascending power coefficients on [0,1] to Bernstein."""
    n = len(power) - 1
    return np.array([sum(comb(k, j) / comb(n, j) * power[j] for j in range(k + 1)) for k in range(n + 1)])


def _bisect_bernstein(b):
    levels = [b]
    while len(levels[-1]) > 1:
        levels.append((levels[-1][:-1] + levels[-1][1:]) / 2)
    return np.array([a[0] for a in levels]), np.array([a[-1] for a in levels[::-1]])


def _verify_nonzero(b):
    """Conservative floating-point Bernstein subdivision regularity check.

    If the control hull is strictly on one side of a coordinate plane,
    the polynomial vector cannot vanish. Subdivide ambiguous intervals.
    A near-zero derivative or unresolved bound is rejected, not accepted.
    """
    scale = np.max(np.abs(b))
    if not np.isfinite(scale) or scale == 0:
        raise ValueError("Sweep path has zero or nonfinite derivative")
    tol = 2e-12 * scale
    pending = [(b, 0)]
    visits = 0
    while pending:
        visits += 1
        if visits > 4096:
            raise ValueError("Path regularity subdivision budget exhausted")
        a, depth = pending.pop()
        if np.any(np.min(a, axis=0) > tol) or np.any(np.max(a, axis=0) < -tol):
            continue
        if depth >= 28 or np.max(np.abs(a)) <= tol:
            raise ValueError("Cannot verify nonvanishing path speed on a knot span")
        left, right = _bisect_bernstein(a)
        pending.extend(((left, depth + 1), (right, depth + 1)))


class Span:
    def __init__(self, lo, hi, h):
        self.lo, self.hi, self.h = lo, hi, h
        self.dh = np.polynomial.polynomial.polyder(h, axis=0)
        self.ddh = np.polynomial.polynomial.polyder(self.dh, axis=0)
        # Rational velocity numerator H' w - H w' is polynomial.
        mul = np.polynomial.polynomial.polymul
        terms = [
            np.polynomial.polynomial.polysub(mul(self.dh[:, i], h[:, 3]), mul(h[:, i], self.dh[:, 3]))
            for i in range(3)
        ]
        size = max(map(len, terms))
        power = np.column_stack([np.pad(x, (0, size - len(x))) for x in terms])
        _verify_nonzero(_bernstein(power))

    def differential(self, q):
        h = np.polynomial.polynomial.polyval(q, self.h).T
        d = np.polynomial.polynomial.polyval(q, self.dh).T
        dd = np.polynomial.polynomial.polyval(q, self.ddh).T
        w = h[..., 3, None]
        x = h[..., :3] / w
        v = (d[..., :3] - x * d[..., 3, None]) / w
        a = (dd[..., :3] - 2 * v * d[..., 3, None] - x * dd[..., 3, None]) / w
        speed = np.linalg.norm(v, axis=-1)
        t = unit(v)
        dt = (a - np.sum(a * t, axis=-1, keepdims=True) * t) / speed[..., None]
        if not np.all(np.isfinite(dt)):
            raise ValueError("Nonfinite path derivatives")
        return x, t, dt, speed


class SweepPath:
    """Original B-spline parameterization, evaluated as local polynomials.

    Normalize geometry and domain before polynomial conversion. Positive
    rational weights guarantee a nonzero denominator on the domain.
    """

    def __init__(self, path):
        if path.dimension != 3:
            raise ValueError("Sweep frames require a three-dimensional path")
        b = path.bases[0]
        if b.order < 2:
            raise ValueError("Sweep requires a positive-degree path")
        self.start, self.end = b.start(), b.end()
        self.periodic = b.periodic >= 0
        if not self.end > self.start:
            raise ValueError("Sweep requires a nonempty path")
        cp = np.array(path.controlpoints, dtype=float, copy=True)
        if not np.all(np.isfinite(cp)):
            raise ValueError("Nonfinite path control points")
        w = cp[:, 3] if path.rational else np.ones(len(cp))
        if np.any(w <= 0):
            raise ValueError("Sweep requires positive rational path weights")
        p = cp[:, :3] / w[:, None] if path.rational else cp[:, :3]
        origin = p[0].copy()
        p = p - origin
        scale = np.max(np.abs(p))
        if not np.isfinite(scale) or scale == 0:
            raise ValueError("Sweep requires a nonconstant path")
        p = p / scale
        w = w / np.max(w)
        if np.any(w == 0):
            raise ValueError("Rational weight range exceeds numerical resolution")
        h = np.column_stack((p * w[:, None], w))
        self.points = p
        # Splipy periodic basis sums coefficients with indices modulo n.
        n = len(b.knots) - b.order
        h = h[np.arange(n) % len(h)]
        knots = (b.knots - self.start) / (self.end - self.start)
        polynomials = [PPoly.from_spline(BSpline(knots, h[:, k], b.order - 1)) for k in range(4)]
        edges = np.unique(knots[(knots >= 0) & (knots <= 1)])
        self.spans = []
        for lo, hi in zip(edges[:-1], edges[1:]):
            j = np.searchsorted(knots, lo, side="right") - 1
            local = np.column_stack([pp.c[:, j][::-1] for pp in polynomials])
            local *= ((hi - lo) ** np.arange(len(local)))[:, None]
            self.spans.append(Span(lo, hi, local))
        if not self.spans:
            raise ValueError("Empty sweep path")
        self.edges = edges
        self.samples = [s.differential(np.array([0.0, 0.25, 0.5, 0.75, 1.0])) for s in self.spans]
        joins = list(zip(self.samples[:-1], self.samples[1:]))
        if self.periodic:
            joins.append((self.samples[-1], self.samples[0]))
        for a, b in joins:
            if np.linalg.norm(a[0][-1] - b[0][0]) > 2e-10:
                raise ValueError("Sweep requires a continuous path position at knots")
            if np.linalg.norm(a[1][-1] - b[1][0]) > 1e-7:
                raise ValueError("Sweep requires a continuous unit tangent at knots")

    def parameters(self, values):
        a = np.asarray(values, dtype=float).reshape(-1)
        if not np.all(np.isfinite(a)):
            raise ValueError("Sweep parameters must be finite")
        a = (a - self.start) / (self.end - self.start)
        if self.periodic:
            return np.mod(a, 1.0)
        if np.any(a < -1e-14) or np.any(a > 1 + 1e-14):
            raise ValueError("Sweep parameters outside path domain")
        return np.clip(a, 0, 1)

    def tangent(self, params):
        result = np.empty((len(params), 3))
        ids = np.minimum(np.searchsorted(self.edges, params, side="right") - 1, len(self.spans) - 1)
        for i, s in enumerate(self.spans):
            idx = np.flatnonzero(ids == i)
            if len(idx):
                result[idx] = s.differential((params[idx] - s.lo) / (s.hi - s.lo))[1]
        return result

    def planar_axis(self):
        # The control polygon lives in the affine hull of the resulting
        # positive-weight curve. Only accept near-roundoff planarity.
        _, sigma, v = np.linalg.svd(self.points, full_matrices=False)
        if len(sigma) < 2 or sigma[1] <= 2e-13 * sigma[0]:
            return "line", None
        if len(sigma) < 3 or sigma[2] <= 2e-13 * sigma[0]:
            return "plane", v[-1]
        return "space", None
