"""A shared sweep pipeline: validated path, frame, homogeneous construction."""

from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse.linalg import LinearOperator, onenormest, splu

from .sweep_path import SweepPath, perpendicular, rotate_about, unit


def _seed(t, initial_normal):
    if initial_normal is not None:
        n = np.asarray(initial_normal, dtype=float)
        if n.shape != (3,) or not np.all(np.isfinite(n)):
            raise ValueError("initial_normal must be a finite 3-vector")
        n = unit(n)
        if np.linalg.norm(np.cross(t, n)) <= 1e-12:
            raise ValueError("initial_normal must not be parallel to the path tangent")
        return unit(np.cross(t, n))
    ref = np.array([0.0, 0.0, 1.0])
    if np.linalg.norm(np.cross(t, ref)) < 1e-8:
        ref = np.array([1.0, 0.0, 0.0])
    return unit(np.cross(t, ref))


def _anchor(geometry):
    for i, (_, t, dt, _) in enumerate(geometry.samples):
        for j in range(5):
            if np.linalg.norm(dt[j]) > 1e-8:
                return i, j, unit(np.cross(t[j], dt[j]))
    return None


def _roll(t, a, b):
    return np.arctan2(np.dot(t, np.cross(a, b)), np.dot(a, b))


def _space_transport(g, params, first, anchor):
    """Bishop transport on local polynomial spans. Integrate length only for loops."""
    t = g.tangent(params)
    out = np.empty_like(t)
    lengths = np.empty(len(params))
    scale = sum(max(s[3]) for s in g.samples)
    current = first
    length = 0.0
    alignment = 0.0
    for i, (span, (_, ts, _, _)) in enumerate(zip(g.spans, g.samples)):
        current = perpendicular(current, ts[0])

        def rhs(q, state):
            _, tan, dt, speed = span.differential(q)
            derivative = -np.dot(state[:3], dt) * tan
            return np.r_[derivative, speed / scale] if g.periodic else derivative

        initial = np.r_[current, length] if g.periodic else current
        sol = solve_ivp(
            rhs,
            (0.0, 1.0),
            initial,
            method="DOP853",
            atol=2e-12,
            rtol=2e-10,
            max_step=0.25,
            dense_output=True,
        )
        if not sol.success or sol.sol is None:
            raise ValueError("Could not integrate sweep frame")
        idx = np.flatnonzero(
            (params >= span.lo) & ((params < span.hi) if i + 1 < len(g.spans) else (params <= span.hi))
        )
        if len(idx):
            states = sol.sol((params[idx] - span.lo) / (span.hi - span.lo)).T
            out[idx] = perpendicular(states[:, :3], t[idx])
            if g.periodic:
                lengths[idx] = states[:, 3]
        if anchor is not None and i == anchor[0]:
            _, j, target = anchor
            b = perpendicular(sol.sol(j / 4)[:3], ts[j])
            alignment = _roll(ts[j], b, target)
        current = perpendicular(sol.y[:3, -1], ts[-1])
        if g.periodic:
            length = sol.y[3, -1]
    roll = np.full(len(params), alignment)
    if g.periodic:
        roll += _roll(g.samples[0][1][0], current, first) * lengths / length
    return rotate_about(out, t, roll)


def sweep_frames(path, parameters, initial_normal=None):
    """Return N,B for a regular path; exact analytical planar transport or ODE.

    Periodic 3D frames close by distributing the principal residual roll
    by arc length. The input spline is not mutated.
    """
    g = SweepPath(path)
    params = g.parameters(parameters)
    t = g.tangent(params)
    t0 = g.samples[0][1][0]
    first = _seed(t0, initial_normal)
    anchor = _anchor(g) if initial_normal is None else None
    kind, axis = g.planar_axis()
    if kind == "line":
        b = perpendicular(np.broadcast_to(first, t.shape), t)
    elif kind == "plane":
        # A fixed plane normal is itself a Bishop frame. A constant
        # arbitrary roll about each tangent gives all other Bishop frames.
        axis = perpendicular(axis, t0)
        angle = _roll(t0, axis, first)
        if anchor is not None:
            i, j, target = anchor
            ta = g.samples[i][1][j]
            angle = _roll(ta, perpendicular(axis, ta), target)
        b = rotate_about(perpendicular(np.broadcast_to(axis, t.shape), t), t, angle)
    else:
        b = _space_transport(g, params, first, anchor)
    b = perpendicular(b, t)
    return np.cross(b, t), b


def _homogeneous(obj):
    cp = np.asarray(obj.controlpoints, dtype=float)
    if not np.all(np.isfinite(cp)):
        raise ValueError("Nonfinite sweep control points")
    if obj.rational:
        w = cp[..., -1]
        if np.any(w <= 0):
            raise ValueError("Sweep requires positive rational weights")
        # A common positive scale is only a homogeneous gauge. Normalize
        # it before taking tensor products (otherwise two valid high-weight
        # inputs can overflow although their Euclidean geometry is small).
        gauge = np.max(w)
        w = w / gauge
        if np.any(w == 0):
            raise ValueError("Rational weight range exceeds numerical resolution")
        return cp[..., :-1] / gauge, w
    return cp, np.ones(cp.shape[:-1])


def _fit_frame_fields(path, initial_normal, frame_tolerance, max_refinements):
    """Interpolate weighted frames, testing between collocation points when requested."""
    if frame_tolerance is not None:
        if not np.isfinite(frame_tolerance) or frame_tolerance <= 0:
            raise ValueError("frame_tolerance must be finite and positive")
        if not isinstance(max_refinements, int) or not 0 <= max_refinements <= 12:
            raise ValueError("max_refinements must be an integer from 0 to 12")
        path = path.clone()
    for iteration in range((max_refinements + 1) if frame_tolerance is not None else 1):
        xyz, w = _homogeneous(path)
        basis = path.bases[0]
        u = basis.greville()
        if frame_tolerance is not None:
            knots = basis.knot_spans()
            # Three interior probes per span, distinct from the interpolation nodes.
            probes = (
                knots[:-1, None] + np.diff(knots)[:, None] * np.array([0.2113248654, 0.5, 0.7886751346])
            ).ravel()
            queries = np.r_[u, probes, basis.start()]
        else:
            queries = u
        n, b = sweep_frames(path, queries, initial_normal)
        a = basis.evaluate(u, sparse=True).tocsc()
        W = a @ w
        rhs = np.hstack((W[:, None] * n[: len(u)], W[:, None] * b[: len(u)]))
        try:
            lu = splu(a)
        except RuntimeError as exc:
            raise ValueError("Sweep frame interpolation is singular") from exc
        inverse = LinearOperator(
            a.shape, matvec=lambda x: lu.solve(x), rmatvec=lambda x: lu.solve(x, trans="T")
        )
        estimate = float(np.max(np.asarray(abs(a).sum(axis=0)))) * onenormest(inverse)
        field = lu.solve(rhs)
        if (
            not np.isfinite(estimate)
            or estimate > 1e12
            or not np.all(np.isfinite(field))
            or np.max(np.abs(a @ field - rhs)) > 1e-10 * np.max(np.abs(rhs))
        ):
            raise ValueError("Sweep frame interpolation is ill-conditioned")
        if frame_tolerance is None:
            break
        check = basis.evaluate(probes, sparse=True)
        actual = (check @ field) / (check @ w)[:, None]
        target = np.hstack((n[len(u) : -1], b[len(u) : -1]))
        error = np.maximum(
            np.linalg.norm(actual[:, :3] - target[:, :3], axis=1),
            np.linalg.norm(actual[:, 3:] - target[:, 3:], axis=1),
        )
        bad = np.max(error.reshape(-1, 3), axis=1) > frame_tolerance
        if not np.any(bad):
            break
        if iteration == max_refinements:
            raise ValueError("Sweep frame tolerance not attained within refinement budget")
        mids = (knots[:-1] + knots[1:]) / 2
        if len(u) + np.count_nonzero(bad) > 4096:
            raise ValueError("Sweep frame refinement exceeds control point budget")
        # Freeze the original global roll across refinements; never re-anchor
        # from potentially different curvature samples after knot insertion.
        initial_normal = n[-1]
        path.insert_knot(mids[bad])
    return path, xyz, w, field


def sweep_control_net(path, shape, initial_normal=None, *, frame_tolerance=None, max_refinements=6):
    """Return path basis, homogeneous tensor-product control net, path first.

    The centerline and profile weights/control coefficients are reused exactly,
    up to an irrelevant homogeneous scale and optional exact knot insertion.
    Only the two moving-frame fields are interpolated along the path.
    """
    xy, v = _homogeneous(shape)
    if shape.dimension not in (2, 3):
        raise ValueError("Sweep profile must be two- or three-dimensional")
    if shape.dimension == 3:
        scale = max(np.max(np.abs(xy / v[..., None])), np.finfo(float).tiny)
        if np.max(np.abs(xy[..., 2] / v)) > 1e-12 * scale:
            raise ValueError("Sweep profile must lie in the xy-plane")
    path, xyz, w, field = _fit_frame_fields(path, initial_normal, frame_tolerance, max_refinements)
    nc, bc = field[:, :3], field[:, 3:]
    # Tensor separability: H_ij = (X_i*v_j + WN_i*x_j + WB_i*y_j, w_i*v_j).
    ext = (slice(None),) + (None,) * shape.pardim
    y = xyz[ext] * v[None, ..., None] + nc[ext] * xy[None, ..., 0, None] + bc[ext] * xy[None, ..., 1, None]
    rational = path.rational or shape.rational
    if rational:
        y = np.concatenate((y, (w[ext] * v[None, ...])[..., None]), axis=-1)
    if not np.all(np.isfinite(y)):
        raise ValueError("Nonfinite sweep control net")
    return path.bases[0], y, rational


def audit_sweep(obj, samples_per_span=5, *, tolerance=1e-10, max_points=2_000_000):
    """Sample rank and orientation of a swept surface or volume.

    This is a diagnostic, not a proof of injectivity or regularity. Samples
    include each span's endpoints and interior; knots use the library's
    default derivative side. The dimensionless metric is the signed triple
    product (volume) or area (surface), divided by the product of the
    derivative lengths. Degenerate profile corners are reported separately
    from negatively oriented volume samples.
    """
    if obj.dimension != 3 or obj.pardim not in (2, 3):
        raise ValueError("Expected a surface or volume in 3D")
    if not isinstance(samples_per_span, int) or samples_per_span < 2:
        raise ValueError("samples_per_span must be an integer >= 2")
    if not np.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("tolerance must be positive and finite")
    if not isinstance(max_points, int) or max_points < 1:
        raise ValueError("max_points must be a positive integer")
    sizes = [(len(b.knot_spans()) - 1) * (samples_per_span - 1) + 1 for b in obj.bases]
    if np.prod(sizes, dtype=float) > max_points:
        raise ValueError("Sweep audit exceeds sample budget")
    axes = []
    for basis in obj.bases:
        knots = basis.knot_spans()
        axes.append(
            np.unique(
                np.concatenate([np.linspace(a, b, samples_per_span) for a, b in zip(knots[:-1], knots[1:])])
            )
        )
    if np.prod([len(a) for a in axes], dtype=float) > max_points:
        raise ValueError("Sweep audit exceeds sample budget")
    d = [obj.derivative(*axes, d=tuple(int(i == j) for i in range(obj.pardim))) for j in range(obj.pardim)]
    lengths = [np.linalg.norm(v, axis=-1) for v in d]
    # Normalize each derivative before taking products (scale independent).
    with np.errstate(divide="ignore", invalid="ignore"):
        nd = [
            np.divide(v, l[..., None], out=np.zeros_like(v), where=l[..., None] > 0)
            for v, l in zip(d, lengths)
        ]
    if obj.pardim == 3:
        metric = np.sum(np.cross(nd[0], nd[1]) * nd[2], axis=-1)
    else:
        metric = np.linalg.norm(np.cross(nd[0], nd[1]), axis=-1)
    finite = np.isfinite(metric) & np.logical_and.reduce([np.isfinite(l) for l in lengths])
    rank_bad = np.logical_or.reduce([l == 0 for l in lengths])
    negative = finite & ~rank_bad & (metric < -tolerance)
    singular = finite & (rank_bad | (abs(metric) <= tolerance))
    return {
        "sample_count": int(metric.size),
        "negative": int(np.count_nonzero(negative)),
        "singular": int(np.count_nonzero(singular)),
        "nonfinite": int(np.count_nonzero(~finite)),
        "min_normalized": float(np.min(metric[finite])) if np.any(finite) else None,
        "scope": "sampled local differential geometry; not a global certificate",
    }
