"""Regression tests for SINTEF/Splipy #68 (straight-span frame transport)."""

from math import pi

import numpy as np
import pytest
from numpy.testing import assert_allclose
from scipy.spatial.transform import Rotation

from splipy import BSplineBasis
from splipy import curve_factory as cf, surface_factory as sf, volume_factory as vf
from splipy.utils.sweep import sweep_frames


def elbow(corrected=True):
    path = cf.line([1, 0, 0], [2.7, 0, 0])
    kwargs = {"xaxis": (0, 0, -1)} if corrected else {}
    arc = cf.circle_segment(pi / 2, 1.3, center=(2.7, 0, 1.3), normal=(0, -1, 0), **kwargs)
    return path.append(arc).append(cf.line([4, 0, 1.3], [4, 0, 10]))


def two_bends():
    path = cf.line([1, 0, 0], [2.7, 0, 0])
    path.append(cf.circle_segment(pi / 2, 1.3, center=(2.7, 0, 1.3), normal=(0, -1, 0), xaxis=(0, 0, -1)))
    path.append(cf.line([4, 0, 1.3], [4, 0, 4]))
    path.append(cf.circle_segment(pi / 2, 1.3, center=(4, 1.3, 4), normal=(-1, 0, 0), xaxis=(0, -1, 0)))
    return path.append(cf.line([4, 1.3, 5.3], [4, 6, 5.3]))


def polynomial_curve(f):
    basis = BSplineBasis(4, [-1.0] * 4 + [1.0] * 4)
    return cf.interpolate(f(np.array(basis.greville())), basis)


def check_frame(path, u, n, b):
    t = np.reshape(path.tangent(u), (-1, 3))
    assert_allclose(np.linalg.norm(n, axis=1), 1, atol=2e-11)
    assert_allclose(np.linalg.norm(b, axis=1), 1, atol=2e-11)
    assert_allclose(np.sum(n * b, axis=1), 0, atol=2e-11)
    assert_allclose(np.cross(n, b), t, atol=2e-11)


def jacobian(volume, path):
    u = np.linspace(0.0, 1.0, 5)
    w = np.linspace(path.start(0), path.end(0), 501)
    deriv = np.stack([volume.derivative(u, u, w, d=d) for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1))], axis=-1)
    return np.linalg.det(deriv)


def test_reported_elbow_binormal_flip_and_jacobian():
    path = elbow()
    u = path.bases[0].greville()
    old = path.binormal(u)
    assert np.min(np.sum(old[:-1] * old[1:], axis=1)) < -0.99
    n, b = sweep_frames(path, u)
    check_frame(path, u, n, b)
    assert_allclose(b, np.tile([0.0, -1.0, 0.0], (len(u), 1)), atol=1e-10)

    shape = sf.disc(1, type="square")
    j_old = jacobian(vf.sweep(path, shape, frame="frenet"), path)
    j_new = jacobian(vf.sweep(path, shape), path)
    assert np.count_nonzero(j_old < 0) > 0
    # The original rational square-disc map is singular at its four corners.
    # The rebuilt sweep preserves that exact profile rather than smoothing
    # its parametrization into a different polynomial shape.
    assert j_new.min() > -1e-10
    assert j_new[1:-1, 1:-1].min() > 0
    assert np.count_nonzero(np.abs(j_new) < 1e-10) == 4 * 501
    print(
        f"elbow Jacobian: {j_old.size} samples; "
        f"Frenet {np.count_nonzero(j_old < 0)} negative (min {j_old.min():.12g}); "
        f"transport {np.count_nonzero(j_new < -1e-10)} materially negative (min {j_new.min():.12g}); {np.count_nonzero(abs(j_new) < 1e-10)} inherited singular samples"
    )


def test_original_snippet_has_disconnected_arc_endpoints():
    # append assumes its arguments share endpoints. The unmodified report
    # currently violates that assumption, yielding real tangent corners.
    with pytest.raises(ValueError, match="continuous unit tangent"):
        vf.sweep(elbow(corrected=False), sf.disc(1, type="square"))


def test_factories_match_exact_planar_sections_at_collocation_points():
    path = elbow()
    w = path.bases[0].greville()
    b = np.tile([0.0, -1.0, 0.0], (len(w), 1))
    n = np.cross(b, path.tangent(w))
    profile = cf.line([0.2, -0.3], [0.7, 0.4])
    u = profile.bases[0].greville()
    points = profile(u)
    expected = (
        path(w)[:, None, :]
        + n[:, None, :] * points[None, :, 0, None]
        + b[:, None, :] * points[None, :, 1, None]
    )
    assert_allclose(sf.sweep(path, profile)(w, u), expected, atol=2e-10)
    shape = sf.square((0.5, 0.3)) + [0.2, -0.1]
    u, v = [basis.greville() for basis in shape.bases]
    pts = shape(u, v)
    expected = (
        path(w)[None, None, :, :]
        + n[None, None, :, :] * pts[:, :, None, 0, None]
        + b[None, None, :, :] * pts[:, :, None, 1, None]
    )
    assert_allclose(vf.sweep(path, shape)(u, v, w), expected, atol=2e-10)


def test_two_bends_in_distinct_planes_and_straight_span():
    path = two_bends()
    u = np.linspace(path.start(0), path.end(0), 201)
    n, b = sweep_frames(path, u)
    check_frame(path, u, n, b)
    knots = path.knots(0)
    middle = np.linspace(knots[2], knots[3], 17)
    _, bm = sweep_frames(path, middle)
    assert_allclose(bm, np.tile([0.0, -1.0, 0.0], (17, 1)), atol=2e-9)
    assert_allclose(b[-1], [0.0, 0.0, 1.0], atol=2e-9)
    # A later bend must not reset the frame to that bend's Frenet binormal.
    assert abs(np.dot(b[-1], [-1.0, 0.0, 0.0])) < 1e-9


def test_inflection_has_no_flip():
    path = polynomial_curve(lambda t: np.c_[t, t**3, 0 * t])
    u = np.linspace(-1, 1, 101)
    n, b = sweep_frames(path, u)
    check_frame(path, u, n, b)
    assert_allclose(b, np.tile([0, 0, -1], (len(u), 1)), atol=2e-10)
    assert np.dot(path.binormal(-0.5), path.binormal(0.5)) < -0.99


@pytest.mark.parametrize("direction", [[1, 0, 0], [0, 0, 1], [1, 2, 3], [1e-10, 0, 1]])
def test_straight_path(direction):
    path = cf.line([0, 0, 0], direction)
    u = np.linspace(0, 1, 13)
    n, b = sweep_frames(path, u)
    check_frame(path, u, n, b)
    assert_allclose(b, np.repeat(b[:1], len(u), axis=0), atol=1e-11)
    assert_allclose(n, np.repeat(n[:1], len(u), axis=0), atol=1e-11)


def test_collinear_nonzero_acceleration():
    # Frenet fallback handles a=0 only; a parallel to v is also degenerate.
    path = polynomial_curve(lambda t: np.c_[t + 0.15 * t**3, 0 * t, 0 * t])
    u = np.linspace(-1, 1, 21)
    with np.errstate(invalid="ignore"):
        assert not np.all(np.isfinite(path.binormal(-0.5)))
    n, b = sweep_frames(path, u)
    check_frame(path, u, n, b)
    assert_allclose(b, np.tile([0.0, -1.0, 0.0], (len(u), 1)), atol=1e-10)


def reference_transport(path, u, normal, *, periodic=False, steps_per_interval=400):
    """Independent discretization: shortest rotations between dense tangents.

    Does not use second derivatives, solve_ivp, or the proposed frame code.
    Unit-tangent polygon transport converges to Bishop transport.
    """
    dense = np.concatenate(
        [np.linspace(a, b, steps_per_interval, endpoint=False) for a, b in zip(u[:-1], u[1:])] + [u[-1:]]
    )
    t = path.tangent(dense)
    b = np.cross(t[0], normal)
    b /= np.linalg.norm(b)
    bs = [b.copy()]
    for prev, nxt in zip(t[:-1], t[1:]):
        k = np.cross(prev, nxt)
        d = np.dot(prev, nxt)
        b = b + np.cross(k, b) + np.cross(k, np.cross(k, b)) / (1 + d)
        b -= np.dot(b, nxt) * nxt
        b /= np.linalg.norm(b)
        bs.append(b.copy())
    bs = np.array(bs)
    if periodic:
        residual = np.arctan2(np.dot(t[0], np.cross(bs[-1], bs[0])), np.dot(bs[-1], bs[0]))
        pts = path(dense)
        length = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
        angle = residual * length / length[-1]
        bs = np.cos(angle)[:, None] * bs + np.sin(angle)[:, None] * np.cross(t, bs)
    return bs[::steps_per_interval]


def test_nonplanar_independent_reference_and_refinement():
    path = polynomial_curve(lambda t: np.c_[t, t**2, t**3])
    u = np.linspace(-1, 1, 17)
    seed = np.array([0.0, 0.0, 1.0])
    n, b = sweep_frames(path, u, seed)
    check_frame(path, u, n, b)
    coarse = reference_transport(path, u, seed, steps_per_interval=50)
    fine = reference_transport(path, u, seed, steps_per_interval=200)
    e1, e2 = np.max(np.abs(coarse - b)), np.max(np.abs(fine - b))
    print(f"independent transport errors: {e1:.8g}, {e2:.8g}")
    assert e2 < e1 / 8 and e2 < 2e-6
    nr, br = sweep_frames(path.clone().refine(4), u, seed)
    assert_allclose(br, b, atol=3e-9)
    assert_allclose(nr, n, atol=3e-9)


def test_rigid_transform_scale_parameterization_and_inputs_not_mutated():
    path = two_bends()
    t0, t1 = path.start(0), path.end(0)
    u = np.linspace(t0, t1, 57)
    cp = path.controlpoints.copy()
    n, b = sweep_frames(path, u)
    axis = np.array([1.0, 2.0, 3.0])
    axis /= np.linalg.norm(axis)
    R = Rotation.from_rotvec(0.8 * axis)
    transform = path.clone().rotate(0.8, axis).scale(3.7).translate([17.0, -32.0, 5.0])
    transform.reparam((10.0, 50.0))
    nn, bb = sweep_frames(transform, 10.0 + 40.0 * (u - t0) / (t1 - t0))
    assert_allclose(nn, R.apply(n), atol=3e-9)
    assert_allclose(bb, R.apply(b), atol=3e-9)
    assert_allclose(path.controlpoints, cp, atol=0)


def test_explicit_orientation_on_straight_path():
    path = cf.line([1.0, 3.0, 5.0], [3.0, 4.0, 5.0])
    u = np.linspace(0, 1, 11)
    n, b = sweep_frames(path, u, [0.0, 0.0, 1.0])
    assert_allclose(n, np.tile([0.0, 0.0, 1.0], (len(u), 1)), atol=1e-12)
    check_frame(path, u, n, b)


def test_periodic_planar_circle_and_surfaces():
    path = cf.circle(3).set_dimension(3)
    u = np.linspace(path.start(0), path.end(0), 65)
    n, b = sweep_frames(path, u)
    assert_allclose(b, np.tile([0.0, 0.0, 1.0], (len(u), 1)), atol=2e-10)
    check_frame(path, u, n, b)
    s = sf.sweep(path, cf.circle(0.15))
    v = vf.sweep(path, sf.disc(0.15, type="square"))
    assert_allclose(s(s.start(0), 0.1), s(s.end(0), 0.1), atol=1e-10)
    assert_allclose(v(0.7, 0.6, v.start(2)), v(0.7, 0.6, v.end(2)), atol=1e-10)


def test_periodic_nonplanar_holonomy():
    u = np.linspace(0, 2 * pi, 25)
    r = 2 + 0.4 * np.cos(3 * u)
    pts = np.c_[r * np.cos(u), r * np.sin(u), 0.5 * np.sin(2 * u) + 0.25 * np.sin(3 * u)]
    path = cf.cubic_curve(pts, cf.Boundary.PERIODIC)
    w = np.linspace(path.start(0), path.end(0), 41)
    seed = np.array([0.0, 0.0, 1.0])
    n, b = sweep_frames(path, w, seed)
    check_frame(path, w, n, b)
    assert_allclose(b[0], b[-1], atol=2e-10)
    raw = reference_transport(path, w, seed, periodic=False, steps_per_interval=100)
    ref = reference_transport(path, w, seed, periodic=True, steps_per_interval=200)
    gap = np.linalg.norm(raw[-1] - raw[0])
    err = np.max(np.abs(ref - b))
    print(f"periodic frame uncorrected seam gap {gap:.8g}, reference error {err:.8g}")
    assert gap > 1e-3
    assert err < 1e-5
    # Check closure from the left, not just wrapping end to start.
    _, left = sweep_frames(path, [path.end(0) - 1e-7], seed)
    assert_allclose(left[0], b[0], atol=2e-6)


def test_invalid_paths_and_modes():
    with pytest.raises(ValueError):
        sweep_frames(cf.line([0, 0, 0], [0, 0, 0]), [0, 1])
    with pytest.raises(ValueError):
        sweep_frames(cf.line([0, 0, 0], [1, 0, 0]), [0, 1], [1, 0, 0])
    with pytest.raises(ValueError):
        sweep_frames(cf.line([0, 0], [1, 0]), [0, 1])
    with pytest.raises(ValueError):
        sweep_frames(polynomial_curve(lambda t: np.c_[t * t, 0 * t, 0 * t]), [-1, 0, 1])
    path = cf.line([0, 0, 0], [1, 0, 0]).append(cf.line([1, 0, 0], [1, 1, 0]))
    with pytest.raises(ValueError, match="continuous unit tangent"):
        sweep_frames(path, [0, 1])
    with pytest.raises(ValueError):
        sf.sweep(path, cf.circle(0.1), frame="invalid")
    with pytest.raises(ValueError):
        vf.sweep(path, sf.square(), frame="frenet", initial_normal=[0, 0, 1])


def test_swept_rectangular_volume_converges_to_analytic_value():
    # An ideal centered rectangular cross-section swept along this simple
    # planar path has volume area * length. The shape itself is polynomial.
    shape = sf.square((0.4, 0.2)) - [0.2, 0.1]
    exact = 0.08 * (1.7 + 1.3 * pi / 2 + 8.7)
    errors = []
    for inserts in (0, 1, 3, 7):
        path = elbow()
        if inserts:
            path.refine(inserts)
        errors.append(abs(vf.sweep(path, shape).volume() - exact))
    print("analytic volume", exact, "absolute errors", errors)
    assert np.all(np.diff(errors) < 0)
    assert errors[-1] < 5e-6
