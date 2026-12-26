"""Additional independent tests of homogeneous sweep assembly and path preflight."""

from math import pi
from time import perf_counter
import numpy as np
import pytest
from numpy.testing import assert_allclose
from splipy import BSplineBasis, Curve
from splipy import curve_factory as cf, surface_factory as sf, volume_factory as vf
from splipy.utils.sweep import sweep_frames, audit_sweep
from splipy.utils.sweep_path import SweepPath
from tests.sweep_transport_test import elbow, two_bends, polynomial_curve


def test_exact_rational_circle_on_straight_path():
    p = cf.line([0.0, 0.0, 0.0], [0.0, 0.0, 3.0])
    profile = cf.circle(2)
    s = sf.sweep(p, profile, initial_normal=[1, 0, 0])
    assert s.rational
    u = np.linspace(0, 1, 13)
    v = np.linspace(profile.start(0), profile.end(0), 137)
    x = s(u, v)
    assert_allclose(np.linalg.norm(x[..., :2], axis=-1), 2, atol=2e-13)
    assert_allclose(x[..., 2], np.broadcast_to(3 * u[:, None], x.shape[:2]), atol=2e-13)
    assert_allclose(x[..., :2], np.broadcast_to(profile(v)[None, ...], x[..., :2].shape), atol=2e-13)


def test_elbow_exact_rational_centerline_and_sections_between_greville_nodes():
    p = elbow()
    profile = cf.circle(0.27)
    s = sf.sweep(p, profile)
    u = np.linspace(p.start(0), p.end(0), 147)
    v = np.linspace(profile.start(0), profile.end(0), 43)
    binormal = np.broadcast_to([0.0, -1.0, 0.0], (len(u), 3))
    normal = np.cross(binormal, p.tangent(u))
    y = profile(v)
    expected = (
        p(u)[:, None, :]
        + normal[:, None, :] * y[None, :, 0, None]
        + binormal[:, None, :] * y[None, :, 1, None]
    )
    err = np.max(np.abs(s(u, v) - expected))
    print("exact elbow surface error", err)
    assert err < 1e-12
    sh = sf.disc(0.27, type="square")
    vol = vf.sweep(p, sh)
    center = vol(0.5, 0.5, u)[0, 0]
    assert_allclose(center, p(u), atol=2e-13)
    assert vol.rational


def test_nonplanar_centerline_is_exact_even_when_frames_approximate():
    p = two_bends()
    sh = sf.square((0.2, 0.4)) - [0.1, 0.2]
    v = vf.sweep(p, sh)
    u = np.linspace(p.start(0), p.end(0), 193)
    assert_allclose(v(0.5, 0.5, u)[0, 0], p(u), atol=5e-13)
    assert_allclose(
        v.controlpoints[..., 3],
        np.broadcast_to(p.controlpoints[None, None, :, 3], v.controlpoints.shape[:-1]),
        atol=1e-14,
    )


def test_rational_profile_exact_at_every_path_collocation_point():
    p = two_bends()
    sh = sf.disc(0.3, type="square")
    vol = vf.sweep(p, sh, initial_normal=[0, 1, 0])
    t = p.bases[0].greville()
    n, b = sweep_frames(p, t, [0, 1, 0])
    uv = np.linspace(0, 1, 17)
    xy = sh(uv, uv)
    expected = (
        p(t)[None, None, :, :]
        + xy[:, :, None, 0, None] * n[None, None, :, :]
        + xy[:, :, None, 1, None] * b[None, None, :, :]
    )
    assert_allclose(vol(uv, uv, t), expected, atol=5e-13)
    assert_allclose(
        vol.controlpoints[..., 3],
        sh.controlpoints[:, :, None, 2] * p.controlpoints[None, None, :, 3],
        atol=1e-14,
    )


def test_hidden_stationary_point_without_tangent_reversal():
    # The previous sample-and-ODE check missed this interior zero-speed point:
    # derivative is nonnegative and retains its direction on both sides.
    path = polynomial_curve(lambda t: np.c_[(t - 0.137) ** 3, 0 * t, 0 * t])
    assert np.linalg.norm(path.derivative(0.137)) < 1e-13
    with pytest.raises(ValueError, match="nonvanishing|zero|regularity"):
        sweep_frames(path, [-1, 1])


def test_discontinuous_position_with_identical_tangents():
    basis = BSplineBasis(2, [0, 0, 0.5, 0.5, 1, 1])
    path = Curve(basis, [[0, 0, 0], [1, 0, 0], [2, 0, 0], [3, 0, 0]])
    with pytest.raises(ValueError, match="continuous path position"):
        sweep_frames(path, [0, 1])


def test_invalid_weights_and_out_of_plane_profile():
    p = cf.line([0, 0, 0], [0, 0, 1])
    s = cf.line([0, 0, 0], [1, 1, 0.1])
    with pytest.raises(ValueError, match="xy-plane"):
        sf.sweep(p, s)
    bad = Curve(BSplineBasis(2), [[0, 0, 0, 1], [1, 0, 0, -1]], rational=True)
    with pytest.raises(ValueError, match="positive rational"):
        sf.sweep(bad, cf.circle(0.1))
    with pytest.raises(ValueError, match="positive rational"):
        sf.sweep(p, bad)


def test_audit_distinguishes_inherited_coordinate_singularity_and_folding():
    p = elbow()
    good = vf.sweep(p, sf.disc(1, type="square"))
    bad = vf.sweep(p, sf.disc(1.8, type="square"))
    a = audit_sweep(good, 9)
    b = audit_sweep(bad, 9)
    print("audit radius 1", a, "radius 1.8", b)
    assert a["negative"] == 0 and a["singular"] > 0
    assert b["negative"] > 0
    with pytest.raises(ValueError, match="budget"):
        audit_sweep(good, 9, max_points=100)


def test_path_evaluator_matches_library_derivatives():
    for p in (
        elbow(),
        two_bends(),
        cf.circle(2).set_dimension(3),
        polynomial_curve(lambda t: np.c_[t, t * t, t * t * t]),
    ):
        g = SweepPath(p)
        for span in g.spans:
            q = np.linspace(0.02, 0.98, 13)
            u = g.start + (g.end - g.start) * (span.lo + (span.hi - span.lo) * q)
            t = span.differential(q)[1]
            assert_allclose(t, p.tangent(u), atol=3e-11)


def test_sparse_construction_on_high_refinement():
    p = cf.line([0, 0, 0], [0, 0, 3])
    p.refine(512)
    sh = cf.line([-0.3, 0.2], [0.1, 0.2])
    s = sf.sweep(p, sh, initial_normal=[1, 0, 0])
    u = np.linspace(0, 1, 101)
    assert s.shape[0] > 500
    assert_allclose(s(u, 0.5)[:, 0], np.c_[np.full(101, -0.1), np.full(101, 0.2), 3 * u], atol=2e-13)


def test_homogeneous_weight_gauge_invariance_and_overflow_avoidance():
    p = elbow()
    profile = cf.circle(0.3)
    u = np.linspace(p.start(0), p.end(0), 23)
    v = np.linspace(profile.start(0), profile.end(0), 31)
    expected = sf.sweep(p, profile)(u, v)
    for a, b in ((1e200, 1e200), (1e-200, 1e-200), (1e200, 1e-200)):
        pa, pr = p.clone(), profile.clone()
        pa.controlpoints *= a
        pr.controlpoints *= b
        actual = sf.sweep(pa, pr)(u, v)
        assert_allclose(actual, expected, rtol=1e-12, atol=1e-12)


def test_adaptive_frame_fit_reduces_between_node_error():
    path = polynomial_curve(lambda t: np.c_[t, t * t, t * t * t])
    seed = [0.0, 0.0, 1.0]
    # Two independent line-shaped probes expose N and B directly.
    profile = cf.line([1.0, 0.0], [0.0, 1.0])
    t = np.linspace(-1.0, 1.0, 173)
    n, b = sweep_frames(path, t, seed)
    expected = np.stack([path(t) + n, path(t) + b], axis=1)
    base = sf.sweep(path, profile, initial_normal=seed)
    refined = sf.sweep(path, profile, initial_normal=seed, frame_tolerance=0.001, max_refinements=6)

    def err(s):
        return np.max(np.linalg.norm(s(t, [0.0, 1.0]) - expected, axis=-1))

    e0, e1 = err(base), err(refined)
    print("adaptive frame independent grid errors", e0, e1, "control counts", base.shape[0], refined.shape[0])
    assert e1 < 0.0015 and e1 < e0 / 20
    assert refined.shape[0] > base.shape[0]
    assert path.shape[0] == 4
    with pytest.raises(ValueError, match="refinement budget"):
        sf.sweep(path, profile, initial_normal=seed, frame_tolerance=1e-10, max_refinements=0)
