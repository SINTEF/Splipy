"""Deterministic metamorphic stress test: geometry and orientation of elbow."""

import numpy as np
from scipy.spatial.transform import Rotation
from splipy import surface_factory as sf, volume_factory as vf
from splipy.utils.sweep import sweep_frames
from tests.sweep_transport_test import elbow


def test_rotated_scaled_elbows():
    rng = np.random.default_rng(20261226)
    total = bad_old = bad_new = old_cases = 0
    max_b = 0.0
    min_scaled = float("inf")
    for R in Rotation.random(48, random_state=rng):
        # Proper rigid transform and scaling must not affect orientation
        # relative to the geometry or the sign of the Jacobian.
        rotvec = R.as_rotvec()
        theta = np.linalg.norm(rotvec)
        scale = 10 ** rng.uniform(-2, 2)
        shift = rng.uniform(-100, 100, 3) * scale
        path = elbow().rotate(theta, rotvec / theta).scale(scale).translate(shift)
        u = path.bases[0].greville()
        _, b = sweep_frames(path, u)
        expected = R.apply(np.tile([0.0, -1.0, 0.0], (len(u), 1)))
        max_b = max(max_b, np.max(np.abs(b - expected)))
        r = scale * rng.uniform(0.1, 1.0)
        shape = sf.disc(r, type="square")
        coords = np.linspace(0, 1, 5)
        w = np.linspace(path.start(0), path.end(0), 201)
        count = []
        for mode in ("frenet", "transport"):
            volume = vf.sweep(path, shape, frame=mode)
            J = np.linalg.det(
                np.stack(
                    [volume.derivative(coords, coords, w, d=d) for d in ((1, 0, 0), (0, 1, 0), (0, 0, 1))],
                    axis=-1,
                )
            )
            count.append(int(np.count_nonzero(J < -1e-10 * scale**3)))
            assert np.all(np.isfinite(J))
            if mode == "transport":
                min_scaled = min(min_scaled, float(J[1:-1, 1:-1].min() / scale**3))
        bad_old += count[0]
        bad_new += count[1]
        old_cases += count[0] > 0
        total += J.size
    print(
        f"48 transformed elbows: {total} Jacobians per mode; Frenet {bad_old} negative "
        f"in {old_cases} cases; transport {bad_new}; max binormal error {max_b:.8g}; "
        f"min interior scaled transport determinant {min_scaled:.8g}"
    )
    assert max_b < 2e-8
    assert bad_new == 0 and bad_old > 0
