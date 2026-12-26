"""Handy utilities for creating volumes."""

from __future__ import annotations

from math import atan2, pi, sqrt
from typing import TYPE_CHECKING, Literal, cast, overload

import numpy as np

from splipy.utils.curve import curve_length_parametrization
from splipy.utils.sweep import sweep_control_net

from . import curve_factory, surface_factory
from .basis import BSplineBasis
from .surface import Surface
from .utils import flip_and_move_plane_geometry, rotate_local_x_axis
from .volume import Volume

if TYPE_CHECKING:
    from collections.abc import Sequence

    from splipy.curve import Curve
    from splipy.typing import ArrayLike, FloatArray, Scalar

__all__ = [
    "cube",
    "sphere",
    "revolve",
    "cylinder",
    "extrude",
    "edge_surfaces",
    "loft",
    "interpolate",
    "least_square_fit",
]


def cube(size: Scalar = 1, lower_left: ArrayLike = (0, 0, 0)) -> Volume:
    """Create a cube with parmetric origin at *(0,0,0)*.

    :param float size: Size(s), either a single scalar or a tuple of scalars per axis
    :param array-like lower_left: local origin, the lower bottom left corner of the cube
    :return: A linear parametrized box
    :rtype: Volume
    """
    result = Volume()
    result.scale(size)
    result += lower_left
    return result


def sphere(
    r: Scalar = 1, center: ArrayLike = (0, 0, 0), type: Literal["radial", "square"] = "radial"
) -> Volume:
    """Create a solid sphere

    :param float r: Radius
    :param array-like center: Local origin of the sphere
    :param string type: The type of parametrization ('radial' or 'square')
    :return: A solid ball
    :rtype: Volume
    """
    if type == "radial":
        shell = surface_factory.sphere(r, center)
        midpoint = shell * 0 + center
        return edge_surfaces(shell, midpoint)
    if type == "square":
        # based on the work of James E.Cobb: "Tiling the Sphere with Rational Bezier Patches"
        # University of Utah, July 11, 1988. UUCS-88-009
        b = BSplineBasis(order=5)
        sr2 = sqrt(2)
        sr3 = sqrt(3)
        sr6 = sqrt(6)
        surf_cp = [
            [-4 * (sr3 - 1), 4 * (1 - sr3), 4 * (1 - sr3), 4 * (3 - sr3)],  # row 0
            [-sr2, sr2 * (sr3 - 4), sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],
            [0, 4.0 / 3 * (1 - 2 * sr3), 4.0 / 3 * (1 - 2 * sr3), 4.0 / 3 * (5 - sr3)],
            [sr2, sr2 * (sr3 - 4), sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],
            [4 * (sr3 - 1), 4 * (1 - sr3), 4 * (1 - sr3), 4 * (3 - sr3)],
            [-sr2 * (4 - sr3), -sr2, sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],  # row 1
            [-(3 * sr3 - 2) / 2, (2 - 3 * sr3) / 2, -(sr3 + 6) / 2, (sr3 + 6) / 2],
            [0, sr2 * (2 * sr3 - 7) / 3, -5 * sr6 / 3, sr2 * (sr3 + 6) / 3],
            [(3 * sr3 - 2) / 2, (2 - 3 * sr3) / 2, -(sr3 + 6) / 2, (sr3 + 6) / 2],
            [sr2 * (4 - sr3), -sr2, sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],
            [-4.0 / 3 * (2 * sr3 - 1), 0, 4.0 / 3 * (1 - 2 * sr3), 4 * (5 - sr3) / 3],  # row 2
            [-sr2 / 3 * (7 - 2 * sr3), 0, -5 * sr6 / 3, sr2 * (sr3 + 6) / 3],
            [0, 0, 4 * (sr3 - 5) / 3, 4 * (5 * sr3 - 1) / 9],
            [sr2 / 3 * (7 - 2 * sr3), 0, -5 * sr6 / 3, sr2 * (sr3 + 6) / 3],
            [4.0 / 3 * (2 * sr3 - 1), 0, 4.0 / 3 * (1 - 2 * sr3), 4 * (5 - sr3) / 3],
            [-sr2 * (4 - sr3), sr2, sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],  # row 3
            [-(3 * sr3 - 2) / 2, -(2 - 3 * sr3) / 2, -(sr3 + 6) / 2, (sr3 + 6) / 2],
            [0, -sr2 * (2 * sr3 - 7) / 3, -5 * sr6 / 3, sr2 * (sr3 + 6) / 3],
            [(3 * sr3 - 2) / 2, -(2 - 3 * sr3) / 2, -(sr3 + 6) / 2, (sr3 + 6) / 2],
            [sr2 * (4 - sr3), sr2, sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],
            [-4 * (sr3 - 1), -4 * (1 - sr3), 4 * (1 - sr3), 4 * (3 - sr3)],  # row 4
            [-sr2, -sr2 * (sr3 - 4), sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],
            [0, -4.0 / 3 * (1 - 2 * sr3), 4.0 / 3 * (1 - 2 * sr3), 4.0 / 3 * (5 - sr3)],
            [sr2, -sr2 * (sr3 - 4), sr2 * (sr3 - 4), sr2 * (3 * sr3 - 2)],
            [4 * (sr3 - 1), -4 * (1 - sr3), 4 * (1 - sr3), 4 * (3 - sr3)],
        ]
        wmin = Surface(b, b, surf_cp, rational=True)
        wmax = wmin.clone().mirror([0, 0, 1])
        vmax = wmin.clone().rotate(pi / 2, [1, 0, 0])
        vmin = vmax.clone().mirror([0, 1, 0])
        umax = vmin.clone().rotate(pi / 2, [0, 0, 1])
        umin = umax.clone().mirror([1, 0, 0])
        # ideally I would like to call edge_surfaces() now, but that function
        # does not work with rational surfaces, so we'll just manually try
        # and add some inner controlpoints
        vol_cp = np.zeros((5, 5, 5, 4))
        vol_cp[:, :, 0, :] = wmin[:, :, :]
        vol_cp[:, :, -1, :] = wmax[:, :, :]
        vol_cp[:, 0, :, :] = vmin[:, :, :]
        vol_cp[:, -1, :, :] = vmax[:, :, :]
        vol_cp[0, :, :, :] = umin[:, :, :]
        vol_cp[-1, :, :, :] = umax[:, :, :]
        inner = np.linspace(-0.5, 0.5, 3)
        Y, X, Z = np.meshgrid(inner, inner, inner)
        vol_cp[1:4, 1:4, 1:4, 0] = X
        vol_cp[1:4, 1:4, 1:4, 1] = Y
        vol_cp[1:4, 1:4, 1:4, 2] = Z
        vol_cp[1:4, 1:4, 1:4, 3] = 1
        ball = Volume(b, b, b, vol_cp, rational=True, raw=True)
        return r * ball + center
    raise ValueError("invalid type argument")


def revolve(surf: Surface, theta: Scalar = 2 * pi, axis: ArrayLike = (0, 0, 1)) -> Volume:
    """Revolve a volume by sweeping a surface in a rotational fashion around
    an axis.

    :param Surface surf: Surface to revolve
    :param float theta: Angle to revolve, in radians
    :param array-like axis: Axis of rotation
    :return: The revolved surface
    :rtype: Volume
    """
    surf = surf.clone()  # clone input surface, throw away old reference
    surf.set_dimension(3)  # add z-components (if not already present)
    surf.force_rational()  # add weight (if not already present)
    theta = float(theta)

    axis_np = np.asarray(axis, dtype=float)

    # align axis with the z-axis
    normal_theta = atan2(axis_np[1], axis_np[0])
    normal_phi = atan2(sqrt(axis_np[0] ** 2 + axis_np[1] ** 2), axis_np[2])
    surf.rotate(-normal_theta, [0, 0, 1])
    surf.rotate(-normal_phi, [0, 1, 0])

    path = curve_factory.circle_segment(theta=theta)
    n = len(surf)  # number of control points of the surface
    m = len(path)  # number of control points of the sweep

    cp = np.zeros((m * n, 4))

    dt = np.sign(theta) * (path.knots(0)[1] - path.knots(0)[0]) / 2.0
    for i in range(m):
        weight = path[i, -1]
        cp[i * n : (i + 1) * n, :] = np.reshape(surf.controlpoints.transpose(1, 0, 2), (n, 4))
        cp[i * n : (i + 1) * n, 2] *= weight
        cp[i * n : (i + 1) * n, 3] *= weight
        surf.rotate(dt)
    result = Volume(surf.bases[0], surf.bases[1], path.bases[0], cp, True)
    # rotate it back again
    result.rotate(normal_phi, [0, 1, 0])
    result.rotate(normal_theta, [0, 0, 1])
    return result


def torus(
    minor_r: Scalar = 1,
    major_r: Scalar = 3,
    center: ArrayLike = (0, 0, 0),
    normal: ArrayLike = (0, 0, 1),
    xaxis: ArrayLike = (1, 0, 0),
    type: Literal["radial", "square"] = "radial",
) -> Volume:
    """Create a torus (doughnut) by revolving a circle of size *minor_r*
    around the *z* axis with radius *major_r*.

    :param float minor_r: The thickness of the torus (radius in the *xz* plane)
    :param float major_r: The size of the torus (radius in the *xy* plane)
    :param array-like center: Local origin of the torus
    :param array-like normal: Local origin of the torus
    :param array-like center: Local origin of the torus
    :param string type: The type of parametrization ('radial' or 'square')
    :return: A periodic torus
    :rtype: Volume
    """

    disc = surface_factory.disc(minor_r, type=type)
    disc.rotate(pi / 2, (1, 0, 0))  # flip up into xz-plane
    disc.translate((float(major_r), 0, 0))  # move into position to spin around z-axis
    result = revolve(disc)

    result.rotate(rotate_local_x_axis(xaxis, normal))
    return flip_and_move_plane_geometry(result, center, normal)


def cylinder(
    r: Scalar = 1,
    h: Scalar = 1,
    center: ArrayLike = (0, 0, 0),
    axis: ArrayLike = (0, 0, 1),
    xaxis: ArrayLike = (1, 0, 0),
    type: Literal["radial", "square"] = "radial",
) -> Volume:
    """Create a solid cylinder

    :param float r: Radius
    :param float h: Height
    :param array-like center: The center of the bottom circle
    :param array-like axis: Cylinder axis
    :param array-like xaxis: direction of sem, i.e. parametric start point u=0
    :param string type: The type of parametrization ('radial' or 'square')
    :return: The cylinder
    :rtype: Volume
    """
    return extrude(surface_factory.disc(r, center, axis, xaxis=xaxis, type=type), h * np.array(axis))


def extrude(surf: Surface, amount: ArrayLike) -> Volume:
    """Extrude a surface by sweeping it to a given height.

    :param Surface surf: Surface to extrude
    :param array-like amount: 3-component vector of sweeping amount and direction
    :return: The extruded surface
    :rtype: Volume
    """
    surf.set_dimension(3)  # add z-components (if not already present)
    cp = []
    for controlpoint in surf:
        cp.append(list(controlpoint))
    surf += amount
    for controlpoint in surf:
        cp.append(list(controlpoint))
    surf -= amount
    return Volume(surf.bases[0], surf.bases[1], BSplineBasis(2), cp, surf.rational)


@overload
def edge_surfaces(surfaces: Sequence[Surface], /) -> Volume: ...


@overload
def edge_surfaces(*surfaces: Surface) -> Volume: ...


def edge_surfaces(*srfs: Surface | Sequence[Surface]) -> Volume:
    """Create the volume defined by the region between the input surfaces.

    In case of six input surfaces, these must be given in the order: bottom,
    top, left, right, back, front. Opposing sides must be parametrized in the
    same directions.

    :param [Surface] surfaces: Two or six edge surfaces
    :return: The enclosed volume
    :rtype: Volume
    :raises ValueError: If the length of *surfaces* is not two or six
    """
    surfaces: Sequence[Surface]

    # If there's only one argument, assume it's a list of surfaces
    surfaces = cast("Sequence[Surface]", srfs[0]) if len(srfs) == 1 else cast("Sequence[Surface]", srfs)

    if len(surfaces) == 2:
        surf1 = surfaces[0].clone()
        surf2 = surfaces[1].clone()
        Surface.make_splines_identical(surf1, surf2)
        (n1, n2, d) = surf1.controlpoints.shape  # d = dimension + rational

        controlpoints = np.zeros((n1, n2, 2, d))
        controlpoints[:, :, 0, :] = surf1.controlpoints
        controlpoints[:, :, 1, :] = surf2.controlpoints

        # Volume constructor orders control points in a different way, so we
        # create it from scratch here
        return Volume(
            surf1.bases[0], surf1.bases[1], BSplineBasis(2), controlpoints, rational=surf1.rational, raw=True
        )

    if len(surfaces) == 6:
        if any(surf.rational for surf in surfaces):
            raise RuntimeError("edge_surfaces not supported for rational splines")

        # coons patch (https://en.wikipedia.org/wiki/Coons_patch)
        umin = surfaces[0]
        umax = surfaces[1]
        vmin = surfaces[2]
        vmax = surfaces[3]
        wmin = surfaces[4]
        wmax = surfaces[5]
        vol1 = edge_surfaces(umin, umax)
        vol2 = edge_surfaces(vmin, vmax)
        vol3 = edge_surfaces(wmin, wmax)
        vol4 = Volume(controlpoints=vol1.corners(order="F"), rational=vol1.rational)
        vol1.swap(0, 2)
        vol1.swap(1, 2)
        vol2.swap(1, 2)
        vol4.swap(1, 2)
        Volume.make_splines_identical(vol1, vol2)
        Volume.make_splines_identical(vol1, vol3)
        Volume.make_splines_identical(vol1, vol4)
        Volume.make_splines_identical(vol2, vol3)
        Volume.make_splines_identical(vol2, vol4)
        Volume.make_splines_identical(vol3, vol4)
        result = vol1.clone()
        result.controlpoints += vol2.controlpoints
        result.controlpoints += vol3.controlpoints

        ### as suggested by github user UnaiSan (see issues 141)
        result.controlpoints += vol4.controlpoints

        Nu, Nv, Nw, d = result.controlpoints.shape

        controlpoints = np.zeros((2, 2, Nw, d))
        controlpoints[0, 0, :] = vol1.controlpoints[0, 0]
        controlpoints[0, 1, :] = vol1.controlpoints[0, -1]
        controlpoints[1, 0, :] = vol1.controlpoints[-1, 0]
        controlpoints[1, 1, :] = vol1.controlpoints[-1, -1]
        vol_u_edges = Volume(
            BSplineBasis(),
            BSplineBasis(),
            result.bases[2],
            controlpoints=controlpoints,
            raw=True,
            rational=result.rational,
        )

        controlpoints = np.zeros((Nu, 2, 2, d))
        controlpoints[:, 0, 0] = vol2.controlpoints[:, 0, 0]
        controlpoints[:, 0, 1] = vol2.controlpoints[:, 0, -1]
        controlpoints[:, 1, 0] = vol2.controlpoints[:, -1, 0]
        controlpoints[:, 1, 1] = vol2.controlpoints[:, -1, -1]
        vol_v_edges = Volume(
            result.bases[0],
            BSplineBasis(),
            BSplineBasis(),
            controlpoints=controlpoints,
            raw=True,
            rational=result.rational,
        )

        controlpoints = np.zeros((2, Nv, 2, d))
        controlpoints[0, :, 0] = vol3.controlpoints[0, :, 0]
        controlpoints[0, :, 1] = vol3.controlpoints[0, :, -1]
        controlpoints[1, :, 0] = vol3.controlpoints[-1, :, 0]
        controlpoints[1, :, 1] = vol3.controlpoints[-1, :, -1]
        vol_w_edges = Volume(
            BSplineBasis(),
            result.bases[1],
            BSplineBasis(),
            controlpoints=controlpoints,
            raw=True,
            rational=result.rational,
        )

        Volume.make_splines_identical(result, vol_u_edges)
        Volume.make_splines_identical(result, vol_v_edges)
        Volume.make_splines_identical(result, vol_w_edges)

        result.controlpoints -= vol_u_edges.controlpoints
        result.controlpoints -= vol_v_edges.controlpoints
        result.controlpoints -= vol_w_edges.controlpoints

        return result
    raise ValueError("Requires two or six input surfaces")


def sweep(
    path: Curve,
    shape: Surface,
    *,
    frame: Literal["transport", "frenet"] = "transport",
    initial_normal: ArrayLike | None = None,
    frame_tolerance: float | None = None,
    max_refinements: int = 6,
) -> Volume:
    """Generate a volume by sweeping a shape along a path.

    For transport mode, the centerline and profile representations (including
    rational weights) are retained. Only moving-frame fields are approximated
    by Greville interpolation along the path.
    The shape must lie in the xy-plane. Its x and y coordinates are mapped
    onto the normal and binormal of a moving frame, respectively.

    By default the frame is rotation-minimizing on a regular 3D path with
    continuous unit tangent, including straight spans and inflections.
    For periodic paths residual twist is distributed by arc length to
    close the frame. Use frame="frenet" for the historical pointwise
    frame behavior. initial_normal optionally sets the starting orientation
    (transport mode only); its projection onto the normal plane is used.

    frame_tolerance optionally enables bounded, geometry-preserving knot
    insertion until three interior frame probes per span meet an absolute
    unit-frame error tolerance (not a certified continuous bound). A failure
    to meet this tolerance within max_refinements raises ValueError.
    This does not guarantee global injectivity or exact moving frames between
    samples. The returned path basis can be refined when tolerance is set.
    """
    if frame not in ("transport", "frenet"):
        raise ValueError("frame must be 'transport' or 'frenet'")
    if frame == "frenet" and (initial_normal is not None or frame_tolerance is not None):
        raise ValueError("initial_normal and frame_tolerance require transport frames")
    if frame == "transport":
        path_basis, net, rational = sweep_control_net(
            path, shape, initial_normal, frame_tolerance=frame_tolerance, max_refinements=max_refinements
        )
        return Volume(
            shape.bases[0], shape.bases[1], path_basis, net.transpose(1, 2, 0, 3), rational, raw=True
        )
    b1, b2, b3 = shape.bases[0], shape.bases[1], path.bases[0]
    u, v, w = b1.greville(), b2.greville(), b3.greville()
    x, y = path(w), shape(u, v)
    N = np.array([path.normal(t) for t in w])
    B = np.array([path.binormal(t) for t in w])
    X = (
        x[None, None, :, :]
        + N[None, None, :, :] * y[:, :, None, 0, None]
        + B[None, None, :, :] * y[:, :, None, 1, None]
    )
    return interpolate(X, [b1, b2, b3])


@overload
def loft(surfaces: Sequence[Surface], /) -> Volume: ...


@overload
def loft(*surfaces: Surface) -> Volume: ...


def loft(*srfs: Surface | Sequence[Surface]) -> Volume:
    """Generate a volume by lofting a series of surfaces

    The resulting volume is interpolated at all input surfaces and a smooth transition
    between these surfaces is computed as a cubic spline interpolation in the lofting
    direction. In the case that insufficient surfaces are provided as input (less than 4
    surfaces), then a quadratic or linear interpolation is performed.

    Note that the order of input surfaces matter as they will be interpolated in this
    particular order. Also note that the surfaces need to be parametrized in the same
    direction, otherwise you will encounter self-intersecting result volume as it is
    wrapping in on itself.

    :param Surfaces surfaces:  A sequence of surfaces to be lofted
    :return: Lofted volume
    :rtype: Volume

    Examples:

    .. code:: python

        from splipy import surface_factory, volume_factory
        srf1 = surface_factory.disc(r=1)
        srf2 = 1.5 * srf1 + [0,0,1]
        srf3 = 1.0 * srf1 + [0,0,2]
        srf4 = 1.3 * srf1 + [0,0,4]
        vol = volume_factory.loft(srf1, srf2, srf3, srf4)

        # alternatively you can provide all input curves as a list
        all_my_surfaces = [srf1, srf2, srf3, srf4]
        vol = volume_factory.loft(all_my_surfaces)

    """
    surfaces: Sequence[Surface]

    # If there's only one argument, assume it's a list of surfaces
    surfaces = cast("Sequence[Surface]", srfs[0]) if len(srfs) == 1 else cast("Sequence[Surface]", srfs)

    # compute the euclidian length between the curves (for a good guess of parametric spacing)
    x = [s.center() for s in surfaces]
    # ensure all centers have the same dimension (typically some are 2D points and others are 3D points)
    max_dim = max(s.dimension for s in surfaces)
    x = [np.pad(xi, (0, max_dim - len(xi)), mode="constant") for xi in x]
    dist = [0]
    for x1, x0 in zip(x[1:], x[:-1]):
        dist.append(dist[-1] + np.linalg.norm(x1 - x0))

    # clone input, so we don't change those references
    # make sure everything has the same dimension since we need to compute length
    surfaces = [s.clone().set_dimension(3) for s in surfaces]
    if len(surfaces) == 2:
        return edge_surfaces(surfaces)
    if len(surfaces) == 3:
        # can't do cubic spline interpolation, so we'll do quadratic
        basis3 = BSplineBasis(3)
    else:
        # create knot vector from the euclidian length between the surfaces
        dist = curve_length_parametrization([s.center() for s in surfaces])

        # using "free" boundary condition by setting N'''(u) continuous at second to last and second knot
        knot = [dist[0]] * 4 + dist[2:-2] + [dist[-1]] * 4
        basis3 = BSplineBasis(4, knot)

    n = len(surfaces)
    for i in range(n):
        for j in range(i + 1, n):
            Surface.make_splines_identical(surfaces[i], surfaces[j])

    basis1 = surfaces[0].bases[0]
    basis2 = surfaces[0].bases[1]
    m1 = basis1.num_functions()
    m2 = basis2.num_functions()
    dim = len(surfaces[0][0])
    u = basis1.greville()  # parametric interpolation points
    v = basis2.greville()
    w = dist

    # compute matrices
    Nu = basis1(u)
    Nv = basis2(v)
    Nw = basis3(w)
    Nu_inv = np.linalg.inv(Nu)
    Nv_inv = np.linalg.inv(Nv)
    Nw_inv = np.linalg.inv(Nw)

    # compute interpolation points in physical space
    x = np.zeros((m1, m2, n, dim))
    for i in range(n):
        tmp = np.tensordot(Nv, surfaces[i].controlpoints, axes=(1, 1))
        x[:, :, i, :] = np.tensordot(Nu, tmp, axes=(1, 1))

    # solve interpolation problem
    cp = np.tensordot(Nw_inv, x, axes=(1, 2))
    cp = np.tensordot(Nv_inv, cp, axes=(1, 2))
    cp = np.tensordot(Nu_inv, cp, axes=(1, 2))

    # re-order controlpoints so they match up with Surface constructor
    cp = np.reshape(cp.transpose((2, 1, 0, 3)), (m1 * m2 * n, dim))

    return Volume(basis1, basis2, basis3, cp, surfaces[0].rational)


def interpolate(
    x: FloatArray, bases: Sequence[BSplineBasis], u: Sequence[FloatArray] | None = None
) -> Volume:
    """Interpolate a volume on a set of regular gridded interpolation points `x`.

    The points can be either a matrix (in which case the first index is
    interpreted as a flat row-first index of the interpolation grid) or a 4D
    tensor. In both cases the last index is the physical coordinates.

    :param numpy.ndarray x: Grid of interpolation points
    :param [BSplineBasis] bases: The basis to interpolate on
    :param [array-like] u: Parametric interpolation points, defaults to
        Greville points of the basis
    :return: Interpolated volume
    :rtype: Volume
    """
    vol_shape = [b.num_functions() for b in bases]
    dim = x.shape[-1]
    if len(x.shape) == 2:
        x = x.reshape(vol_shape + [dim])
    if u is None:
        u = [b.greville() for b in bases]
    N_all = [b(t) for b, t in zip(bases, u)]
    N_all.reverse()
    cp = x
    for N in N_all:
        cp = np.tensordot(np.linalg.inv(N), cp, axes=(1, 2))

    return Volume(bases[0], bases[1], bases[2], cp.transpose(2, 1, 0, 3).reshape((np.prod(vol_shape), dim)))


def least_square_fit(x: FloatArray, bases: Sequence[BSplineBasis], u: Sequence[FloatArray]) -> Volume:
    """Perform a least-square fit of a point cloud `x` onto a spline basis.

    The points can be either a matrix (in which case the first index is
    interpreted as a flat row-first index of the interpolation grid) or a 4D
    tensor. In both cases the last index is the physical coordinates.

    There must be at least as many points as basis functions.

    :param numpy.ndarray x: Grid of evaluation points
    :param [BSplineBasis] bases: Basis on which to interpolate
    :param [array-like] u: Parametric values at evaluation points
    :return: Approximated volume
    :rtype: Volume
    """
    vol_shape = [b.num_functions() for b in bases]
    dim = x.shape[-1]
    if len(x.shape) == 2:
        x = x.reshape(vol_shape + [dim])
    N_all = [b(t) for b, t in zip(bases, u)]
    N_all.reverse()
    cp = x
    for N in N_all:
        cp = np.tensordot(N.T, cp, axes=(1, 2))
    for N in N_all:
        cp = np.tensordot(np.linalg.inv(N.T @ N), cp, axes=(1, 2))

    return Volume(bases[0], bases[1], bases[2], cp.transpose(2, 1, 0, 3).reshape((np.prod(vol_shape), dim)))
