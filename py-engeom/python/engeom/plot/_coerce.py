"""
Coercion of the loose "point-like" arguments the plotting helpers accept into concrete `engeom`
types or plain tuples.

The helpers deliberately take anything that reads as a coordinate, so that callers can pass an
`engeom` primitive, a tuple, a list, or a numpy row interchangeably without converting first. This
module is where that permissiveness is implemented once, for every backend.
"""

from __future__ import annotations

from typing import Iterable, Tuple, Union

from numpy.typing import NDArray

from engeom.geom2 import CompositeCurve2, Point2, Polyline2, Vector2
from engeom.geom3 import Point3, Vector3

# A 2D coordinate in any of the forms the helpers accept. Kept as `Union` rather than `X | Y`
# because a module-level alias is evaluated eagerly, and the package supports Python 3.8.
Coords2 = Union[Point2, Vector2, Iterable[float]]

# The same, in three dimensions. The 2D and 3D aliases are named apart because the two backends
# previously each defined a `PlotCoords` meaning whichever dimension that backend worked in, which
# made the name useless once they shared a module.
Coords3 = Union[Point3, Vector3, Iterable[float]]

# A coordinate of either dimension. Used where the helper promotes or truncates between 2D and 3D
# rather than requiring the caller to match the dimension of the target.
PointLike = Union[Point2, Tuple[float, float], Point3, Tuple[float, float, float], Iterable[float]]

# Either kind of 2D curve. `Polyline2` and `CompositeCurve2` are the two concrete members of the
# curve category, so a helper that only needs points to draw should take both rather than making a
# caller convert. There is no Python class for the category itself to annotate against, since the
# Rust side expresses it as a trait, which is why this alias exists.
Curve2Like = Union[Polyline2, CompositeCurve2]


def to_tuple2(item: Coords2) -> Tuple[float, float]:
    """
    Coerce a 2D coordinate into a plain ``(x, y)`` tuple.

    :param item: a `Point2`, a `Vector2`, or any iterable whose first two values are the x and y
        coordinates. Additional values are ignored.
    :return: the x and y coordinates as a tuple of floats.
    """
    if isinstance(item, (Point2, Vector2)):
        return item.x, item.y
    else:
        x, y, *_ = item
        return x, y


def to_tuple3(item: Coords3) -> Tuple[float, float, float]:
    """
    Coerce a 3D coordinate into a plain ``(x, y, z)`` tuple.

    :param item: a `Point3`, a `Vector3`, or any iterable whose first three values are the x, y, and
        z coordinates. Additional values are ignored.
    :return: the x, y, and z coordinates as a tuple of floats.
    """
    if isinstance(item, (Point3, Vector3)):
        return item.x, item.y, item.z
    else:
        x, y, z, *_ = item
        return x, y, z


def to_point2(p: PointLike) -> Point2:
    """
    Coerce a coordinate of either dimension into a `Point2`, truncating the z coordinate of a 3D
    input and padding a short iterable with zeros.

    :param p: the coordinate to convert.
    :return: a `Point2`.
    """
    if isinstance(p, Point2):
        return p
    elif isinstance(p, Point3):
        return Point2(p.x, p.y)
    else:
        values = [float(v) for v in p]
        while len(values) < 2:
            values.append(0)
        return Point2(*values)


def to_point3(p: PointLike) -> Point3:
    """
    Coerce a coordinate of either dimension into a `Point3`, placing a 2D input on the z=0 plane and
    padding a short iterable with zeros.

    :param p: the coordinate to convert.
    :return: a `Point3`.
    """
    if isinstance(p, Point3):
        return p
    elif isinstance(p, Point2):
        return Point3(p.x, p.y, 0)
    else:
        values = [float(v) for v in p]
        while len(values) < 3:
            values.append(0)
        return Point3(*values)


def curve_points2(curve: Curve2Like, tol: float | None = None) -> NDArray:
    """
    The points to draw a 2D curve as, for either kind of curve.

    A `Polyline2` is a sequence of points already and hands them back directly, ignoring `tol`,
    which is the same thing `Curve2::to_points` does on the Rust side. A `CompositeCurve2`
    flattens its arcs into points no further than `tol` from the true geometry.

    :param curve: the curve to take the points of.
    :param tol: the maximum deviation between the returned points and the true geometry, in data
        units. Smaller values give smoother arcs at the cost of more points. If None, a tolerance
        of one thousandth of the curve's own bounding box diagonal is used, so curves of mixed
        scale in one call are each flattened appropriately.
    :return: a numpy array of shape `(N, 2)`.
    :raises TypeError: if `curve` is neither a `Polyline2` nor a `CompositeCurve2`.
    :raises ValueError: if `tol` is given and is not positive. This is checked before the kind of
        curve is, so that a non-positive tolerance is refused even on a call where nothing would
        have used it.
    """
    if tol is not None and tol <= 0.0:
        raise ValueError(f"tol must be positive, got {tol}")

    if isinstance(curve, Polyline2):
        return curve.points

    if isinstance(curve, CompositeCurve2):
        return curve.to_points(tol if tol is not None else curve.aabb.extent.norm() / 1000)

    raise TypeError(f"expected a Polyline2 or CompositeCurve2, got {type(curve).__name__}")
