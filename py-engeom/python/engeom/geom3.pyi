from __future__ import annotations

from pathlib import Path
from typing import Tuple, Iterable, List, Literal, TypeVar, Iterator, Any, overload

import numpy
from numpy.typing import NDArray
import engeom
from typing import Callable
from engeom.geom2 import Vector2, Point2, SurfacePoint2, SplineProjection, Polyline2, CurveGroup2
from engeom.common import IndexMask

import metrology

Transformable3 = TypeVar("Transformable3", Vector3, Point3, Plane3, Iso3, SurfacePoint3, Sphere3, Line3, Circle3, Segment3)
PointOrVector3 = TypeVar("PointOrVector3", Vector3, Point3)

class Vector3(Iterable[float]):
    """
    A class representing a vector in 3D space. The vector is represented by its x, y, and z components. It is
    iterable and will yield the x, y, and z components in that order, allowing the Python unpacking operator `*` to be
    used to compensate for the lack of function overloading in other parts of the library.

    A vector supports a number of mathematical operations, including addition, subtraction, scalar multiplication,
    dot and cross products, and normalization. It also supports transformation by isometry.

    Vectors have different semantics than points when it comes to transformations and some mathematical operations. Be
    sure to use the type which matches the conceptual use of the object in your code.
    """

    def __init__(self, x: float, y: float, z: float):
        """
        Create a vector in 3D space by specifying the x, y, and z components.
        :param x: the x component of the vector
        :param y: the y component of the vector
        :param z: the z component of the vector
        """
        ...

    @staticmethod
    def zero() -> Vector3:
        """ Return the zero vector (0, 0, 0). """
        ...

    @staticmethod
    def x_axis() -> Vector3:
        """ Return the unit vector along the X axis (1, 0, 0). """
        ...

    @staticmethod
    def y_axis() -> Vector3:
        """ Return the unit vector along the Y axis (0, 1, 0). """
        ...

    @staticmethod
    def z_axis() -> Vector3:
        """ Return the unit vector along the Z axis (0, 0, 1). """
        ...

    @property
    def x(self) -> float:
        """
        Get the x component of the vector as a floating point value.
        """
        ...

    @property
    def y(self) -> float:
        """
        Get the y component of the vector as a floating point value.
        """
        ...

    @property
    def z(self) -> float:
        """
        Get the z component of the vector as a floating point value.
        """
        ...

    def __iter__(self) -> Iterator[float]:
        ...

    def __rmul__(self, other: float) -> Vector3:
        """
        Multiply the vector by a scalar value. This allows the scalar to be on the left side of the multiplication
        operator.
        :param other: the scalar value to multiply the vector by.
        :return: a new vector that is the result of the multiplication.
        """
        ...

    def __add__(self, other: PointOrVector3) -> PointOrVector3:
        """
        Add a vector to another vector or a point. Adding a vector to a point will return a new point, and adding a
        vector to a vector will return a new vector.
        :param other: the other vector or point to add to this vector.
        :return: a new vector or point that is the result of the addition.
        """
        ...

    def __sub__(self, other: Vector3) -> Vector3:
        """
        Subtract another vector from this vector.
        :param other: the other vector to subtract from this vector.
        :return: a new vector that is the result of the subtraction.
        """
        ...

    def __neg__(self) -> Vector3:
        """
        Invert the vector by negating all of its components.
        :return: a new vector in which the x, y, and z components are negated.
        """
        ...

    def __mul__(self, other: float) -> Vector3:
        """
        Multiply the vector by a scalar value.
        :param other: the scalar value to multiply the vector by.
        :return: a new vector that is the result of the multiplication.
        """
        ...

    def __truediv__(self, other: float) -> Vector3:
        """
        Divide the vector by a scalar value.
        :param other: the scalar value to divide the vector by.
        :return: a new vector that is the result of the division.
        """
        ...

    def as_numpy(self) -> NDArray[float]:
        """
        Create a numpy array of shape (3, ) from the vector.
        """
        ...

    def dot(self, other: Vector3) -> float:
        """
        Calculate the dot product of this vector with another vector.
        :param other: the other vector to calculate the dot product with.
        :return: the dot product of the two vectors.
        """
        ...

    def cross(self, other: Vector3) -> Vector3:
        """
        Calculate the cross product of this vector with another vector.
        :param other: the other vector to calculate the cross product with.
        :return: the cross product of the two vectors.
        """
        ...

    def norm(self) -> float:
        """
        Calculate the Euclidian norm (aka magnitude, length) of the vector.
        :return: the length of the vector as a floating point value.
        """

    def normalized(self) -> Vector3:
        """
        Return a normalized version of the vector. The normalized vector will have the same direction as the original
        vector, but will have a length of 1.
        :return: a new vector that has unit length
        """

    def angle(self, other: Vector3) -> float:
        """
        Calculate the smallest angle between this vector and another vector and return it in radians.
        :param other: the other vector to calculate the angle to.
        :return: the angle between the two vectors in radians.
        """
        ...

    def with_x(self, x: float) -> Vector3:
        """
        Return a new vector with the same y and z components as this vector, but with the x component set to the
        specified value.
        :param x: the new x component of the vector.
        :return: a new vector with the specified x component.
        """
        ...

    def with_y(self, y: float) -> Vector3:
        """
        Return a new vector with the same x and z components as this vector, but with the y component set to the
        specified value.
        :param y: the new y component of the vector.
        :return: a new vector with the specified y component.
        """
        ...

    def with_z(self, z: float) -> Vector3:
        """
        Return a new vector with the same x and y components as this vector, but with the z component set to the
        specified value.
        :param z: the new z component of the vector.
        :return: a new vector with the specified z component.
        """
        ...

    def to_2d(self) -> Vector2:
        """
        Convert the vector to a 2D vector by dropping the z component.
        :return: a new Vector2 object containing the x and y components of this vector.
        """
        ...


class Point3(Iterable[float]):
    """
    A class representing a point in 3D space. The point is represented by its x, y, and z coordinates. It is iterable
    and will yield the x, y, and z coordinates in that order, allowing the Python unpacking operator `*` to be used to
    compensate for the lack of function overloading in other parts of the library.

    A point supports a number of mathematical operations, including addition and subtraction with vectors, subtraction
    with other points, and scaling by a scalar value. It also supports transformation by isometry.

    Points have different semantics than vectors when it comes to transformations and some mathematical operations. Be
    sure to use the type which matches the conceptual use of the object in your code.
    """

    def __init__(self, x: float, y: float, z: float):
        """
        Create a point in 3D space by specifying the x, y, and z coordinates.

        :param x: the x coordinate of the point
        :param y: the y coordinate of the point
        :param z: the z coordinate of the point
        """
        ...

    @staticmethod
    def origin() -> Point3:
        """ Return the origin point (0, 0, 0). """
        ...

    @property
    def x(self) -> float:
        """
        Get the x coordinate of the point as a floating point value.
        """
        ...

    @property
    def y(self) -> float:
        """
        Get the y coordinate of the point as a floating point value.
        """
        ...

    @property
    def z(self) -> float:
        """
        Get the z coordinate of the point as a floating point value.
        """
        ...

    def __iter__(self) -> Iterator[float]:
        ...

    @property
    def coords(self) -> Vector3:
        """
        Get the coordinates of the point as a Vector3 object.
        :return: a Vector3 object
        """
        ...

    def __sub__(self, other: PointOrVector3) -> PointOrVector3:
        """
        Subtract a vector from a point to get a new point, or subtract a point from a point to get a new vector.
        :param other: the other point or vector to subtract from this point.
        :return: a new point or vector that is the result of the subtraction.
        """
        ...

    def __add__(self, other: Vector3) -> Vector3:
        """
        Add a vector to a point to get a new point.
        :param other: the vector to add to this point.
        :return: a new point that is the result of the addition.
        """
        ...

    def __neg__(self) -> Point3:
        """
        Invert the point by negating all of its components.
        :return: a new point in which the x, y, and z components are negated
        """
        ...

    def __mul__(self, other: float) -> Point3:
        """
        Multiply the coordinates of the point by a scalar value.
        :param other: the scalar value to multiply the point by.
        :return: a new point that is the result of the multiplication.
        """
        ...

    def __rmul__(self, other: float) -> Point3:
        """
        Multiply the coordinates of the point by a scalar value. This allows the scalar to be on the left side of the
        multiplication operator.
        :param other: the scalar value to multiply the point by.
        :return: a new point that is the result of the multiplication.
        """
        ...

    def __truediv__(self, other: float) -> Point3:
        """
        Divide the coordinates of the point by a scalar value.
        :param other: the scalar value to divide the point by.
        :return: a new point that is the result of the division.
        """
        ...

    def as_numpy(self) -> NDArray[float]:
        """
        Create a numpy array of shape (2, ) from the point.
        """
        ...

    @staticmethod
    def mid(a: Point3, b: Point3) -> Point3:
        """
        Return the midpoint between two points. This is the average of the x, y, and z coordinates of the two points.
        """
        ...

    def with_x(self, x: float) -> Point3:
        """
        Return a new point with the same y and z coordinates as this point, but with the x coordinate set to the
        specified value.
        :param x: the new x coordinate of the point.
        :return: a new point with the specified x coordinate.
        """
        ...

    def with_y(self, y: float) -> Point3:
        """
        Return a new point with the same x and z coordinates as this point, but with the y coordinate set to the
        specified value.
        :param y: the new y coordinate of the point.
        :return: a new point with the specified y coordinate.
        """
        ...

    def with_z(self, z: float) -> Point3:
        """
        Return a new point with the same x and y coordinates as this point, but with the z coordinate set to the
        specified value.
        :param z: the new z coordinate of the point.
        :return: a new point with the specified z coordinate.
        """
        ...

    def to_2d(self) -> Point2:
        """
        Convert the point to a 2D point by dropping the z coordinate.
        :return: a new Point2 object containing the x and y coordinates of this point.
        """
        ...


class SurfacePoint3:
    """
    This class is used to represent a surface point in 3D space.

    Surface points are a composite structure that consist of a point in space and a normal direction. Conceptually, they
    come from metrology as a means of representing a point on the surface of an object along with the normal direction
    of the surface at that point. However, they are also isomorphic with the concept of a ray or a parameterized line
    with a direction of unit length, and can be used in that way as well.
    """

    def __init__(self, x: float, y: float, z: float, nx: float, ny: float, nz: float):
        """
        Create a surface point in 3D space by specifying the x, y, and z coordinates of the point, as well as the x, y,
        and z components of the normal vector.  The normal components will be normalized before being stored, so they
        do not need to be scaled to unit length before being passed to this constructor.

        :param x: the x coordinate of the point
        :param y: the y coordinate of the point
        :param z: the z coordinate of the point
        :param nx: the x component of the normal vector (will be normalized after construction)
        :param ny: the y component of the normal vector (will be normalized after construction)
        :param nz: the z component of the normal vector (will be normalized after construction)
        """
        ...

    @property
    def point(self) -> Point3:
        """
        Get the coordinates of the point as a Point3 object.
        :return: a Point3 object
        """
        ...

    @property
    def normal(self) -> Vector3:
        """
        Get the normal of the point as a Vector3 object.
        :return: a Vector3 object
        """
        ...

    def at_distance(self, distance: float) -> Point3:
        """
        Get the point at a distance along the normal from the surface point.
        :param distance: the distance to move along the normal.
        :return: the point at the distance along the normal.
        """
        ...

    def scalar_projection(self, point: Point3) -> float:
        """
        Calculate the scalar projection of a point onto the axis defined by the surface point position and direction.
        Positive values indicate that the point is in the normal direction from the surface point, while negative values
        indicate that the point is in the opposite direction.

        :param point: the point to calculate the projection of.
        :return: the scalar projection of the point onto the normal.
        """
        ...

    def projection(self, point: Point3) -> Point3:
        """
        Calculate the projection of a point onto the axis defined by the surface point position and direction.

        :param point: the point to calculate the projection of.
        :return: the projection of the point onto the plane.
        """
        ...

    def reversed(self) -> SurfacePoint3:
        """
        Return a new surface point with the normal vector inverted, but the position unchanged.
        :return: a new surface point with the inverted normal vector.
        """
        ...

    def transformed_by(self, iso: Iso3) -> SurfacePoint3:
        """
        Transform the surface point by an isometry, moving its position and rotating its normal.
        :param iso: the isometry to apply to the surface point.
        :return: a new surface point transformed by the given isometry.
        """
        ...

    def planar_distance(self, point: Point3) -> float:
        """
        Calculate the planar (non-normal) distance between the surface point and a point. This is complementary to the
        scalar projection. A point is projected onto the plane defined by the position and normal of the surface point,
        and the distance between the surface point position and the projected point is returned.  The value will always
        be positive.

        :param point: the point to calculate the distance to.
        :return: the planar distance between the surface point and the point.
        """
        ...

    def get_plane(self) -> Plane3:
        """
        Get the plane defined by the surface point.
        :return: the plane defined by the surface point.
        """
        ...

    def __mul__(self, other: float) -> SurfacePoint3:
        """
        Multiply the position of the surface point by a scalar value. The normal vector is not affected unless the
        scalar is negative, in which case the normal vector is inverted.
        :param other:
        :return:
        """
        ...

    def __rmul__(self, other: float) -> SurfacePoint3:
        """
        Multiply the position of the surface point by a scalar value. The normal vector is not affected unless the
        scalar is negative, in which case the normal vector is inverted.
        :param other:
        :return:
        """
        ...

    def __truediv__(self, other: float) -> SurfacePoint3:
        """
        Divide the position of the surface point by a scalar value. The normal vector is not affected unless the
        scalar is negative, in which case the normal vector is inverted.
        :param other:
        :return:
        """
        ...

    def __neg__(self) -> SurfacePoint3:
        """
        Invert both the position AND the normal vector of the surface point.
        """
        ...

    def shifted(self, offset: float) -> SurfacePoint3:
        """
        Return a new surface point with the position shifted by the specified distance along the normal vector. The
        normal vector is unchanged.
        :param offset: the distance to shift the position by along the normal vector.
        :return:
        """
        ...

    def to_2d(self) -> SurfacePoint2:
        """
        Convert the surface point to a 2D surface point by dropping the z coordinate and the z component of the normal.
        :return: a new SurfacePoint2 object containing the x and y coordinates of the point and the x and y components
        of the normal.
        """
        ...

    def slerp(self, other: SurfacePoint3, t: float) -> SurfacePoint3:
        """
        Spherically interpolate between this surface point and another by parameter `t`. The
        position is linearly interpolated and the normal is spherically interpolated so that it
        remains unit length.

        :param other: the surface point to interpolate towards.
        :param t: the interpolation parameter, where 0.0 returns this point and 1.0 returns `other`.
        :return: a new surface point interpolated between this one and `other`.
        """
        ...


class Iso3:
    """
    A class representing an isometry in 3D space. An isometry is a transformation that preserves distances and angles,
    and is also sometimes known as a rigid body transformation.  It is composed of a translation and a rotation, with
    the rotation part being internally represented by a unit quaternion.

    `Iso3` objects can be used to transform 3D points, vectors, surface points, other isometries, and a few other types
    of objects. They can also be inverted and decomposed.
    """

    def __init__(self, matrix: NDArray[float]):
        """
        Attempt to create an isometry from a 4x4 matrix in the form of a numpy array. If the matrix is not a valid
        isometry (it is not orthogonal, it has scale or shear, etc.), an exception will be raised.

        Use this method if you explicitly have a known matrix to convert to an isometry, otherwise consider using a
        composition of the `from_translation` and `from_rotation` methods.

        :param matrix: a numpy array of shape (4, 4) containing the matrix representation of the isometry.
        """
        ...

    @staticmethod
    def identity() -> Iso3:
        """ Return the identity isometry. """
        ...

    @staticmethod
    def from_quaternion(tx: float, ty: float, tz: float, i: float, j: float, k: float, w: float) -> Iso3:
        """
        Create an isometry from a translation and a quaternion representing the rotation.
        :return: an isometry containing both translation and rotation components.
        """
        ...

    def to_quaternion(self) -> Tuple[float, float, float, float, float, float, float]:
        """
        Convert the isometry to a tuple containing the translation and quaternion components.
        :return: a tuple of 7 floats in the order (tx, ty, tz, i, j, k, w)
        """
        ...

    @staticmethod
    def from_translation(x: float, y: float, z: float) -> Iso3:
        """
        Create an isometry representing a translation by the specified x, y, and z components.
        :param x: the x component of the translation.
        :param y: the y component of the translation.
        :param z: the z component of the translation.
        :return: an isometry containing only a translation component
        """
        ...

    @staticmethod
    def from_rotation(angle: float, ax: float, ay: float, az: float) -> Iso3:
        """
        Create an isometry representing a rotation around an axis defined by a vector direction and the origin. The
        components of the direction will be automatically normalized before the rotation applied.

        When looking down the axis of rotation (the axis is pointing towards the observer), the rotation will be
        counter-clockwise.

        :param angle: the angle to rotate by in radians.
        :param ax: the x component of the rotation axis.
        :param ay: the y component of the rotation axis.
        :param az: the z component of the rotation axis.
        :return: the isometry representing the rotation.
        """
        ...

    @staticmethod
    def from_rot_axis(axis: Line3, angle: float) -> Iso3:
        """
        Create an isometry representing a rotation around an axis defined by a `Line3`, by a given angle. Unlike
        `from_rotation`, the axis does not need to pass through the origin.

        When looking down the axis of rotation (the axis is pointing towards the observer), the rotation will be
        counter-clockwise.

        :param axis: the axis of rotation.
        :param angle: the angle to rotate by in radians.
        :return: the isometry representing the rotation.
        """
        ...

    @staticmethod
    def from_xyzwpr(x: float, y: float, z: float, w: float, p: float, r: float) -> Iso3:
        """
        Create an isometry from the specified translation and rotation angles in yaw, pitch, and roll format, following
        the convention typically used in robotics. The angles are specified in degrees.
        :param x:
        :param y:
        :param z:
        :param w:
        :param p:
        :param r:
        :return:
        """
        ...

    def to_xyzwpr(self) -> List[float]:
        """
        Convert the isometry to a list of translation and rotation angles in yaw, pitch, and roll format, following the
        convention typically used in robotics. The angles are returned in degrees.
        :return: a list of 6 floats representing the translation and rotation angles.
        """
        ...

    def __matmul__(self, other: Transformable3) -> Transformable3:
        """
        Multiply another object by the isometry, transforming it and returning a new object of the same type.
        :param other: an object of one of the transformable types
        :return: a new object of the same type as the input object, transformed by the isometry.
        """
        ...

    def inverse(self) -> Iso3:
        """
        Get the inverse of the isometry. The inverse is the isometry that will undo the transformation of the original
        isometry, or the isometry that when applied to the original isometry will return the identity isometry.
        """
        ...

    def transform_points(self, points: NDArray[float]) -> NDArray[float]:
        """
        Transform an array of points using the isometry. The semantics of transforming points are such that the full
        matrix is applied, first rotating the point around the origin and then translating it by the translation vector.

        To transform vectors, use the `transform_vectors` method instead.

        This is an efficient way to transform a large number of points at once, rather than using the `@` operator
        individually on a large number of `Point3` objects.

        :param points: a numpy array of shape (N, 3)
        :return: a numpy array of shape (N, 3) containing the transformed points in the same order as the input.
        """
        ...

    def transform_vectors(self, vectors: NDArray[float]) -> NDArray[float]:
        """
        Transform an array of vectors using the isometry. The semantics of transforming vectors are such that only the
        rotation matrix is applied, and the translation vector is not used. The vectors retain their original
        magnitude, but their direction is rotated by the isometry.

        To transform points, use the `transform_points` method instead.

        This is an efficient way to transform a large number of vectors at once, rather than using the `@` operator
        individually on a large number of `Vector3` objects.

        :param vectors: a numpy array of shape (N, 3)
        :return: a numpy array of shape (N, 3) containing the transformed vectors in the same order as the input.
        """
        ...

    def as_numpy(self) -> NDArray[float]:
        """
        Return a copy of the 4x4 matrix representation of the isometry.
        """
        ...

    def flipped_around_x(self) -> Iso3:
        """
        Return a new isometry that flips the isometry 180° around the x-axis. The origin of the isometry will be
        preserved, but the y and z axes will point in the opposite directions.
        :return: a new isometry that is the result of the flip.
        """
        ...

    def flipped_around_y(self) -> Iso3:
        """
        Return a new isometry that flips the isometry 180° around the y-axis. The origin of the isometry will be
        preserved, but the x and z axes will point in the opposite directions.
        :return: a new isometry that is the result of the flip.
        """
        ...

    def flipped_around_z(self) -> Iso3:
        """
        Return a new isometry that flips the isometry 180° around the z-axis. The origin of the isometry will be
        preserved, but the x and y axes will point in the opposite directions.
        :return: a new isometry that is the result of the flip.
        """
        ...

    @property
    def origin(self) -> Point3:
        """
        Get the origin of the isometry as a Point3 object.
        :return: a Point3 object representing the origin of the isometry.
        """
        ...

    @property
    def x_direction(self) -> Vector3:
        """
        The world-space direction of the isometry's local x-axis.
        :return: a unit Vector3 along the transformed x-axis.
        """
        ...

    @property
    def y_direction(self) -> Vector3:
        """
        The world-space direction of the isometry's local y-axis.
        :return: a unit Vector3 along the transformed y-axis.
        """
        ...

    @property
    def z_direction(self) -> Vector3:
        """
        The world-space direction of the isometry's local z-axis.
        :return: a unit Vector3 along the transformed z-axis.
        """
        ...

    @property
    def x_axis(self) -> Line3:
        """
        A Line3 through the isometry's origin along its local x-axis.
        :return: a Line3 with origin at the isometry's origin and direction along the x-axis.
        """
        ...

    @property
    def y_axis(self) -> Line3:
        """
        A Line3 through the isometry's origin along its local y-axis.
        :return: a Line3 with origin at the isometry's origin and direction along the y-axis.
        """
        ...

    @property
    def z_axis(self) -> Line3:
        """
        A Line3 through the isometry's origin along its local z-axis.
        :return: a Line3 with origin at the isometry's origin and direction along the z-axis.
        """
        ...

    @property
    def translation(self) -> Iso3:
        """
        The translation component of the isometry, expressed as a separate isometry.
        """
        ...

    @property
    def rotation(self) -> Iso3:
        """
        The rotation component of the isometry, expressed as a separate isometry.
        """
        ...

    @staticmethod
    def from_rx(angle: float) -> Iso3:
        """
        Create an isometry representing a rotation around the x-axis by the specified angle in radians.

        When looking down the x-axis (the axis is pointing towards the observer), the rotation will be
        counter-clockwise.

        :param angle: the angle to rotate by in radians.
        :return: an isometry containing only a rotation component
        """
        ...

    @staticmethod
    def from_ry(angle: float) -> Iso3:
        """
        Create an isometry representing a rotation around the y-axis by the specified angle in radians.

        When looking down the y-axis (the axis is pointing towards the observer), the rotation will be
        counter-clockwise.

        :param angle: the angle to rotate by in radians.
        :return: an isometry containing only a rotation component
        """
        ...

    @staticmethod
    def from_rz(angle: float) -> Iso3:
        """
        Create an isometry representing a rotation around the z-axis by the specified angle in radians.

        When looking down the z-axis (the axis is pointing towards the observer), the rotation will be
        counter-clockwise.

        :param angle: the angle to rotate by in radians.
        :return: an isometry containing only a rotation component
        """
        ...

    @staticmethod
    def from_basis_xy(e0: Vector3, e1: Vector3, origin: Point3 | None = None) -> Iso3:
        """
        Create an isometry from two vectors defining the X and Y axes.

        This method creates an isometry where:
        - The X axis aligns with e0 (normalized)
        - The Y axis aligns with e1 (normalized and adjusted to be orthogonal to e0)
        - The Z axis is calculated as the cross product of X and Y

        :param e0: Vector defining the X axis direction
        :param e1: Vector defining the approximate Y axis direction (will be orthogonalized)
        :param origin: Optional point to use as the origin of the isometry (defaults to world origin)
        :return: A new Iso3 representing the coordinate system
        :raises: ValueError if the vectors are parallel or too small to create a valid basis
        """
        ...

    @staticmethod
    def from_basis_xz(e0: Vector3, e2: Vector3, origin: Point3 | None = None) -> Iso3:
        """
        Create an isometry from two vectors defining the X and Z axes.

        This method creates an isometry where:
        - The X axis aligns with e0 (normalized)
        - The Z axis aligns with e2 (normalized and adjusted to be orthogonal to e0)
        - The Y axis is calculated as the cross product of Z and X

        :param e0: Vector defining the X axis direction
        :param e2: Vector defining the approximate Z axis direction (will be orthogonalized)
        :param origin: Optional point to use as the origin of the isometry (defaults to world origin)
        :return: A new Iso3 representing the coordinate system
        :raises: ValueError if the vectors are parallel or too small to create a valid basis
        """
        ...

    @staticmethod
    def from_basis_yz(e1: Vector3, e2: Vector3, origin: Point3 | None = None) -> Iso3:
        """
        Create an isometry from two vectors defining the Y and Z axes.

        This method creates an isometry where:
        - The Y axis aligns with e1 (normalized)
        - The Z axis aligns with e2 (normalized and adjusted to be orthogonal to e1)
        - The X axis is calculated as the cross product of Y and Z

        :param e1: Vector defining the Y axis direction
        :param e2: Vector defining the approximate Z axis direction (will be orthogonalized)
        :param origin: Optional point to use as the origin of the isometry (defaults to world origin)
        :return: A new Iso3 representing the coordinate system
        :raises: ValueError if the vectors are parallel or too small to create a valid basis
        """
        ...

    @staticmethod
    def from_basis_yx(e1: Vector3, e0: Vector3, origin: Point3 | None = None) -> Iso3:
        """
        Create an isometry from two vectors defining the Y and X axes.

        This method creates an isometry where:
        - The Y axis aligns with e1 (normalized)
        - The X axis aligns with e0 (normalized and adjusted to be orthogonal to e1)
        - The Z axis is calculated as the cross product of X and Y

        :param e1: Vector defining the Y axis direction
        :param e0: Vector defining the approximate X axis direction (will be orthogonalized)
        :param origin: Optional point to use as the origin of the isometry (defaults to world origin)
        :return: A new Iso3 representing the coordinate system
        :raises: ValueError if the vectors are parallel or too small to create a valid basis
        """
        ...

    @staticmethod
    def from_basis_zx(e2: Vector3, e0: Vector3, origin: Point3 | None = None) -> Iso3:
        """
        Create an isometry from two vectors defining the Z and X axes.

        This method creates an isometry where:
        - The Z axis aligns with e2 (normalized)
        - The X axis aligns with e0 (normalized and adjusted to be orthogonal to e2)
        - The Y axis is calculated as the cross product of Z and X

        :param e2: Vector defining the Z axis direction
        :param e0: Vector defining the approximate X axis direction (will be orthogonalized)
        :param origin: Optional point to use as the origin of the isometry (defaults to world origin)
        :return: A new Iso3 representing the coordinate system
        :raises: ValueError if the vectors are parallel or too small to create a valid basis
        """
        ...

    @staticmethod
    def from_basis_zy(e2: Vector3, e1: Vector3, origin: Point3 | None = None) -> Iso3:
        """
        Create an isometry from two vectors defining the Z and Y axes.

        This method creates an isometry where:
        - The Z axis aligns with e2 (normalized)
        - The Y axis aligns with e1 (normalized and adjusted to be orthogonal to e2)
        - The X axis is calculated as the cross product of Y and Z

        :param e2: Vector defining the Z axis direction
        :param e1: Vector defining the approximate Y axis direction (will be orthogonalized)
        :param origin: Optional point to use as the origin of the isometry (defaults to world origin)
        :return: A new Iso3 representing the coordinate system
        :raises: ValueError if the vectors are parallel or too small to create a valid basis
        """
        ...


class SvdBasis3:
    """
    A class which creates a set of orthonormal basis vectors from a set of points in 3D space. The basis is created
    using a singular value decomposition of the points, and is very similar to the statistical concept of principal
    component analysis.

    The basis can be used to determine the rank of the point set, the variance of the points along the basis vectors,
    and to extract an isometry that will transform points from the world space to the basis space.  It is useful for
    orienting unknown point sets in a consistent way, for finding best-fit lines or planes, and for other similar
    tasks.
    """

    def __init__(self, points: NDArray[float], weights: NDArray[float] | None = None):
        """
        Create a basis from a set of points. The basis will be calculated using a singular value decomposition of the
        points.

        :param points: a numpy array of shape (n, 3) containing the points to calculate the basis from.
        :param weights: a numpy array of shape (n, ) containing the weights of the points. If None, all points will be
        weighted equally.
        """
        ...

    def to_iso3(self) -> Iso3:
        """
        Produce an isometry which will transform from the world space to the basis space.

        For example, if the basis is created from a set of points that lie in an arbitrary plane, transforming the
        original points by this isometry will move the points such that all points lie on the XY plane.
        :return: the isometry that transforms from the world space to the basis space.
        """
        ...

    @property
    def largest(self) -> Vector3:
        """
        The largest normalized basis vector.
        :return: a Vector3 object containing the largest basis vector.
        """
        ...

    @property
    def smallest(self) -> Vector3:
        """
        The smallest normalized basis vector.
        :return: a Vector3 object containing the smallest basis vector.
        """
        ...

    @property
    def basis_variances(self) -> NDArray[float]:
        """
        The variances of the basis vectors.
        :return: a numpy array of shape (3, ) containing the variances of the basis vectors.
        """
        ...

    @property
    def basis_stdevs(self) -> NDArray[float]:
        """
        The standard deviations of the basis vectors.
        :return: a numpy array of shape (3, ) containing the standard deviations of the basis vectors.
        """
        ...

    def rank(self, tol: float) -> int:
        """
        Retrieve the rank of the decomposition by counting the number of singular values that are
        greater than the provided tolerance.  A rank of 0 indicates that all singular values are
        less than the tolerance, and thus the point set is essentially a single point. A rank of 1
        indicates that the point set is essentially a line. A rank of 2 indicates that the point
        set exists roughly in a plane.  The maximum rank is 3, which indicates that the point set
        cannot be reduced to a lower dimension.

        The singular values do not directly have a clear physical meaning. They are square roots of
        the variance multiplied by the number of points used to compute the basis.  Thus, they can
        be interpreted in relation to each other, and when they are very small.

        This method should be used either when you know roughly what a cutoff tolerance for the
        problem you're working on should be, or when you know the cutoff value should be very
        small.  Otherwise, consider examining the standard deviations of the basis vectors
        instead, as they will be easier to interpret (`basis_stdevs()`).
        :param tol: the tolerance to use when determining the rank.
        :return: the rank of the decomposition.
        """
        ...


class Plane3:
    """
    A class representing a plane in 3D space. The plane is represented by a unit normal vector and a distance from the
    origin along the normal vector.
    """

    def __init__(self, a: float, b: float, c: float, d: float):
        """
        Create a plane from the equation ax + by + cz + d = 0.
        :param a: the x value of the unit normal vector.
        :param b: the y value of the unit normal vector.
        :param c: the z value of the unit normal vector.
        :param d: the distance from the origin along the normal vector.
        """
        ...

    @staticmethod
    def xy() -> Plane3:
        """
        Create the XY plane (normal along +Z, passing through the origin).
        :return: the XY plane.
        """
        ...

    @staticmethod
    def xz() -> Plane3:
        """
        Create the XZ plane (normal along +Y, passing through the origin).
        :return: the XZ plane.
        """
        ...

    @staticmethod
    def yz() -> Plane3:
        """
        Create the YZ plane (normal along +X, passing through the origin).
        :return: the YZ plane.
        """
        ...

    @staticmethod
    def from_point_normal(px: float, py: float, pz: float, nx: float, ny: float, nz: float) -> Plane3:
        """
        Create a plane passing through a given point with the specified normal direction.
        :param px: the x component of the point on the plane.
        :param py: the y component of the point on the plane.
        :param pz: the z component of the point on the plane.
        :param nx: the x component of the normal vector.
        :param ny: the y component of the normal vector.
        :param nz: the z component of the normal vector.
        :return: a Plane3 passing through the point with the given normal.
        :raises ValueError: if the normal vector has zero length.
        """
        ...

    @staticmethod
    def from_3_points(p1: Point3, p2: Point3, p3: Point3) -> Plane3:
        """
        Create a plane from three points, with the normal following the right-hand rule from
        p1 to p2 to p3.
        :param p1: the first point.
        :param p2: the second point.
        :param p3: the third point.
        :return: a Plane3 passing through all three points.
        :raises ValueError: if the points are collinear (or coincident).
        """
        ...

    @staticmethod
    def from_surface_point(surface_point: SurfacePoint3) -> Plane3:
        """
        Create a plane from a SurfacePoint3, using its point and normal directly.
        :param surface_point: the surface point to create the plane from.
        :return: a Plane3 passing through the surface point's position with its normal direction.
        """
        ...

    @staticmethod
    def from_fit(points: NDArray[float], weights: NDArray[float] | None = None) -> Plane3:
        """
        Fit a plane to a set of points using singular value decomposition, resulting in a
        least-squares fitting.
        :param points: the points to fit the plane to, as an (n, 3) array.
        :param weights: if provided, a length-n array of weights to multiply each point's
            residual by. If None, all points are weighted equally.
        :return: a new Plane3 fitted to the points.
        :raises ValueError: if the singular value decomposition fails (e.g. too few points).
        """
        ...

    @staticmethod
    def from_consensus(points: NDArray[float], sigma_max: float, max_iterations: int | None = None,
                       refinement_steps: int | None = None, confidence: float | None = None,
                       seed: int | None = None) -> Plane3:
        """
        Fit a plane to a set of points robustly using the MAGSAC++ consensus algorithm, rejecting gross outliers.
        Unlike a fixed-threshold RANSAC, this takes an upper bound on the inlier noise (`sigma_max`) rather than a
        hard inlier/outlier threshold, and refines each candidate with noise-marginalized iteratively reweighted
        least squares. The resulting plane passes through the centroid of the inlier set with a unit normal whose
        direction is not meaningful.

        :param points: the points to fit the plane to.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new Plane3 object representing the fitted plane.
        """
        ...

    def normal_reversed(self) -> Plane3:
        """
        Return a new plane in the same position as this one, but with the normal direction
        reversed, without modifying the original.
        :return: a new plane with the reversed normal vector.
        """
        ...

    def signed_distance_to_point(self, point: Point3) -> float:
        """
        Calculate the signed distance from the plane to a point. The distance will be positive if
        the point is on the same side of the plane as the normal vector, and negative if on the
        opposite side.
        :param point: the point to calculate the distance to.
        :return: the signed distance from the plane to the point.
        """
        ...

    def distance_to_point(self, point: Point3) -> float:
        """
        Calculate the unsigned (absolute) distance from the plane to a point.
        :param point: the point to calculate the distance to.
        :return: the distance from the plane to the point.
        """
        ...

    def point_is_positive(self, point: Point3) -> bool:
        """
        Return True if the point is in the positive half-space defined by the plane's normal
        (i.e. the signed distance is >= 0).
        :param point: the point to test.
        :return: True if the point is on the positive side of the plane.
        """
        ...

    def project_point(self, point: Point3) -> Point3:
        """
        Project a point onto the plane. The projected point will be the closest point on the plane
        to the input point.
        :param point: the point to project.
        :return: the projected point.
        """
        ...

    def project_vector(self, v: Vector3) -> Vector3:
        """
        Project a vector onto the plane by removing the component along the plane's normal.
        :param v: the vector to project.
        :return: the projected vector, lying in the plane.
        """
        ...

    def offset_by(self, shift: float) -> Plane3:
        """
        Return a new plane parallel to this one, displaced along its normal by the given distance.
        A positive value moves in the normal direction; negative moves opposite.
        :param shift: the distance to displace the plane along its normal.
        :return: a new parallel plane.
        """
        ...

    def intersect_distance(self, sp: SurfacePoint3) -> float | None:
        """
        Calculate the distance along the surface point's normal direction to the plane intersection.
        Returns None if the surface point's normal is parallel to the plane.
        :param sp: the surface point to intersect with the plane.
        :return: the distance along the normal to the intersection, or None.
        """
        ...

    @property
    def a(self) -> float:
        """
        Get the x value of the unit normal vector.
        :return: the x value of the unit normal vector.
        """
        ...

    @property
    def b(self) -> float:
        """
        Get the y value of the unit normal vector.
        :return: the y value of the unit normal vector.
        """
        ...

    @property
    def c(self) -> float:
        """
        Get the z value of the unit normal vector.
        :return: the z value of the unit normal vector.
        """
        ...

    @property
    def d(self) -> float:
        """
        Get the distance from the origin along the normal vector.
        :return: the distance from the origin along the normal vector.
        """
        ...

    @property
    def normal(self) -> Vector3:
        """
        Get the normal vector of the plane as a Vector3 object.
        :return: a Vector3 object representing the normal vector of the plane.
        """
        ...

    def intersect_plane(self, other: Plane3) -> Line3 | None:
        """
        Intersect this plane with another plane, returning the line of intersection, or None if
        the planes are parallel or coincident.
        :param other: the other plane to intersect with.
        :return: the line of intersection, or None.
        """
        ...

    def transformed_by(self, iso: Iso3) -> Plane3:
        """
        Return a new plane transformed by the given isometry.
        :param iso: the isometry to apply.
        :return: a new transformed Plane3.
        """
        ...


class Line3:
    """
    A parameterized line in 3D space: P(t) = origin + t * direction.

    The direction is not required to be normalized. Use the `normalized()` method or
    `Line3.from_points` to obtain a unit-speed parameterization where `t` equals arc length.
    """

    def __init__(self, ox: float, oy: float, oz: float, dx: float, dy: float, dz: float):
        """
        Create a line from an origin point (ox, oy, oz) and a direction vector (dx, dy, dz).
        The direction is stored as-is without normalization.
        :param ox: x component of the origin.
        :param oy: y component of the origin.
        :param oz: z component of the origin.
        :param dx: x component of the direction.
        :param dy: y component of the direction.
        :param dz: z component of the direction.
        """
        ...

    @staticmethod
    def from_points(p1: Point3, p2: Point3) -> Line3:
        """
        Create a line through two points. The direction is p2 - p1 (not normalized).
        :param p1: the origin point.
        :param p2: a second point on the line.
        :return: a new Line3.
        """
        ...

    @staticmethod
    def new_normalize(ox: float, oy: float, oz: float, dx: float, dy: float, dz: float) -> Line3:
        """
        Create a line from an origin and direction, normalizing the direction so that the
        parameter t equals arc length from the origin.
        :param ox: x component of the origin.
        :param oy: y component of the origin.
        :param oz: z component of the origin.
        :param dx: x component of the direction (will be normalized).
        :param dy: y component of the direction (will be normalized).
        :param dz: z component of the direction (will be normalized).
        :return: a new Line3 with a unit-length direction.
        """
        ...

    @staticmethod
    def from_fit(points: NDArray[float], weights: NDArray[float] | None = None) -> Line3:
        """
        Fit a line to a set of points using singular value decomposition, resulting in a
        least-squares fitting. The resulting parameterized line will have its t=0 sitting at the
        center of the SVD result.
        :param points: the points to fit the line to, as an (n, 3) array.
        :param weights: if provided, a length-n array of weights to multiply each point's
            residual by. If None, all points are weighted equally.
        :return: a new Line3 fitted to the points.
        :raises ValueError: if the singular value decomposition fails (e.g. too few points).
        """
        ...

    @staticmethod
    def from_consensus(points: NDArray[float], sigma_max: float, max_iterations: int | None = None,
                       refinement_steps: int | None = None, confidence: float | None = None,
                       seed: int | None = None) -> Line3:
        """
        Fit a line to a set of points robustly using the MAGSAC++ consensus algorithm, rejecting gross outliers.
        Unlike a fixed-threshold RANSAC, this takes an upper bound on the inlier noise (`sigma_max`) rather than a
        hard inlier/outlier threshold, and refines each candidate with noise-marginalized iteratively reweighted
        least squares.

        :param points: the points to fit the line to.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new Line3 object representing the fitted line.
        """
        ...

    @staticmethod
    def x_axis() -> Line3:
        """Return the X axis: origin at (0, 0, 0), direction (1, 0, 0)."""
        ...

    @staticmethod
    def y_axis() -> Line3:
        """Return the Y axis: origin at (0, 0, 0), direction (0, 1, 0)."""
        ...

    @staticmethod
    def z_axis() -> Line3:
        """Return the Z axis: origin at (0, 0, 0), direction (0, 0, 1)."""
        ...

    @property
    def origin(self) -> Point3:
        """
        The origin point of the line.
        :return: the origin as a Point3.
        """
        ...

    @property
    def direction(self) -> Vector3:
        """
        The direction vector of the line (not necessarily unit length).
        :return: the direction as a Vector3.
        """
        ...

    def at(self, t: float) -> Point3:
        """
        Return the point at parameter t: P(t) = origin + t * direction.
        :param t: the parameter value.
        :return: the point on the line at t.
        """
        ...

    def scalar_project(self, point: Point3) -> float:
        """
        Return the parameter t such that P(t) is the closest point on the line to the given point.
        :param point: the point to project.
        :return: the parameter t of the closest point.
        """
        ...

    def closest_point(self, point: Point3) -> Point3:
        """
        Return the closest point on the line to the given point.
        :param point: the point to find the closest location to.
        :return: the closest point on the line.
        """
        ...

    def distance_to(self, point: Point3) -> float:
        """
        Return the perpendicular distance from the given point to the line.
        :param point: the point to measure the distance from.
        :return: the perpendicular distance.
        """
        ...

    def intersect_plane(self, plane: Plane3) -> float | None:
        """
        Intersect the line with a plane, returning the parameter t at the intersection point, or
        None if the line is parallel to (or lies within) the plane.
        :param plane: the plane to intersect with.
        :return: the parameter t at the intersection, or None.
        """
        ...

    def project_onto_plane(self, plane: Plane3) -> Line3 | None:
        """
        Project this line onto a plane. The projected origin is the closest point on the plane to
        the line's origin, and the projected direction has its normal component removed. Returns
        None if the line is perpendicular to the plane (the projection degenerates to a point).
        :param plane: the plane to project onto.
        :return: the projected line, or None.
        """
        ...

    def normalized(self) -> Line3:
        """
        Return a new line with the same origin but a unit-length direction, so that t equals arc
        length from the origin.
        :return: a new Line3 with normalized direction.
        """
        ...

    def reversed(self) -> Line3:
        """
        Return a new line with the same origin, but with the direction inverted.
        :return: a new Line3 with the inverted direction.
        """
        ...

    def shifted_origin(self, delta_t: float) -> Line3:
        """
        Return a new line with the origin shifted by delta_t along the direction vector.
        :param delta_t: the distance to shift the origin along the direction.
        :return: a new Line3 with the shifted origin.
        """
        ...

    def slerp(self, other: Line3, t: float) -> Line3:
        """
        Return a new line whose origin and direction are spherically interpolated between this
        line and other by parameter t.
        :param other: the line to interpolate towards.
        :param t: the interpolation parameter, where 0.0 returns this line and 1.0 returns other.
        :return: a new interpolated Line3.
        """
        ...

    def transformed_by(self, iso: Iso3) -> Line3:
        """
        Return a new line with both origin and direction transformed by the given isometry.
        :param iso: the isometry to apply.
        :return: a new transformed Line3.
        """
        ...

    def intersect_sphere(self, sphere: Sphere3) -> list[float]:
        """
        Intersect the line with a sphere, returning 0, 1, or 2 parameters t at which the line
        meets the sphere surface.
        :param sphere: the sphere to intersect with.
        :return: a list of the parameter values at the intersection points.
        """
        ...

    def intersect_circle(self, circle: Circle3) -> float | None:
        """
        Intersect the line with the plane of a circle and check if the intersection point is
        within the circle. Returns None if the line does not intersect the circle.
        :param circle: the circle to intersect with.
        :return: the parameter t at the intersection, or None.
        """
        ...


class Segment3:
    """
    A class representing a line segment in 3D space. The segment is defined by two endpoints.
    """

    def __init__(self, x0: float, y0: float, z0: float, x1: float, y1: float, z1: float):
        """
        Create a line segment from two endpoints.
        :param x0: the x-coordinate of the first endpoint.
        :param y0: the y-coordinate of the first endpoint.
        :param z0: the z-coordinate of the first endpoint.
        :param x1: the x-coordinate of the second endpoint.
        :param y1: the y-coordinate of the second endpoint.
        :param z1: the z-coordinate of the second endpoint.
        """
        ...

    @staticmethod
    def from_fit(points: NDArray[float], weights: NDArray[float] | None = None) -> Segment3:
        """
        Fit a segment to a set of points by ordinary least squares. An infinite line is fit to the points, and the
        segment's endpoints are set to the extreme projections of the points onto that line, so the segment spans
        exactly the range covered by the input.

        This is not robust to gross outliers; for that, use `from_consensus`.
        :param points: the points to fit the segment to, as an (n, 3) array.
        :param weights: if provided, a length-n array of weights to multiply each point's residual by. Weights bias
            the fitted line only; the endpoints are still the extreme projections of every point. If None, all
            points are weighted equally.
        :return: a new ``Segment3`` object representing the fitted segment.
        :raises ValueError: if there are fewer than two distinct points.
        """
        ...

    @staticmethod
    def from_consensus(points: NDArray[float], sigma_max: float, max_iterations: int | None = None,
                       refinement_steps: int | None = None, confidence: float | None = None,
                       seed: int | None = None) -> Segment3:
        """
        Fit a segment to a set of points robustly using the MAGSAC++ consensus algorithm. A robust infinite line is
        estimated (rejecting gross outliers), and the segment's endpoints are set to the extreme projections of the
        *inlier* points onto that line, so outliers influence neither the line nor the segment's extent.

        :param points: the points to fit the segment to.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new ``Segment3`` object representing the fitted segment.
        """
        ...

    @property
    def a(self) -> Point3:
        """
        Get the first endpoint of the segment.
        :return: the first endpoint of the segment.
        """
        ...

    @property
    def b(self) -> Point3:
        """
        Get the second endpoint of the segment.
        :return: the second endpoint of the segment.
        """
        ...

    @property
    def length(self) -> float:
        """
        Get the length of the segment.
        :return: the length of the segment.
        """
        ...

    @property
    def direction(self) -> Vector3:
        """
        Get the direction vector of the segment, pointing from the first endpoint to the second
        endpoint. This vector is not normalized; its magnitude is the length of the segment.
        :return: the direction vector of the segment.
        """
        ...

    @property
    def aabb(self) -> Aabb3:
        """
        Get the axis-aligned bounding box of the segment.
        :return: the axis-aligned bounding box of the segment.
        """
        ...

    def to_line(self) -> Line3:
        """
        Convert the segment to an infinite line passing through its two endpoints.
        :return: a Line3 passing through the segment's endpoints.
        """
        ...

    def transformed_by(self, iso: Iso3) -> Segment3:
        """
        Return a new segment with both endpoints transformed by the given isometry.
        :param iso: the isometry to apply.
        :return: a new transformed Segment3.
        """
        ...

    def at(self, t: float) -> Point3:
        """
        Return the point at parameter t, where t=0 is the first endpoint and t=1 is the second.
        :param t: the parameter value.
        :return: the point on the segment at t.
        """
        ...

    def reversed(self) -> Segment3:
        """
        Return a new segment with the endpoints reversed.
        :return: a new Segment3 with a and b swapped.
        """
        ...

    def scalar_projection(self, other: Point3) -> float:
        """
        Calculate the scalar projection of a point onto the segment, where 0.0 represents the
        first endpoint and 1.0 represents the second endpoint. The result can be any finite value,
        including negative ones or ones greater than one.
        :param other: the point to project onto the segment.
        :return: the scalar projection parameter.
        """
        ...

    def closest_point(self, other: Point3) -> Point3:
        """
        Return the closest point on the segment to the given point, clamped to the segment's
        endpoints.
        :param other: the point to find the closest location to.
        :return: the closest point on the segment.
        """
        ...

    def at_t(self, t: float) -> Manifold1Pos3:
        """
        Return the manifold position (point, tangent direction, and arc length) at parameter t,
        where t=0 is the first endpoint and t=1 is the second.
        :param t: the parameter value.
        :return: the manifold position at t.
        """
        ...

    def closest_to_point(self, point: Point3) -> Manifold1Pos3:
        """
        Return the manifold position of the point on the segment closest to point, clamped to the
        segment's endpoints.
        :param point: the point to find the closest location to.
        :return: the manifold position of the closest point.
        """
        ...


class Sphere3:
    """
    A sphere in 3D space, defined by a center point and a radius.
    """

    def __init__(self, cx: float, cy: float, cz: float, radius: float):
        """
        Create a sphere from a center point and a radius.
        :param cx: x coordinate of the center.
        :param cy: y coordinate of the center.
        :param cz: z coordinate of the center.
        :param radius: the radius of the sphere.
        """
        ...

    @property
    def center(self) -> Point3:
        """
        The center point of the sphere.
        :return: the center as a Point3.
        """
        ...

    @property
    def r(self) -> float:
        """
        The radius of the sphere.
        :return: the radius.
        """
        ...

    @staticmethod
    def from_4_points(p0: Point3, p1: Point3, p2: Point3, p3: Point3) -> Sphere3:
        """
        Create the unique sphere passing through four points. Raises ``ValueError`` if the points
        are coplanar (or otherwise do not determine a unique sphere).

        :param p0: the first point.
        :param p1: the second point.
        :param p2: the third point.
        :param p3: the fourth point.
        :return: a new ``Sphere3``.
        """
        ...

    @staticmethod
    def from_min_enclosing(points: NDArray[float]) -> Sphere3:
        """
        Create the smallest sphere containing every point.

        A single point or identical points produce a zero-radius sphere. Collinear and coplanar
        points produce the smallest sphere in their affine subspace. Raises ``ValueError`` for an
        empty array.

        :param points: a numpy array of shape ``(n, 3)`` containing the points to enclose.
        :return: a new ``Sphere3``.
        """
        ...

    @staticmethod
    def from_fit(points: NDArray[float], weights: NDArray[float] | None = None) -> Sphere3:
        """
        Fit a sphere to a set of points by ordinary least squares. A closed-form algebraic (Kåsa-style) estimate
        provides the initial guess, which is then refined against the true geometric radial residuals with a weighted
        Levenberg-Marquardt minimization.

        This is not robust to gross outliers; for that, use `from_consensus`.
        :param points: the points to fit the sphere to, as an (n, 3) array.
        :param weights: if provided, a length-n array of weights to multiply each point's residual by. If None, all
            points are weighted equally.
        :return: a new ``Sphere3`` object representing the fitted sphere.
        :raises ValueError: if there are fewer than four points, or they are coplanar.
        """
        ...

    @staticmethod
    def from_consensus(points: NDArray[float], sigma_max: float, min_r: float | None = None,
                       max_r: float | None = None, max_iterations: int | None = None,
                       refinement_steps: int | None = None, confidence: float | None = None,
                       seed: int | None = None) -> Sphere3:
        """
        Fit a sphere to a set of points robustly using the MAGSAC++ consensus algorithm. Unlike a fixed-threshold
        RANSAC, this takes an upper bound on the inlier noise (`sigma_max`) rather than a hard inlier/outlier
        threshold, and refines each candidate with noise-marginalized iteratively reweighted least squares.

        :param points: the points to fit the sphere to.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param min_r: the minimum radius of the sphere. If None, no minimum will be enforced.
        :param max_r: the maximum radius of the sphere. If None, no maximum will be enforced.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new ``Sphere3`` object representing the fitted sphere.
        """
        ...

    def closest_point(self, test_point: Point3) -> SurfacePoint3 | None:
        """
        Return the closest point on the sphere's surface to test_point, along with the outward
        surface normal at that point. Returns None if test_point is at the exact center of the
        sphere.
        :param test_point: the point to find the closest surface location to.
        :return: a SurfacePoint3 on the sphere surface, or None.
        """
        ...

    def intersect_plane(self, plane: Plane3) -> Circle3 | None:
        """
        Intersect the sphere with a plane, returning the resulting circle, or None if the plane
        does not intersect the sphere.
        :param plane: the plane to intersect with.
        :return: the intersection circle, or None.
        """
        ...

    def intersect_sphere(self, other: Sphere3) -> Circle3 | None:
        """
        Intersect this sphere with another sphere, returning the resulting circle, or None if the
        spheres do not intersect (too far apart, one inside the other, or concentric).
        :param other: the other sphere to intersect with.
        :return: the intersection circle, or None.
        """
        ...

    def transformed_by(self, iso: Iso3) -> Sphere3:
        """
        Return a new sphere with its center transformed by the given isometry. The radius is
        unaffected.
        :param iso: the isometry to apply.
        :return: a new transformed Sphere3.
        """
        ...

    def intersect_ray(self, line: Line3) -> SurfacePoint3 | None:
        """
        Intersect the sphere with a ray (a parameterized line, considering only non-negative
        parameter values), returning the closest surface point and its outward normal, or None if
        the ray does not intersect the sphere.
        :param line: the line whose non-negative parameter range is treated as the ray.
        :return: the closest intersection point with its outward normal, or None.
        """
        ...


class Manifold1Pos3:
    """
    A position on a 1D manifold (curve) embedded in 3D space, holding the arc length from the
    origin, the world-space point, and the tangent direction at that point.
    """

    @property
    def l(self) -> float:
        """
        The arc length position along the manifold from the reference origin.
        :return: the arc length as a float.
        """
        ...

    @property
    def point(self) -> Point3:
        """
        The position of this manifold point in world-space 3D coordinates.
        :return: a Point3.
        """
        ...

    @property
    def direction(self) -> Vector3:
        """
        The unit tangent direction of the manifold at this position, pointing in the direction of
        increasing arc length.
        :return: a unit Vector3.
        """
        ...


class Circle3:
    """
    A flat circle in 3D space, defined by a center point, a unit normal vector, and a radius.
    The circle lies in the plane whose normal passes through the center.
    """

    def __init__(
        self,
        cx: float,
        cy: float,
        cz: float,
        nx: float,
        ny: float,
        nz: float,
        radius: float,
    ):
        """
        Create a circle from a center point, a normal direction, and a radius.
        The normal vector (nx, ny, nz) will be normalized automatically.
        :param cx: x coordinate of the center.
        :param cy: y coordinate of the center.
        :param cz: z coordinate of the center.
        :param nx: x component of the normal.
        :param ny: y component of the normal.
        :param nz: z component of the normal.
        :param radius: the radius of the circle.
        :raises ValueError: if the normal vector has zero length.
        """
        ...

    @staticmethod
    def from_fit(points: NDArray[float], weights: NDArray[float] | None = None) -> Circle3:
        """
        Fit a circle to a set of 3D points by ordinary least squares. A closed-form estimate (the best-fit plane
        combined with an in-plane algebraic circle fit) provides the initial guess, which is then refined against the
        true geometric point-to-circle distances with a weighted Levenberg-Marquardt minimization.

        This is not robust to gross outliers; for that, use `from_consensus`.
        :param points: the points to fit the circle to, as an (n, 3) array.
        :param weights: if provided, a length-n array of weights to multiply each point's residual by. If None, all
            points are weighted equally.
        :return: a new ``Circle3`` object representing the fitted circle.
        :raises ValueError: if there are fewer than three points, or they are collinear.
        """
        ...

    @staticmethod
    def from_consensus(points: NDArray[float], sigma_max: float, min_r: float | None = None,
                       max_r: float | None = None, max_iterations: int | None = None,
                       refinement_steps: int | None = None, confidence: float | None = None,
                       seed: int | None = None) -> Circle3:
        """
        Fit a circle to a set of 3D points robustly using the MAGSAC++ consensus algorithm in the native 3D
        dimension. Each candidate is a full 3D circle and residuals are true point-to-circle distances, so this is
        robust to out-of-plane outliers (unlike `from_consensus_planar`). Like the 2D consensus fit, it takes an
        upper bound on the inlier noise (`sigma_max`) rather than a hard inlier/outlier threshold.

        :param points: the 3D points to fit the circle to, as an (n, 3) array.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param min_r: the minimum radius of the circle. If None, no minimum will be enforced.
        :param max_r: the maximum radius of the circle. If None, no maximum will be enforced.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new `Circle3` object representing the fitted circle.
        """
        ...

    @staticmethod
    def from_consensus_planar(points: NDArray[float], sigma_max: float, min_r: float | None = None,
                              max_r: float | None = None, max_iterations: int | None = None,
                              refinement_steps: int | None = None, confidence: float | None = None,
                              seed: int | None = None) -> Circle3:
        """
        Fit a circle to a set of 3D points using the MAGSAC++ consensus algorithm, by first projecting the points
        onto their best-fit plane, running the 2D consensus fit there, and lifting the result back into 3D. This is
        fast and works well when the points genuinely lie near a common plane, but because the plane is estimated
        from all points (including outliers), gross out-of-plane outliers will degrade the result; use
        `from_consensus` in that case.

        :param points: the 3D points to fit the circle to, as an (n, 3) array.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param min_r: the minimum radius of the circle. If None, no minimum will be enforced.
        :param max_r: the maximum radius of the circle. If None, no maximum will be enforced.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new `Circle3` object representing the fitted circle.
        """
        ...

    @property
    def r(self) -> float:
        """
        The radius of the circle.
        :return: the radius.
        """
        ...

    @property
    def center(self) -> Point3:
        """
        The center point of the circle in world space.
        :return: the center as a Point3.
        """
        ...

    @property
    def normal(self) -> Vector3:
        """
        The unit normal vector of the circle's plane.
        :return: the normal as a Vector3.
        """
        ...

    @property
    def plane(self) -> Plane3:
        """
        The plane that the circle lies in.
        :return: the plane as a Plane3.
        """
        ...

    def closest_point(self, test_point: Point3) -> SurfacePoint3 | None:
        """
        Return the point on the circle's perimeter closest to test_point, paired with the tangent
        direction at that point (following the right-hand rule around the normal). Returns None if
        test_point lies on the axis through the center along the normal, where every point on the
        circle is equally close.
        :param test_point: the point to find the closest location to.
        :return: a SurfacePoint3 at the closest position on the circle, or None if ambiguous.
        """
        ...

    def intersect_plane(self, plane: Plane3) -> list[Point3]:
        """
        Intersect the circle with a plane, returning 0, 1, or 2 intersection points. Returns an
        empty list if the plane does not intersect the circle, or for the degenerate case where
        the plane is parallel to (or coincident with) the circle's own plane.
        :param plane: the plane to intersect with.
        :return: a list of 0, 1, or 2 intersection points.
        """
        ...

    def max_extent_point(self, dx: float, dy: float, dz: float) -> Point3:
        """
        Return the point on the circle that maximizes the dot product with the given direction
        vector.
        :param dx: x component of the direction vector.
        :param dy: y component of the direction vector.
        :param dz: z component of the direction vector.
        :return: the point on the circle maximizing `point . direction`.
        :raises ValueError: if the direction is parallel to the circle's normal.
        """
        ...

    def flip_normal(self) -> None:
        """
        Reverse the normal direction of the circle in place.
        """
        ...

    def normal_reversed(self) -> Circle3:
        """
        Return a new circle with the normal direction reversed, without modifying the original.
        :return: a new Circle3 with the reversed normal.
        """
        ...

    def transformed_by(self, iso: Iso3) -> Circle3:
        """
        Return a new circle with its center and normal transformed by the given isometry.
        :param iso: the isometry to apply.
        :return: a new transformed Circle3.
        """
        ...

    @staticmethod
    def from_3_points(p0: Point3, p1: Point3, p2: Point3) -> Circle3:
        """
        Create the unique circle passing through three non-collinear points.
        :param p0: the first point.
        :param p1: the second point.
        :param p2: the third point.
        :return: a new Circle3 passing through all three points.
        :raises ValueError: if the points are collinear.
        """
        ...


class Cylinder3:
    """
    A cylinder in 3D space, defined by a starting point, a unit direction, a radius, and a
    length. The cylinder's axis runs from `center` to `center + direction * length`, and the
    cylindrical surface is every point at distance `radius` from that axis within its extent.

    Because the axis direction is stored as a unit vector rather than being implied by a
    non-zero length, `length` and `radius` may independently be zero: a zero-length cylinder is
    a flat disc, a zero-radius cylinder is a line segment, and a cylinder with both zero is a
    point.
    """

    def __init__(
        self,
        cx: float,
        cy: float,
        cz: float,
        dx: float,
        dy: float,
        dz: float,
        radius: float,
        length: float,
    ):
        """
        Create a cylinder from a starting point, a unit axis direction, a radius, and a length.
        The direction vector (dx, dy, dz) will be normalized automatically.
        :param cx: x coordinate of the starting point.
        :param cy: y coordinate of the starting point.
        :param cz: z coordinate of the starting point.
        :param dx: x component of the axis direction.
        :param dy: y component of the axis direction.
        :param dz: z component of the axis direction.
        :param radius: the radius of the cylinder.
        :param length: the full length of the cylinder along its axis; the cylinder extends from
            (cx, cy, cz) to (cx, cy, cz) + (dx, dy, dz) * length.
        :raises ValueError: if the direction vector has zero length.
        """
        ...

    @staticmethod
    def from_points(p0: Point3, p1: Point3, radius: float) -> Cylinder3:
        """
        Create a cylinder whose axis runs between two points, with the given radius. The
        starting point is `p0`, the direction points from `p0` towards `p1`, and the length is
        the distance between them.
        :param p0: the point at the center of the cylinder's starting cap.
        :param p1: the point at the center of the cylinder's ending cap.
        :param radius: the radius of the cylinder.
        :return: a new `Cylinder3`.
        :raises ValueError: if p0 and p1 are coincident.
        """
        ...

    @staticmethod
    def from_consensus(points: NDArray[float], normals: NDArray[float], sigma_max: float,
                       min_r: float | None = None, max_r: float | None = None,
                       max_iterations: int | None = None, refinement_steps: int | None = None,
                       confidence: float | None = None, seed: int | None = None) -> Cylinder3:
        """
        Fit a cylinder to a set of oriented surface points robustly using the MAGSAC++ consensus algorithm. Unlike a
        fixed-threshold RANSAC, this takes an upper bound on the inlier noise (`sigma_max`) rather than a hard
        inlier/outlier threshold, and refines each candidate with noise-marginalized iteratively reweighted least
        squares. The point normals are used only to bootstrap the axis estimate; scoring and refinement use the point
        positions alone. The returned cylinder is bounded to the axial extent of its inlier points.

        :param points: the point positions to fit the cylinder to, as an (n, 3) array.
        :param normals: the surface normals at each point, as a matching (n, 3) array. Each is normalized internally.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param min_r: the minimum radius of the cylinder. If None, no minimum will be enforced.
        :param max_r: the maximum radius of the cylinder. If None, no maximum will be enforced.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new ``Cylinder3`` object representing the fitted cylinder.
        """
        ...

    @property
    def center(self) -> Point3:
        """
        The point at the base of the cylinder's axis, in world space.
        :return: the starting point as a Point3.
        """
        ...

    @property
    def direction(self) -> Vector3:
        """
        The unit direction of the cylinder's axis.
        :return: the direction as a Vector3.
        """
        ...

    @property
    def r(self) -> float:
        """
        The radius of the cylinder.
        :return: the radius.
        """
        ...

    @property
    def length(self) -> float:
        """
        The full length of the cylinder along its axis.
        :return: the length.
        """
        ...

    @property
    def a(self) -> Point3:
        """
        The point at the center of the cylinder's starting cap. Identical to `center`; provided
        for consistency with the `Segment3` endpoint API.
        :return: the starting point as a Point3.
        """
        ...

    @property
    def b(self) -> Point3:
        """
        The point at the center of the cylinder's ending cap, at `center + direction * length`.
        :return: the ending point as a Point3.
        """
        ...

    @property
    def axis(self) -> Line3:
        """
        The infinite line running through the cylinder's axis, in the direction of `direction`.
        :return: the axis as a Line3.
        """
        ...

    @property
    def start_cap(self) -> Circle3:
        """
        The circle bounding the starting cap of the cylinder, with its normal pointing outward
        (opposite `direction`).
        :return: the starting cap as a Circle3.
        """
        ...

    @property
    def end_cap(self) -> Circle3:
        """
        The circle bounding the ending cap of the cylinder, with its normal pointing outward
        (the same direction as `direction`).
        :return: the ending cap as a Circle3.
        """
        ...

    @property
    def volume(self) -> float:
        """
        The volume of the (solid) cylinder.
        :return: the volume.
        """
        ...

    @property
    def lateral_area(self) -> float:
        """
        The area of the cylinder's lateral (side) surface, excluding the end caps.
        :return: the lateral surface area.
        """
        ...

    def contains_point(self, test_point: Point3) -> bool:
        """
        Return True if test_point lies within (or on the boundary of) the solid cylinder.
        :param test_point: the point to test.
        :return: whether the point is inside or on the boundary of the cylinder.
        """
        ...

    def transformed_by(self, iso: Iso3) -> Cylinder3:
        """
        Return a new cylinder transformed by the given isometry, without modifying the original.
        :param iso: the isometry to apply.
        :return: a new transformed Cylinder3.
        """
        ...

    def reversed(self) -> Cylinder3:
        """
        Return a new cylinder occupying the same physical volume but with the axis direction
        reversed, without modifying the original. The starting point (`center`/`a()`) becomes
        the old ending point (`b()`) and vice versa.
        :return: a new reversed Cylinder3.
        """
        ...

    def closest_point(self, test_point: Point3, infinite: bool) -> SurfacePoint3 | None:
        """
        Project test_point onto the cylinder's lateral surface (no end caps) and return the
        closest point paired with its outward normal. Returns None if test_point lies exactly on
        the cylinder's axis, where every point around the wall at that axial position is equally
        close.
        :param test_point: the point to find the closest surface location to.
        :param infinite: if False, the result is clamped to within the cylinder's ends; if True,
            the lateral surface is treated as extending infinitely in both directions.
        :return: a SurfacePoint3 on the cylinder's lateral surface, or None if ambiguous.
        """
        ...


class Cone3:
    """
    A cone in 3D space, defined by a tip (apex) point, a unit direction, a height, and a base
    radius. The cone's axis runs from `tip` to `tip + direction * height`, and the lateral
    surface is every point whose distance from the axis grows linearly from 0 at `tip` to
    `radius` at the base.

    Because the axis direction is stored as a unit vector rather than being implied by a
    non-zero height, `height` and `radius` may independently be zero: a zero-height cone is a
    flat disc, a zero-radius cone is a line segment, and a cone with both zero is a point.
    """

    def __init__(
        self,
        tx: float,
        ty: float,
        tz: float,
        dx: float,
        dy: float,
        dz: float,
        height: float,
        radius: float,
    ):
        """
        Create a cone from a tip (apex) point, a unit axis direction, a height, and a base
        radius. The direction vector (dx, dy, dz) will be normalized automatically.
        :param tx: x coordinate of the apex.
        :param ty: y coordinate of the apex.
        :param tz: z coordinate of the apex.
        :param dx: x component of the axis direction, from the tip towards the base.
        :param dy: y component of the axis direction.
        :param dz: z component of the axis direction.
        :param height: the distance from the tip to the base along the axis.
        :param radius: the radius of the circular base.
        :raises ValueError: if the direction vector has zero length.
        """
        ...

    @staticmethod
    def from_points(tip: Point3, base_center: Point3, radius: float) -> Cone3:
        """
        Create a cone from a tip point and a base center point, with the given base radius. The
        direction points from `tip` towards `base_center`, and the height is the distance
        between them.
        :param tip: the apex of the cone.
        :param base_center: the center point of the cone's circular base.
        :param radius: the radius of the circular base.
        :return: a new `Cone3`.
        :raises ValueError: if tip and base_center are coincident.
        """
        ...

    @staticmethod
    def from_consensus(points: NDArray[float], normals: NDArray[float], sigma_max: float,
                       min_half_angle: float | None = None, max_half_angle: float | None = None,
                       max_iterations: int | None = None, refinement_steps: int | None = None,
                       confidence: float | None = None, seed: int | None = None) -> Cone3:
        """
        Fit a cone to a set of oriented surface points robustly using the MAGSAC++ consensus algorithm. Unlike a
        fixed-threshold RANSAC, this takes an upper bound on the inlier noise (`sigma_max`) rather than a hard
        inlier/outlier threshold, and refines each candidate with noise-marginalized iteratively reweighted least
        squares. The point normals are used only to bootstrap the apex estimate; scoring and refinement use the point
        positions alone. The returned cone is bounded to the axial extent of its inlier points.

        :param points: the point positions to fit the cone to, as an (n, 3) array.
        :param normals: the surface normals at each point, as a matching (n, 3) array. Each is normalized internally.
        :param sigma_max: the upper bound on the expected inlier noise, in the same units as the points.
        :param min_half_angle: the minimum half-angle of the cone, in radians. If None, no minimum will be enforced.
        :param max_half_angle: the maximum half-angle of the cone, in radians. If None, no maximum will be enforced.
        :param max_iterations: the maximum number of minimal-sample iterations. If None, a default of 500 is used.
        :param refinement_steps: the number of iteratively reweighted refinement steps per candidate. If None, a
            default of 4 is used.
        :param confidence: the probability used for adaptive termination. If None, a default of 0.99 is used.
        :param seed: an optional fixed RNG seed for reproducible sampling. If None, a random seed is used.
        :return: a new ``Cone3`` object representing the fitted cone.
        """
        ...

    @property
    def tip(self) -> Point3:
        """
        The apex of the cone, in world space.
        :return: the tip as a Point3.
        """
        ...

    @property
    def direction(self) -> Vector3:
        """
        The unit direction of the cone's axis, from the tip towards the base.
        :return: the direction as a Vector3.
        """
        ...

    @property
    def height(self) -> float:
        """
        The distance from the tip to the base along the axis.
        :return: the height.
        """
        ...

    @property
    def r(self) -> float:
        """
        The radius of the cone's base.
        :return: the radius.
        """
        ...

    @property
    def base_center(self) -> Point3:
        """
        The center point of the cone's base, at `tip + direction * height`.
        :return: the base center as a Point3.
        """
        ...

    @property
    def axis(self) -> Line3:
        """
        The infinite line running through the cone's axis, from the tip in the direction of
        `direction`.
        :return: the axis as a Line3.
        """
        ...

    @property
    def base(self) -> Circle3:
        """
        The circle bounding the base of the cone, with its normal pointing outward (the same
        direction as `direction`).
        :return: the base as a Circle3.
        """
        ...

    @property
    def half_angle(self) -> float:
        """
        The half-angle of the cone: the angle between the axis and the lateral surface, in
        radians.
        :return: the half-angle in radians.
        """
        ...

    @property
    def slant_height(self) -> float:
        """
        The slant height of the cone: the distance from the tip to a point on the rim of the
        base, along the lateral surface.
        :return: the slant height.
        """
        ...

    @property
    def volume(self) -> float:
        """
        The volume of the (solid) cone.
        :return: the volume.
        """
        ...

    @property
    def lateral_area(self) -> float:
        """
        The area of the cone's lateral surface, excluding the base.
        :return: the lateral surface area.
        """
        ...

    def contains_point(self, test_point: Point3) -> bool:
        """
        Return True if test_point lies within (or on the boundary of) the solid cone.
        :param test_point: the point to test.
        :return: whether the point is inside or on the boundary of the cone.
        """
        ...

    def transformed_by(self, iso: Iso3) -> Cone3:
        """
        Return a new cone transformed by the given isometry, without modifying the original.
        :param iso: the isometry to apply.
        :return: a new transformed Cone3.
        """
        ...

    def closest_point(self, test_point: Point3, infinite: bool) -> SurfacePoint3 | None:
        """
        Project test_point onto the cone's lateral surface (no base cap) and return the closest
        point paired with its outward normal, clamped between the tip and the base rim. Returns
        None if test_point lies on the cone's axis, where all directions around the surface are
        equally close, or if the cone is degenerate (zero height).
        :param test_point: the point to find the closest surface location to.
        :param infinite: if False, the result is clamped between the tip and the base rim; if
            True, the result may extend anywhere on the hourglass shape formed by an infinite
            cone.
        :return: a SurfacePoint3 on the cone's lateral surface, or None if ambiguous.
        """
        ...


class TransversePlane:
    """
    The result of `Mesh3.transverse_plane`: the plane found, along with diagnostics showing how well
    the balance condition was met and how well the plane was determined.
    """

    @property
    def plane(self) -> Plane3:
        """
        The plane through the query point whose section goes across the feature, with its normal
        oriented the same way as the guess.
        """
        ...

    @property
    def evaluations(self) -> int:
        """
        The number of times the band was evaluated, including the evaluations that measure the
        sensitivity at the solution.
        """
        ...

    @property
    def residual(self) -> float:
        """
        The magnitude of the balance residual at the solution divided by the section's length.
        Dimensionless; a well-converged solve on a clean sweep sits near zero.
        """
        ...

    @property
    def coverage(self) -> float:
        """
        The smaller eigenvalue of the coverage matrix divided by the section's length, from ``0`` (the
        outward normals are all parallel, so the direction is undetermined) to ``0.5`` (a full closed
        loop). A half loop or a U-shaped groove profile sits between.
        """
        ...

    @property
    def sensitivity(self) -> float:
        """
        The smaller singular value of the residual's Jacobian with respect to the plane's tilt at the
        solution: how much the normalized residual changes per radian of the tilt it is least
        sensitive to. It equals the coverage on a constant-section sweep when the point is at the
        center of the section; an off-center point or a changing section moves it away from that.
        """
        ...

    @property
    def face_count(self) -> int:
        """The number of band faces that took part in the final evaluation."""
        ...

    @property
    def band(self) -> float:
        """The band half-width that was used, in the mesh's units."""
        ...


class PlanarSection:
    """
    The result of `Mesh3.section_with_plane`: the section curves in world coordinates, together
    with the `PlanarMap` that brings them into the plane's two-dimensional coordinates and maps 2D
    results back into the world.

    The map is chosen when the section is taken according to the frame arguments passed to
    `section_with_plane`, so everything derived from the section in 2D shares one frame. Retaining
    the curves in 3D also lets the section be queried where it lies on the part.
    """

    @property
    def curves(self) -> CurveGroup3:
        """The section curves in world coordinates, one member per loop or open strand."""
        ...

    @property
    def map(self) -> PlanarMap:
        """The mapping between the world and the plane's 2D coordinate system."""
        ...

    def to_2d(self) -> CurveGroup2:
        """
        Bring the section curves into the plane's two-dimensional coordinates. This is
        `section.map.curve_group_to_2d(section.curves)`, provided because it is what nearly every
        caller needs next.

        :return: the section as a `CurveGroup2`, with loops closed.
        :raises ValueError: if a member collapses under the projection. This cannot happen to curves
            produced by the cut itself, but may occur if the group is later modified or transformed.
        """
        ...


class Mesh3:
    """
    A class holding an unstructured, 3-dimensional mesh of triangles.
    """

    def __init__(
            self,
            points: NDArray[float],
            faces: NDArray[numpy.uint32],
            merge_duplicates: bool = False,
            delete_degenerate: bool = False,
            is_solid: bool = False
    ):
        """
        Create an engeom mesh from points and triangles.  The points should be a numpy array of shape (n, 3), while
        the triangles should be a numpy array of shape (m, 3) containing the indices of the points that make up each
        triangle. The triangles should be specified in counter-clockwise order when looking at the triangle from the
        front/outside.

        !!! tip
            If you get an error `TypeError: argument 'faces': 'ndarray' object cannot be converted to 'PyArray<T, D>'`,
            make sure to convert the faces array to an unsigned integer type, e.g. `numpy.uint32`.

        :param points: a numpy array of shape (n, 3) containing the points of the mesh.
        :param faces: a numpy array of shape (m, 3) containing the triangles of the mesh, should be uint.
        :param merge_duplicates: merge duplicate points and triangles
        :param delete_degenerate: delete degenerate triangles
        :param is_solid: whether distance queries should treat the interior as solid, returning zero distance for
            points inside the mesh.
        """
        ...

    @property
    def aabb(self) -> Aabb3:
        """ Get the axis-aligned bounding box of the mesh. """
        ...

    @staticmethod
    def load_stl(path: str | Path, merge_duplicates: bool = False, delete_degenerate: bool = False,
                 is_solid: bool = False) -> Mesh3:
        """
        Load a mesh from an STL file. This will return a new mesh object containing the vertices and triangles from the
        file.  Optional parameters can be used to control the behavior of the loader when handling duplicate vertices/
        triangles and degenerate triangles.

        !!! note
            The STL loader will automatically merge duplicate vertices due to the extreme redundancy of the STL format,
            but the `merge_duplicates` flag will control whether to merge vertices when new meshes are appended to the
            existing mesh.

        :param path: the path to the STL file to load.
        :param merge_duplicates: merge duplicate vertices and triangles. If None, the default behavior is to do nothing
        :param delete_degenerate: delete degenerate triangles. If None, the default behavior is to do nothing
        :param is_solid: whether distance queries should treat points inside the mesh as being at zero distance
        :return: the mesh object containing the data from the file.
        """
        ...

    @staticmethod
    def load_ply(path: str | Path, is_solid: bool = False) -> Mesh3:
        """
        Loads a PLY (Polygon File Format or Stanford Triangle Format) file and returns its corresponding
        mesh representation.

        Every attribute the file carries is preserved on the mesh. A PLY point cloud, which has no faces, is refused;
        load those with `PointCloud3.load_ply`.

        :param path: The file path to the PLY file, provided as a string or Path object.
        :param is_solid: whether distance queries should treat points inside the mesh as being at zero distance
        :return: A Mesh3 object constructed from the contents of the PLY file.
        """
        ...

    def save_ply(self, path: str | Path, binary: bool = True):
        """
        Write the mesh to a PLY file, preserving every attribute it carries.

        :param path: the path to write to, which is overwritten if it exists.
        :param binary: write a binary payload rather than ascii.
        """
        ...

    @staticmethod
    def load_g3d(path: str | Path, is_solid: bool = False) -> Mesh3:
        """
        Load a mesh from a GOM `.g3d` file, the format written by GOM's Atos scanner and GOM/Zeiss Inspect.

        A `.g3d` file can in principle carry several kinds of view (point clouds, scan sections, colored
        meshes), but only the triangle mesh view is read; any other view present in the file is skipped.

        :param path: the path to the `.g3d` file to load.
        :param is_solid: whether distance queries should treat points inside the mesh as being at zero distance
        :return: the mesh loaded from the file.
        """
        ...

    @staticmethod
    def load_lptf3(
        file_path: str | Path,
        take_every: int = 1,
        look_scale: float | None = None,
        weight_scale: float | None = None,
        max_move: float | None = None,
    ) -> Mesh3:
        """
        This function reads a LPTF3 file, which is a compact file format for storing 3D point data
        taken from a laser profile triangulation scanner. The format is simple and compact, capable
        of practically storing about 200k points (with an 8-bit color value each) per MB when using a
        16-bit coordinate format, or half that when using a 32-bit coordinate format.

        The way the data is loaded is controlled by the keyword arguments:
          - By default (no smoothing parameters given) the points are decimated by row: `take_every=1`
            loads every point, while `take_every=n` loads every nth row, roughly matching the x
            spacing of the points to the gap distance between rows for an approximately uniform,
            grid-like spacing. This is the fastest method.
          - If the smoothing parameters `look_scale`, `weight_scale`, and `max_move` are all given, a
            gaussian smoothing filter is applied on top of the decimation using the full original
            cloud. This is the slowest method but can remove a significant amount of noise. The three
            smoothing parameters must be given together or all left unset.

        Once the points are loaded, they will be converted into a triangle mesh by connecting points in adjacent
        rows with triangles that meet certain edge length criterial. The result is a fast mesh that can be built
        using knowledge of the LPTF3's internal structure rather than having to rely on more general techniques
        that can build meshes from arbitrary point clouds.

        :param file_path: the path to the LPTF3 file to load.
        :param take_every: the interval at which to take rows from the file. `take_every=1` loads every point.
        :param look_scale: the smoothing sampling window relative to the `take_every` spacing (1 matches the
            `take_every` spacing, 2 uses twice that). A reasonable default for preserving detail is 0.5. Must be
            given together with `weight_scale` and `max_move`.
        :param weight_scale: during smoothing, neighboring points are weighted by their distance from the point
            being smoothed; at `weight_scale` of 1 the gaussian standard deviation is slightly larger than the
            `look_scale` distance. Must be given together with `look_scale` and `max_move`.
        :param max_move: the maximum distance a point can move when smoothing. A point attempting to move more than
            10x this distance is not moved at all; otherwise it is clamped to this distance. Must be given together
            with `look_scale` and `weight_scale`.
        :raises ValueError: if only some of the smoothing parameters are supplied.
        """
        ...

    @staticmethod
    def load_tc_row_points(
        file_path: str | Path,
        take_every: int = 1,
        look_scale: float | None = None,
        weight_scale: float | None = None,
        max_move: float | None = None,
    ) -> Mesh3:
        """
        Read a `.tcrpf3` row-organized point file and mesh it by triangulating adjacent rows.

        Points that belong to no face are discarded, so the point buffer is a subset of what
        `PointCloud3.load_tc_row_points` returns for the same file.

        The load keywords mean what they do for `load_lptf3`:

        * If `take_every` is 1 (the default) and no smoothing parameters are given, every point is loaded.
        * If `take_every` is greater than 1, the scan is thinned to approximately one point per N row pitches in
          both directions, producing approximately square spacing.
        * If `look_scale`, `weight_scale`, and `max_move` are all given, a Gaussian smoothing filter is applied
          after thinning and uses the discarded full-resolution points. These three parameters form an
          all-or-nothing group.

        :param file_path: the path to the tcrpf3 file.
        :param take_every: thin to approximately one point per N row pitches.
        :param look_scale: the smoothing neighborhood size, as a multiple of the row spacing.
        :param weight_scale: the Gaussian-weight sigma, as a fraction of the look distance.
        :param max_move: the maximum smoothing displacement, in the file's length units.
        :return: the loaded mesh.
        """
        ...

    def save_stl(self, path: str | Path, binary: bool = True, allow_attribute_loss: bool = False):
        """
        Write the mesh to an STL file, which carries geometry and nothing else.

        A mesh carrying any attributes at all is refused rather than silently stripped, unless `allow_attribute_loss`
        is set.

        :param path: the path to the STL file to write.
        :param binary: write the binary encoding rather than ascii.
        :param allow_attribute_loss: accept the loss of every attribute this mesh carries.
        """
        ...

    @staticmethod
    def load_tcmesh(path: str | Path, is_solid: bool = False) -> Mesh3:
        """
        Load a mesh from a tolerance-compressed mesh (.tcmesh) file. The tcmesh format stores vertex
        positions as integers scaled within the bounding box of the point data, using the narrowest
        bit width per axis needed to guarantee a round-trip accuracy at or below the tolerance that
        was specified when the file was written.

        Note that vertices are renumbered when a mesh is written, so the mesh loaded here describes
        the same surface as the one that was saved but does not necessarily use the same vertex
        indices.

        :param path: the path to the .tcmesh file to load.
        :param is_solid: whether distance queries should treat points inside the mesh as being at zero distance
        :return: the mesh loaded from the file.
        """
        ...

    def save_tcmesh(self, path: str | Path, tol: float):
        """
        Write the mesh to a tolerance-compressed mesh (.tcmesh) file. The tolerance controls the
        maximum allowable round-trip position error for any vertex: a smaller tolerance produces a
        more accurate file at the cost of more bytes per vertex, while a larger tolerance allows
        greater compression.

        Vertices and faces are reordered so that the connectivity compresses, which is where most of
        the format's advantage comes from. The saved mesh describes the same surface but does not
        necessarily use the same vertex indices.

        The format stores geometry and nothing else, so a mesh carrying any attributes at all is
        refused with an error naming them, rather than being silently stripped.

        :param path: the path to the .tcmesh file to write.
        :param tol: the maximum acceptable round-trip position error, in model units.
        """
        ...

    def cloned(self) -> Mesh3:
        """
        Will return a copy of the mesh. This is a copy of the data, so modifying the returned mesh will not modify the
        original mesh.

        :return: an independent copy of the mesh.
        """
        ...

    def scale_copy(self, scale: float) -> Mesh3:
        """
        Create a new mesh with all points scaled uniformly about the origin by the given factor. The original mesh is
        not modified.

        Stored point standard deviations are scaled with the geometry. A negative factor mirrors the mesh, which
        reverses the face winding and negates any stored point normals.

        :param scale: the scale factor to apply, which must be finite and non-zero.
        :return: a new mesh with all points scaled
        """
        ...

    def offset_points_copy(self, offset: float) -> Mesh3:
        """
        Create a new mesh with the same structure, but in which the points have been offset by the specified amount
        along their normal directions. The point normals are calculated by `compute_point_normals`.
        :param offset: the amount to offset the points by in their respective normal directions
        :return: a new mesh with the points offset
        :raises ValueError: if any point has no well-defined normal, as described in `compute_point_normals`.
        """

    def transform_in_place(self, iso: Iso3):
        """
        Transforms the vertices of the mesh by an isometry. This will modify the mesh in place.  Any copies made of
        the vertices will no longer match the mesh after this operation.
        :param iso: the isometry to transform the mesh by.
        """
        ...

    def transform_copy(self, iso: Iso3) -> Mesh3:
        """
        Returns a new mesh with all vertices transformed by the given isometry, leaving the
        original unchanged.
        :param iso: the isometry to transform the mesh by.
        :return: a new transformed mesh.
        """
        ...

    def append_in_place(self, other: Mesh3):
        """
        Append another mesh to this mesh. This will add the vertices and triangles from the other mesh to this mesh,
        changing this one and leaving the other one unmodified.

        The `merge_duplicates` and `delete_degenerate` flags will control whether to merge duplicate vertices/triangles
        and delete degenerate triangles when appending the mesh.

        :param other: the mesh to append to this mesh, will not be modified in this operation
        """
        ...

    @property
    def points(self) -> NDArray[float]:
        """
        Will return an immutable view of the points of the mesh as a numpy array of shape (n, 3).
        :return: a numpy array of shape (n, 3) containing the points of the mesh.
        """
        ...

    @property
    def is_solid(self) -> bool:
        """
        Whether distance queries treat the interior of the mesh as solid, in which case a point inside the mesh has a
        distance of zero rather than the distance to the nearest surface.
        """
        ...

    @property
    def point_count(self) -> int:
        """ The number of points in the mesh. """
        ...

    @property
    def face_count(self) -> int:
        """ The number of faces in the mesh. """
        ...

    def __len__(self) -> int:
        """ The number of points in the mesh, matching `point_count`. """
        ...

    def flip_normals_in_place(self):
        """
        Reverse the winding order of every face, turning the surface inside out. Any stored point normals are negated
        to match, since the direction the surface faces has changed. This modifies the mesh in place.
        """
        ...

    @property
    def point_normals(self) -> NDArray[float] | None:
        """
        The stored per-point unit normals, or None if the mesh has none.

        These are whatever was measured or loaded with the mesh, not a computed quantity. Use `compute_point_normals`
        to derive normals from the faces instead.

        :return: a numpy array of shape (n, 3), or None.
        """
        ...

    @property
    def point_colors(self) -> NDArray[numpy.uint8] | None:
        """
        The stored per-point RGB colors, or None if the mesh has none.

        :return: a numpy array of shape (n, 3) with dtype uint8, or None.
        """
        ...

    @property
    def point_stdev(self) -> NDArray[float] | None:
        """
        The stored per-point standard deviations, or None if the mesh has none. These are 1-sigma values in the mesh's
        own length units.

        :return: a numpy array of shape (n,), or None.
        """
        ...

    @property
    def point_flat(self) -> NDArray[float] | None:
        """
        The stored per-point flat coordinates, or None if the mesh has none. Each coordinate is a point's position in
        a flattened 2D chart of the surface, such as the output of `boundary_first_flatten`, expressed in the mesh's
        own length units. These are not texture coordinates.

        :return: a numpy array of shape (n, 2), or None.
        """
        ...

    @property
    def face_colors(self) -> NDArray[numpy.uint8] | None:
        """
        The stored per-face RGB colors, or None if the mesh has none.

        :return: a numpy array of shape (m, 3) with dtype uint8, or None.
        """
        ...

    @property
    def face_labels(self) -> NDArray[numpy.uint32] | None:
        """
        The stored per-face labels, or None if the mesh has none.

        :return: a numpy array of shape (m,) with dtype uint32, or None.
        """
        ...

    def set_point_normals(self, values: NDArray[float] | None = None):
        """
        Set or clear the stored per-point normals. Rows are normalized to unit length, and a row of zero length is
        rejected because it has no direction.

        :param values: a numpy array of shape (n, 3) with one row per point, or None to clear the attribute.
        :raises ValueError: if the array length does not match the point count, or a row has zero length.
        """
        ...

    def set_point_colors(self, values: NDArray[numpy.uint8] | None = None):
        """
        Set or clear the stored per-point RGB colors.

        :param values: a numpy array of shape (n, 3) with dtype uint8, or None to clear the attribute.
        :raises ValueError: if the array length does not match the point count.
        """
        ...

    def set_point_stdev(self, values: NDArray[float] | None = None):
        """
        Set or clear the stored per-point standard deviations.

        :param values: a numpy array of shape (n,), or None to clear the attribute.
        :raises ValueError: if the array length does not match the point count.
        """
        ...

    def set_point_flat(self, values: NDArray[float] | None = None):
        """
        Set or clear the stored per-point flat coordinates, which give each point's position in a flattened 2D chart
        of the surface, such as the output of `boundary_first_flatten`. These are not texture coordinates; they use
        the mesh's own length units laid out in a plane. They remain attached through subsets, appends, scaling
        (where they scale with the geometry), rigid transforms (where they stay fixed), and PLY files.

        Set this after finalizing the mesh because the values are validated against the point count when this method
        is called.

        :param values: a numpy array of shape (n, 2), or None to clear the attribute.
        :raises ValueError: if the array length does not match the point count.
        """
        ...

    def set_face_colors(self, values: NDArray[numpy.uint8] | None = None):
        """
        Set or clear the stored per-face RGB colors.

        :param values: a numpy array of shape (m, 3) with dtype uint8, or None to clear the attribute.
        :raises ValueError: if the array length does not match the face count.
        """
        ...

    def set_face_labels(self, values: NDArray[numpy.uint32] | None = None):
        """
        Set or clear the stored per-face labels.

        :param values: a numpy array of shape (m,) with dtype uint32, or None to clear the attribute.
        :raises ValueError: if the array length does not match the face count.
        """
        ...

    def compute_face_normals(self) -> NDArray[float]:
        """
        Compute the unit normal of every face. The result is cached, so repeated access does not recompute it.

        :return: a numpy array of shape (m, 3) containing one unit normal per face.
        :raises ValueError: if any face is degenerate and so has no well-defined normal.
        """
        ...

    def compute_point_normals(self) -> NDArray[float]:
        """
        Compute a smoothed normal for every point by averaging the normals of the faces which touch it, weighting each
        by the interior angle of that face at that point. Angle weighting is used because it is invariant to how a flat
        region is triangulated, which area weighting is not.

        The result is cached, so repeated access does not recompute it.

        :return: a numpy array of shape (n, 3) containing one unit normal per point.
        :raises ValueError: if any point has no well-defined normal, which happens when it belongs to no face, belongs
            only to degenerate faces, or sits where the weighted contributions cancel exactly.
        """
        ...

    @property
    def faces(self) -> NDArray[numpy.uint32]:
        """
        Will return an immutable view of the triangles of the mesh as a numpy array of shape (m, 3).
        :return: a numpy array of shape (m, 3) containing the triangles of the mesh.
        """
        ...

    def split(self, plane: Plane3, allow_attribute_loss: bool = False) -> Tuple[Mesh3 | None, Mesh3 | None]:
        """
        Split the mesh by a plane. The plane will divide the mesh into two possible parts and return them as two new
        objects.  If the part lies entirely on one side of the plane, the other part will be `None`.

        The cut introduces new points and re-triangulates the faces it crosses, with no mapping back to the original,
        so there is no correct value to carry any attribute forward with. A mesh which carries attributes is refused
        unless `allow_attribute_loss` is set.

        :param plane: the plane to split the mesh by.
        :param allow_attribute_loss: accept the loss of every attribute this mesh carries.

        :return: a tuple of two optional meshes, the first being that on the negative side of the plane, the second
        being that on the positive side of the plane.
        """
        ...

    def measure_deviations(self, points: NDArray[float], mode: engeom.DeviationMode) -> NDArray[float]:
        """
        Calculate the deviation between a set of points and their respective closest points on the mesh surface.
        There are two possible modes of computing the distance, specified by the deviation-mode string (``"point"``
        or ``"plane"``).  The two modes are essentially the same except for how they treat points which are beyond
        the edge of the closest face.

        - ``"point"``: The deviation is calculated as the direct distance from the test point to the closest
        point on the face.

        - ``"plane"``: The deviation is calculated as the distance from the test point to the plane of the
        face on which the closest point lies. This allows for points that are slightly beyond the edge of the closest
        face to have a deviation which would be the same as if the edge of the face extended to beyond the test point.

        In both cases, the deviation will be positive if the point is outside the surface and negative if the point is
        inside the surface.

        This is a means of efficiently calculating the deviation of a large number of points from a mesh surface. For
        a single point, the `measure_point_deviation` method will provide a `Distance3` result, which is more suitable
        for visualization and reporting.

        :param points: a numpy array of shape (n, 3) containing the points to calculate the deviation for.
        :param mode: the mode to calculate the deviation in.
        :return: a numpy array of shape (n, ) containing the deviation for each point.
        """
        ...

    def sample_poisson(self, radius: float, faces: IndexMask | None = None) -> PointCloud3:
        """
        Sample the mesh surface using a Poisson disk sampling algorithm. The returned point cloud is approximately
        evenly distributed across the surface, with each point carrying the normal of the face on which it lies. The
        radius controls the minimum distance between points.

        Internally, the algorithm first resamples each triangle with a dense array of points spaced by at most
        radius/2, then applies Poisson disk sampling to thin them. Because the output is not based on the mesh
        vertices, large triangles are not under-represented and small triangles are not over-represented. The thinning
        is deterministic for a given mesh, so repeated calls produce the same result.

        :param radius: the minimum distance between points, which must be finite and positive.
        :param faces: an optional mask restricting sampling to mesh faces set to true.
        :return: a `PointCloud3` with positions and normals.
        :raises ValueError: if `radius` is not finite and positive or the face mask length does not
        match the mesh's face count.
        """
        ...

    def sample_dense(self, max_spacing: float, faces: IndexMask | None = None) -> PointCloud3:
        """
        Densely sample the mesh so that no point on its surface is farther than `max_spacing` from a sample. A
        barycentric grid covers every triangle, while a triangle whose edges are all shorter than `max_spacing`
        contributes only its centroid. There is no lower bound on the distance between samples, so density varies with
        triangle size; use `sample_poisson` when even spacing matters.

        :param max_spacing: the maximum distance from any point on the surface to a sample, which
        must be finite and positive.
        :param faces: an optional mask restricting sampling to mesh faces set to true.
        :return: a `PointCloud3` with positions and normals.
        :raises ValueError: if `max_spacing` is not finite and positive or the face mask length does
        not match the mesh's face count.
        """
        ...

    def sample_uniform(self, n: int) -> PointCloud3:
        """
        Draw `n` random samples from the mesh surface, with sampling probability proportional to area. This method is
        not deterministic, so repeated calls produce different points.

        :param n: the number of samples to draw.
        :return: a `PointCloud3` with positions and normals.
        """
        ...

    def sample_voxel_surface(self, voxel_size: float, faces: IndexMask | None = None) -> PointCloud3:
        """
        Reduce the surface to one point per occupied cell of a regular voxel grid, placing each point on the surface
        itself rather than at the cell center.

        Each face is rasterized onto the grid with a separating axis test, so a triangle that only clips the corner
        of a cell still occupies it. For each occupied cell, the cell center is projected onto every triangle passing
        through that cell. The nearest projection is kept along with that triangle's normal, with
        ties resolved in favor of the lower face index. The points therefore lie on the mesh to
        within floating-point precision, unlike
        `PointCloud3.reduce_by_voxel`, whose output points are centroids that can sit off the surface.

        Faces with no computable normal are degenerate, have zero area, and are skipped. A cell
        touched by nothing else is simply not occupied. The output is ordered by ascending cell key
        and is deterministic for a given mesh and voxel size.

        Work scales with the number of (face, cell) pairs, so a voxel size far below the mesh
        resolution is expensive without producing more information than the mesh contains.

        :param voxel_size: the edge length of the grid cells, which must be finite and positive.
        :param faces: an optional mask restricting sampling to mesh faces set to true.
        :return: a `PointCloud3` with positions and normals.
        :raises ValueError: if the voxel size is not finite and positive, if the face mask length
        does not match the mesh's face count, or if a vertex is too many cells from the origin for
        the grid to index. Use a larger voxel size or move the mesh nearer the origin to resolve the
        last case.
        """
        ...

    def sample_alignment_points(
            self,
            reference: Mesh3,
            iso: Iso3,
            max_spacing: float,
            max_neighbor_angle: float,
            out_of_plane_ratio: float,
            centroid_ratio: float,
            filter_distances: float | None
    ) -> NDArray[float]:
        """
        This is a very specialized, highly selective sampling method used to identify high quality points for
        the alignment between two meshes. It begins with a Poisson disk sampling of the mesh, and then inspects the
        individual points to evaluate the quality and consistency of their local neighborhood, before projecting their
        local neighborhood onto the reference mesh and looking for the same qualities in the projections.

        This method will return a numpy array of points which are spaced at least `max_spacing` apart, and which lie
        on areas of the mesh of low curvature, away from corners and edges, and which plausibly overlap with a
        correspondingly low-curvature area of the reference mesh away from its corners and edges.

        :param max_spacing: a Poisson disk sampling radius used to start sampling the mesh. This value is also used to
        derive a set of physical limits which will selectively filter different aspects of the sample points.
        :param reference: the reference mesh that the alignment candidates will be sampled against. Assuming these
        points will be used to perform an alignment, this mesh should be the one that is being aligned to.
        :param iso: an isometry to apply to the sampled points before checking against the reference mesh.
        :return: a numpy array of shape (n, 3) containing the sampled points.
        :raises ValueError: if `max_spacing` is not finite and positive.
        """
        ...

    def section_with_plane(
            self,
            plane: Plane3,
            tol: float | None = None,
            faces: IndexMask | None = None,
            frame: Literal["auto", "svd"] = "auto",
            origin: Point3 | None = None,
            x: Vector3 | None = None,
    ) -> PlanarSection:
        """
        Calculate the intersection curves between the mesh and a plane, returning them as a
        `PlanarSection`: the curves themselves as a `CurveGroup3`, together with the `PlanarMap`
        that brings them into the plane's two-dimensional coordinates and maps 2D results back into
        the world.

        A planar section naturally consists of several curves rather than one: a section through a
        part with a hole produces an outer loop and an inner loop. They move together as one rigid
        body, which is what the group represents. The group is a sequence, so `len(...)`, indexing,
        and iteration all work on `section.curves`.

        Closed loops return with their first vertex repeated as the last, since a `Polyline3` has no
        closed flag of its own. That is what lets `PlanarMap.curve_group_to_2d` recover the closure.

        The plane fixes only the z axis of the 2D coordinate system; the remaining arguments choose
        where its origin sits and which way x points:

        - `frame="auto"` (the default) uses the plane's own deterministic frame, whose origin is the
          point of the plane nearest the world origin and whose x axis is the world x axis projected
          into the plane. Use it when the layout does not matter.
        - `frame="svd"` uses the principal axes of the section itself: the origin at its centroid and
          x along its direction of greatest extent, from a length-weighted SVD of the vertices so that
          the result does not depend on tessellation density. The x direction is ill-conditioned for a
          section with no dominant direction, such as a circle.
        - `origin` and `x` together place the origin and x axis where requested. The origin is
          projected onto the plane and `x` into it, so neither needs to lie there already. Both must
          be given, and they cannot be combined with `frame="svd"`.

        :param plane: The plane to intersect the mesh with.
        :param tol: The curve tolerance to use when constructing the intersection curves. See the `Polyline3` class
        initializer for more information on the tolerance parameter.
        :param faces: an optional `IndexMask` over the mesh's faces which limits the section to the selected faces.
        Faces which are not selected are ignored entirely, so a section which crosses the boundary of the selection
        will produce open curves rather than closed loops. If `None` (the default) all faces are considered.
        :param frame: `"auto"` or `"svd"`, as described above.
        :param origin: with `x`, the point that becomes `(0, 0)` in the plane.
        :param x: with `origin`, the direction that becomes the plane's x axis.
        :return: a `PlanarSection` holding the intersection curves and the map into the plane.
        :raises ValueError: if `faces` is not a mask of the mesh's face count, if the plane does
            not intersect the mesh at all (since a `CurveGroup3` cannot be empty), if only one of
            `origin` and `x` is given or they are combined with `frame="svd"`, or if the frame
            cannot be built because `x` is parallel to the plane normal.
        """
        ...

    def transverse_plane(
            self,
            x: float,
            y: float,
            z: float,
            guess: Vector3,
            faces: IndexMask | None = None,
            taper_tilt: float | None = None,
            band: float | None = None,
            max_evaluations: int | None = None,
            tol: float | None = None,
    ) -> TransversePlane:
        """
        Find the plane through a point whose section cuts across the swept feature the point lies on:
        the plane that gives a circle on a cylinder or cone, follows the cutter profile on a groove,
        and makes equal angles with the two faces of a wedge. It is the 3D counterpart of the airfoil
        thickness line drawn normal to the medial axis.

        The criterion is a balance: cut with a trial plane, and every cut face contributes its segment
        length, its tilt out of the plane, and its in-plane outward normal. Sliding the plane along its
        normal moves each segment outward at a rate set by that tilt, and the plane is across the
        feature when those motions have no net sideways translation. On a one-sided taper (one face
        flat, one sloped) this puts the plane normal to the bisector of the two faces, the medial-axis
        direction, which is intended.

        Only the connected run of the section nearest the point takes part, so other features the
        plane happens to cut (the far side of a pipe elbow) do not influence the result. The balance
        is evaluated over a thin band of surface around the plane rather than the section curve
        itself, which keeps the solve smooth on a rough scanned mesh.

        The solve converges to the nearest balanced plane, and a sweep has more than one (a plane
        containing a cylinder's axis is also balanced), so the guess must be closer to the across plane
        than to any other, and the plane it defines must still go across the feature: on a cylinder
        anything within 45 degrees of the axis converges, but a plane more than ``90 - a`` degrees
        from the axis of a cone of half-angle ``a`` no longer cuts a closed section.

        :param x: the x coordinate of the point the plane passes through, on the surface or inside the
        feature (on a pipe's axis, say).
        :param y: the y coordinate of the point.
        :param z: the z coordinate of the point.
        :param guess: an initial direction for the plane normal, roughly along the sweep. Need not be
        a unit vector.
        :param faces: an optional `IndexMask` over the mesh's faces limiting the cut to the feature.
        Use it to isolate a groove from the part around it.
        :param taper_tilt: the face tilt out of the plane, in radians, beyond which a face's weight is
        tapered to zero at a right angle. Defaults to 70 degrees. Must lie strictly between zero and
        a right angle.
        :param band: the half-width of the surface band over which the balance is evaluated, in the
        mesh's units. Defaults to a hundredth of the section's length at the guess.
        :param max_evaluations: the maximum number of band evaluations before the solve gives up.
        Defaults to 100.
        :param tol: the change in the plane normal, in radians, below which the solve is considered
        converged. Defaults to ``1e-9``.
        :return: a `TransversePlane` with the plane and the solve's diagnostics.
        :raises ValueError: if the options are invalid, if the plane through the guess misses the
        selected faces, if the section's outward normals do not span the plane (a single flat face),
        if the solve does not converge, or if the residual at the solution is insensitive to some tilt
        of the plane.
        """
        ...

    def face_select(self, start: Literal["none", "all"] | IndexMask | None = None) -> FaceFilterHandle:
        """
        Start a filter operation on the faces of the mesh. This returns a filter handle which can be used to add or
        remove faces from the selection while holding an immutable reference to the mesh.

        :param start: the initial selection. Either the token ``"none"`` (the default) or ``"all"``, or an
            `IndexMask` over the mesh's faces to start from an arbitrary selection.
        :return: a filter object for the triangles of the mesh.
        :raises ValueError: if `start` is neither a recognized token nor a mask of the mesh's face count.
        """
        ...

    def separate_patches(self) -> List[Mesh3]:
        """
        Separate the mesh into connected patches. This will return a list of new mesh objects, each containing one
        connected patch of the original mesh. These objects will be clones of the original mesh, so modifying them will
        have no effect on the original mesh.
        :return: a list of new mesh objects containing the connected patches.
        """

    def extract_subset_faces_from_indices(self, indices: List[int]) -> Mesh3:
        """
        Create a new mesh from a list of face indices. This will build a new mesh object containing only the faces
        (and the points they reference) identified by the given list of indices. Every attribute is carried through.

        The selection is treated as a set, so the faces of the result are in ascending index order regardless of the
        order the indices were given in, and a repeated index selects its face once rather than duplicating it.

        :param indices: the face indices to include in the new mesh
        :return: a new mesh object containing only the specified faces
        """
        ...

    def compute_face_areas(self) -> NDArray[float]:
        """
        Compute the area of every face.

        :return: a numpy array of shape (m,).
        """
        ...

    def compute_face_centers(self) -> NDArray[float]:
        """
        Compute the centroid of every face, which is the mean of its three points.

        :return: a numpy array of shape (m, 3).
        """
        ...

    def face_mask(self, value: bool = False) -> IndexMask:
        """
        Create a mask over the mesh's faces, with every face set to the same initial value.

        :param value: the initial value for every face.
        :return: a mask whose length is the mesh's face count.
        """
        ...

    def point_mask(self, value: bool = False) -> IndexMask:
        """
        Create a mask over the mesh's points, with every point set to the same initial value.

        :param value: the initial value for every point.
        :return: a mask whose length is the mesh's point count.
        """
        ...

    def extract_subset_faces(self, mask: IndexMask) -> Mesh3:
        """
        Create a new mesh from the faces selected by a mask. Points which no surviving face references are dropped and
        the remaining ones are renumbered. Every attribute is carried through.

        :param mask: a mask over the mesh's faces, which must have the same length as the mesh's face count.
        :return: a new mesh containing only the selected faces.
        :raises ValueError: if the mask length does not match the face count, or if the selection is empty, since a
            mesh needs at least one face.
        """
        ...

    def compute_unique_point_mask(self, face_mask: IndexMask) -> IndexMask:
        """
        Compute the mask of points which are referenced by at least one of the faces selected by `face_mask`.

        :param face_mask: a mask over the mesh's faces.
        :return: a mask whose length is the mesh's point count.
        :raises ValueError: if the mask length does not match the face count.
        """
        ...

    def compute_patch_labels(self, mask: IndexMask | None = None) -> NDArray[numpy.uint32]:
        """
        Partition the faces into connected patches, labeling each face with the patch it belongs to.

        Two faces belong to the same patch when a path of shared *edges* connects them. Faces which touch only at a
        single vertex are therefore in different patches, which is the useful definition when discarding junk from
        scan data. Patches are numbered in order of their lowest-indexed face, so the result is deterministic.

        Faces excluded by `mask` are labeled ``2**32 - 1`` rather than being assigned to a patch.

        The label array costs four bytes per face no matter how many patches the mesh splits into, unlike a list of
        one mask per patch. Group with `numpy`, for example ``numpy.bincount(labels[labels != 2**32 - 1])`` for the
        face count of each patch, or ``labels == i`` for a boolean selection of patch `i`.

        :param mask: an optional face mask limiting which faces are considered. If None, every face participates.
        :return: an array of length `face_count` holding the patch index of each face.
        :raises ValueError: if the mask length does not match the face count.
        """
        ...

    def patch_mask(self, filter: PatchFilter) -> IndexMask:
        """
        Build a face mask selecting the connected patches which pass a filter.

        Use this rather than `remove_small_patches` when you want to see what would be discarded, or to combine the
        selection with other criteria before extracting.

        :param filter: which patches are worth keeping.
        :return: a mask over the mesh's faces.
        """
        ...

    def remove_small_patches(self, filter: PatchFilter) -> Mesh3:
        """
        Discard the connected patches which fail a filter, returning what is left.

        This is the tool for cleaning flying patches and speckle out of scan data. Every attribute survives, because
        dropping whole faces keeps an index mapping back to the original.

        If no patch fails the filter the mesh is returned unchanged, rather than rebuilt, so a filter which finds
        nothing to do is cheap.

        :param filter: which patches are worth keeping.
        :return: a new mesh containing only the surviving patches.
        :raises ValueError: if the filter would discard every face, since a mesh needs at least one face.
        """
        ...

    def find_points_in_tol(
            self,
            points: NDArray[float],
            max_dist: float,
            max_angle: float,
            transform: Iso3 | None = None
    ) -> IndexMask:
        """
        Find which of the given points project onto the mesh within the given distance and angle tolerances.

        The returned mask is indexed by the given `points` array, not by the mesh's own points or faces, so it has the
        same length as `points`.

        :param points: a numpy array of shape (n, 3) of the points to test.
        :param max_dist: the maximum distance from the mesh surface for a point to be included.
        :param max_angle: the maximum angle, in radians, between the point's projection direction and the surface
            normal for a point to be included.
        :param transform: an optional isometry applied to the mesh before the test.
        :return: a mask whose length is the number of points given.
        """
        ...

    def measure_point_deviation(self, x: float, y: float, z: float,
                                dist_mode: engeom.DeviationMode) -> metrology.Distance3:
        """
        Compute the deviation of a point from this mesh's surface and return it as a measurement object.

        The deviation is the distance from the point to its closest projection onto the mesh using the specified
        distance mode.  The direction of the measurement is the direction between the point and the projection,
        flipped so that it points in the same direction as the mesh surface normal.

        If the distance is less than a very small floating point epsilon, the direction will be taken directly from the
        mesh surface normal.

        The first point `.a` of the measurement is the point on the mesh, and the second point `.b` is the test point
        that was given as an argument.

        There are two possible modes of computing the distance, specified by the deviation-mode string (``"point"``
        or ``"plane"``).  The two modes are essentially the same except for how they treat points which are beyond
        the edge of the closest face.

        - ``"point"``: The deviation is calculated as the direct distance from the test point to the closest
        point on the face.

        - ``"plane"``: The deviation is calculated as the distance from the test point to the plane of the
        face on which the closest point lies. This allows for points that are slightly beyond the edge of the closest
        face to have a deviation which would be the same as if the edge of the face extended to beyond the test point.

        In both cases, the deviation will be positive if the point is outside the surface and negative if the point is
        inside the surface.

        This method is appropriate for measuring the deviation at a few points of interest, returning a rich object
        that contains features to aid in visualization or analysis.  For bulk measurement of large numbers of points,
        use the `deviation` method instead.

        :param x: the x component of the point to measure
        :param y: the y component of the point to measure
        :param z: the z component of the point to measure
        :param dist_mode: the deviation mode to use
        :return: a `Distance3` object containing the deviation measurement
        """

    def boundary_first_flatten(self) -> NDArray[float]:
        """
        This method will perform a conformal mapping of the mesh to the XY plane using the boundary-first flattening
        algorithm developed by Crane et al.  This mapping attempts to preserve angles from the original mesh to the
        flattened mesh, and is useful for measurements that only make sense in a flat domain and for transformation
        to an image/raster space for analysis. Store the result on the mesh with `set_point_flat` so that it travels
        with the mesh's other attributes.

        There are a number of limitations to this method based on the implementation:

        * There can be no non-manifold edges in the mesh.  Non-manifold edges are edges that have more than two faces
          connected to them. If there are non-manifold edges, the method will raise an exception.

        * There must be a single patch (sets of faces connected by common edges) in the mesh. If there are multiple
          patches, the method will raise an exception.

        * There can be only one boundary loop in the mesh, meaning that there can be no holes. If there are holes, the
          method will raise an exception.

        The method will return a numpy array of shape (n, 2) containing the flattened vertices of the mesh in the XY
        plane. There is no specific orientation or position guarantee to the output vertices, so they may need to be
        transformed, scaled, and/or rotated to fit a specific application.

        The 2D vertices in the output will be in the exact same order as those in the mesh and will have a 1:1
        correspondence by index, meaning that the `faces` array from the mesh also describes the triangles in the
        flattened output.

        :return: a numpy array of shape (n, 2) containing the flattened vertices of the mesh.
        """

    def surface_closest_to(self, x: float, y: float, z: float) -> SurfacePoint3:
        """
        Find the closest point on the surface of the mesh to a given point in space, returning the point and normal
        in the form of a `SurfacePoint3` object.
        :param x: the x coordinate of the point to find the closest point to
        :param y: the y coordinate of the point to find the closest point to
        :param z: the z coordinate of the point to find the closest point to
        :return: a `SurfacePoint3` object containing the closest point and normal
        """
        ...

    def barycentric_closest_to(self, x: float, y: float, z: float) -> Tuple[int, List[float]]:
        """
        Find the closest point on the surface of the mesh to a given point in space, returning the triangle index and
        the barycentric coordinates of the closest point within that triangle.
        :param x: the x coordinate of the point to find the closest point to
        :param y: the y coordinate of the point to find the closest point to
        :param z: the z coordinate of the point to find the closest point to
        :return: a tuple containing the triangle index and a list of three barycentric coordinates
        """
        ...

    def point_closest_to(self, x: float, y: float, z: float) -> Point3:
        """
        Find the closest point on the surface of the mesh to a given point in space, returning the point
        :param x: the x coordinate of the point to find the closest point to
        :param y: the y coordinate of the point to find the closest point to
        :param z: the z coordinate of the point to find the closest point to
        :return: a `Point3` object containing the closest point and normal
        """
        ...

    def distance_closest_to(self, x: float, y: float, z: float) -> float:
        """
        Find the distance from a point in space to the closest point on the mesh surface.

        If the mesh is solid, a point inside it has a distance of zero. Otherwise the distance is to the nearest
        surface regardless of which side the point is on, and is never negative. For a signed value, use
        `measure_deviations` or `measure_point_deviation`.

        :param x: the x coordinate of the point.
        :param y: the y coordinate of the point.
        :param z: the z coordinate of the point.
        :return: the distance to the closest point on the mesh.
        """
        ...

    def face_closest_to(self, x: float, y: float, z: float) -> int:
        """
        Find the index of the face carrying the closest point on the mesh surface to a given point in space.

        :param x: the x coordinate of the point.
        :param y: the y coordinate of the point.
        :param z: the z coordinate of the point.
        :return: the index of the closest face.
        """
        ...

    def compute_visual_outline(
            self,
            facing: Vector3,
            max_edge_length: float,
            corner_angle: float | None = None
    ) -> Tuple[NDArray[float], NDArray[numpy.uint8]]:
        """
        Capture the edges of a visual outline of the mesh, used to draw a line diagram of the mesh in a 2D space. The
        returned results will consist of two numpy arrays.  The first will be a floating point array of shape (N, 6)
        where N is the number of edges in the outline. The first three columns will be the start point of the edge, and
        the last three columns will be the end point of the edge. The second array will be a numpy array of shape (N,)
        containing a 0 or 1 for each edge at the associated index. A 0 indicates that the edge is unobstructed in the
        view direction, while a 1 indicates that the edge is obstructed by the mesh.

        :param facing: A vector with the direction to look at the mesh
        :param max_edge_length: The maximum length of an edge to be included in the outline. Edges longer than this
        will be broken up into smaller edges.
        :param corner_angle: The minimum angle between two adjacent faces for the common edge to be considered a corner
        and included in the outline. If None, the default value is 45 degrees.
        :return: a tuple of two numpy arrays. The first array is the outline edges, and the second array is a mask
        indicating whether the edge is obstructed or not.
        """
        ...

    def convex_hull(self, allow_attribute_loss: bool = False) -> Mesh3:
        """
        Calculate the convex hull of the mesh. The convex hull is the smallest convex shape that contains all the
        points of the mesh. This will return a new mesh object containing the points and faces of the convex hull.
        This method will not modify the original mesh.

        The hull is new topology with no mapping back to the original, so there is no correct value to carry any
        attribute forward with. A mesh which carries attributes is refused unless `allow_attribute_loss` is set.

        :param allow_attribute_loss: accept the loss of every attribute this mesh carries.
        :return: a new mesh object containing the convex hull of the original mesh.
        """
        ...

    def patch_boundaries(self) -> List[Polyline3]:
        """
        Extract the boundary loops of the mesh's surface patches, each returned as a closed
        ``Polyline3``.
        :return: a list of ``Polyline3`` objects, one per patch boundary loop.
        :raises ValueError: if the patch boundaries cannot be computed or converted to curves.
        """
        ...

    def boundary_curves(self) -> List[Polyline3]:
        """
        Extract the boundary curves of the mesh. This will return a list of `Polyline3` objects representing the
        boundaries of the mesh. The curves will be ordered in a way that they can be used to reconstruct the boundary
        of the mesh.

        :return: a list of `Polyline3` objects representing the boundary curves of the mesh.
        """
        ...

    @staticmethod
    def create_box(length: float, width: float, height: float, is_solid: bool = True) -> Mesh3:
        """
        Creates a box with the center at the origin and the specified length, width, and height

        :param length: the size of the box along the X-axis
        :param width: the size of the box along the Y-axis
        :param height: the size of the box along the Z-axis
        :param is_solid: whether distance queries should treat the interior as solid
        :return: a new `Mesh3` object representing the box
        """
        ...

    @staticmethod
    def create_cylinder(radius: float, height: float, tol: float) -> Mesh3:
        """
        Creates a closed cylinder with the given radius and height, centered at the origin and oriented along the
        Z-axis. The wall vertices lie on the true cylinder, so the flat chords between them sag inward by at most
        `tol`.

        :param radius: the radius of the cylinder, which must be positive and finite
        :param height: the size of the cylinder along the Z-axis
        :param tol: the maximum chordal deviation of the wall, which must be positive and finite. The circumference
        never gets fewer than 8 segments, no matter how loose this is.
        :return: a new `Mesh3` object representing the cylinder
        """
        ...

    @staticmethod
    def create_sphere(radius: float, tol: float) -> Mesh3:
        """
        Creates a closed sphere with the given radius, centered at the origin. This is a UV sphere whose poles lie at
        Z=+radius and Z=-radius, with the equator lying in the XY plane. Every vertex lies on the true sphere, so the
        facets sag inward by at most `tol`.

        :param radius: the radius of the sphere, which must be positive and finite
        :param tol: the maximum deviation of a facet from the true sphere, which must be positive and finite. No
        matter how loose this is, a full turn around the equator never gets fewer than 8 segments and a pole-to-pole
        sweep never gets fewer than 4.
        :return: a new `Mesh3` object representing the sphere
        """
        ...

    @staticmethod
    def create_cone(radius: float, height: float, tol: float) -> Mesh3:
        """
        Creates a closed cone with the given radius and height, centered at the origin. The apex lies at Z=height/2,
        and the base lies at Z=-height/2. The lateral surface is ruled, so only the base circle carries curvature;
        `tol` is the chordal deviation of that circle.

        !!! note
            Before version 0.4.2 the radius and height arguments were swapped on the way into the library, and the
            height was consumed as a half-height. A cone built with `radius=2, height=10` came out with a radius of
            10 and a total height of 4.

        :param radius: the radius of the base of the cone, which must be positive and finite
        :param height: the size of the cone along the Z-axis
        :param tol: the maximum chordal deviation of the base circle, which must be positive and finite. The base
        never gets fewer than 8 segments, no matter how loose this is.
        :return: a new `Mesh3` object representing the cone
        """
        ...

    @staticmethod
    def create_circle(radius: float, tol: float) -> Mesh3:
        """
        Creates a flat, filled circle mesh lying in the XY plane, centered at the origin, with the normal pointing
        along +Z. The mesh is a triangle fan from the center to evenly spaced perimeter vertices, which lie on the
        true circle so the chords sag inward by at most `tol`.

        :param radius: the radius of the circle, which must be positive and finite
        :param tol: the maximum allowed chordal deviation of the perimeter, which must be positive and finite. A
            full circle never gets fewer than 8 segments, no matter how loose this is.
        :return: a new `Mesh3` object representing the circle
        """
        ...

    @staticmethod
    def create_capsule(p0: Point3, p1: Point3, radius: float, tol: float) -> Mesh3:
        """
        Creates a capsule with the specified radius between two points. The capsule is centered between the points and
        oriented along the line connecting them. The points are the centers of the caps, so the capsule extends by
        `radius` beyond each of them. Every vertex lies on the true surface, so the facets sag inward by at most `tol`.

        :param p0: the first point of the capsule
        :param p1: the second point of the capsule
        :param radius: the radius of the capsule, which must be positive and finite
        :param tol: the maximum deviation of a facet from the true surface, which must be positive and finite. No
        matter how loose this is, a full turn around the tube never gets fewer than 8 segments and each cap never gets
        fewer than 2 rows.
        :return: a new `Mesh3` object representing the capsule
        """
        ...

    @staticmethod
    def create_cylinder_between(p0: Point3, p1: Point3, radius: float, tol: float) -> Mesh3:
        """
        Creates a cylinder between two points with a specified radius. The cylinder is centered between the two
        points and oriented along the line connecting them.

        :param p0: the first point of the cylinder
        :param p1: the second point of the cylinder
        :param radius: the radius of the cylinder, which must be positive and finite
        :param tol: the maximum chordal deviation of the wall, which must be positive and finite. The circumference
        never gets fewer than 8 segments, no matter how loose this is.
        :return: a new `Mesh3` object representing the cylinder
        """
        ...

    @staticmethod
    def create_rect_beam_between(p0: Point3, p1: Point3, width: float, height: float,
                                 up: Vector3 | None = None) -> Mesh3:
        """
        Create a rectangular cross-sectioned prism between two points with a specified width and height. The prism will
        be centered between the two points and oriented along the line connecting them. The up vector's projection onto
        the line connecting the two end points will determine the direction of the height of the prism. If None, the
        height will be aligned with the projection of the Z-axis.

        If the up vector is parallel to the line connecting the two points, an error will be thrown.

        :param p0: the first point of the prism
        :param p1: the second point of the prism
        :param width: the width of the prism
        :param height: the height of the prism
        :param up: the up vector to use for the height direction. If None, the Z-axis will be used
        :return: a new `Mesh3` object representing the prism
        """
        ...

    @staticmethod
    def stanford_bunny_res4() -> Mesh3:
        """
        Returns a low-resolution version of the Stanford Bunny mesh with 453 vertices and 948 faces
        that has been embedded into the binary. The mesh structure is the same as the original
        `bun_zipper_res4.ply` but it has been quantized to 16 bits per axis and so some precision has
        been lost in the vertex coordinates. The vertex order is not the same as the original's.

        The mesh dimensions are in meters, and the maximum vertex deviation from the original is
        0.00000189 meters.

        :return: a new `Mesh3` object representing the Stanford Bunny
        """
        ...

    @staticmethod
    def stanford_bunny_res3() -> Mesh3:
        """
        Returns a medium-resolution version of the Stanford Bunny mesh with 1889 vertices and 3851 faces
        that has been embedded into the binary. The mesh structure is the same as the original
        `bun_zipper_res3.ply` but it has been quantized to 16 bits per axis and so some precision has
        been lost in the vertex coordinates. The vertex order is not the same as the original's.

        The mesh dimensions are in meters, and the maximum vertex deviation from the original is
        0.00000189 meters.

        :return: a new `Mesh3` object representing the Stanford Bunny
        """
        ...

    @staticmethod
    def stanford_bunny_res2() -> Mesh3:
        """
        Returns a higher-resolution version of the Stanford Bunny mesh with 8171 vertices and 16301 faces
        that has been embedded into the binary. The mesh structure is the same as the original
        `bun_zipper_res2.ply` but it has been quantized to 16 bits per axis and so some precision has
        been lost in the vertex coordinates. The vertex order is not the same as the original's.

        The mesh dimensions are in meters, and the maximum vertex deviation from the original is
        0.00000189 meters.

        :return: a new `Mesh3` object representing the Stanford Bunny
        """
        ...


class PatchFilter:
    """
    Which connected patches of a mesh are worth keeping.

    Every criterion is optional and they combine as an intersection: a patch survives only if it passes all of the ones
    which are set. A filter with nothing set keeps everything.

    The three threshold criteria measure genuinely different things and scan data usually wants more than one.
    `min_faces` is cheap but tracks tessellation density rather than physical size, so it will keep a dense speckle and
    discard a coarsely tessellated real feature. `min_area` is the honest measure of how much surface a patch
    represents. `min_aabb_diagonal` catches the patch which covers almost no area but spans a long distance, such as the
    sliver a bad scan line drags out. Prefer the two physical measures when the tessellation density is not uniform.
    """

    def __init__(
            self,
            *,
            min_faces: int | None = None,
            min_area: float | None = None,
            min_aabb_diagonal: float | None = None,
            min_area_fraction: float | None = None,
            keep_largest_n: int | None = None,
    ):
        """
        Create a patch filter. All arguments are keyword-only and optional.

        :param min_faces: discard a patch with fewer than this many faces.
        :param min_area: discard a patch whose summed face area is below this, in the mesh's own units.
        :param min_aabb_diagonal: discard a patch whose bounding box diagonal is below this, in the mesh's own units.
            This is the criterion to reach for when the absolute size of the junk is known but its tessellation is not,
            which is the usual situation with a flying patch.
        :param min_area_fraction: discard a patch whose area is below this fraction of the largest patch's area. Needs
            no knowledge of the part's size or units, which makes it the right default when the same filter runs across
            parts of different scales.
        :param keep_largest_n: keep only this many of the largest patches by area. Ranked by area rather than face
            count, so a coarsely tessellated body still outranks a finely tessellated speck.
        """
        ...

    @staticmethod
    def keep_largest() -> PatchFilter:
        """
        Create a filter which keeps only the single largest patch by area and discards everything else.

        :return: the new filter.
        """
        ...

    @property
    def min_faces(self) -> int | None: ...

    @property
    def min_area(self) -> float | None: ...

    @property
    def min_aabb_diagonal(self) -> float | None: ...

    @property
    def min_area_fraction(self) -> float | None: ...

    @property
    def keep_largest_n(self) -> int | None: ...


class FaceFilterHandle:
    """
    A class that acts as a handle to a filtering (selection/deselection) operation of faces on a mesh.

    A filtering operation is started using the `face_select` method on a `Mesh3` object, and
    then further filtering operations can be done on the handle to select or deselect faces based on various criteria.

    Once finished, the handle can be finalized into a list of the final indices of the triangles that passed the filter,
    or used to directly create a new mesh containing only the filtered triangles.
    """

    def above_plane(self, plane: Plane3, all_vertices: bool, mode: engeom.SelectOp) -> FaceFilterHandle:
        """
        Select faces by their position relative to a plane, testing each face's vertices against the plane's positive
        half-space.

        :param plane: the plane to test against.
        :param all_vertices: if True, all three vertices must lie above the plane; if False, one is enough.
        :param mode: whether to add the matching faces, remove them, or keep only them.
        :return: the same handle, to allow chaining.
        """
        ...

    def vertices_near_point(
            self,
            x: float,
            y: float,
            z: float,
            max_dist: float,
            all_vertices: bool,
            mode: engeom.SelectOp
    ) -> FaceFilterHandle:
        """
        Select faces by the distance of their vertices from a test point.

        :param x: the x coordinate of the test point.
        :param y: the y coordinate of the test point.
        :param z: the z coordinate of the test point.
        :param max_dist: the maximum allowable distance between the point and a vertex.
        :param all_vertices: if True, all three vertices must be within the distance; if False, one is enough.
        :param mode: whether to add the matching faces, remove them, or keep only them.
        :return: the same handle, to allow chaining.
        """
        ...

    def expand(self, mode: engeom.SelectOp, exclude: IndexMask | None = None) -> FaceFilterHandle:
        """
        Grow or shrink the selection by one row of faces along its border, where a face is a neighbor if it shares a
        vertex with a selected face. With `"add"` this dilates the selection, with `"remove"` it erodes it, and with
        `"keep"` it does nothing.

        :param mode: whether to dilate (`"add"`) or erode (`"remove"`) the selection.
        :param exclude: an optional face mask marking a region the expansion may not enter, or which may not erode.
        :return: the same handle, to allow chaining.
        :raises ValueError: if the exclude mask length does not match the mesh's face count.
        """
        ...

    def expand_n(self, n: int, mode: engeom.SelectOp, exclude: IndexMask | None = None) -> FaceFilterHandle:
        """
        Apply `expand` `n` times in a row.

        :param n: the number of times to expand.
        :param mode: whether to dilate (`"add"`) or erode (`"remove"`) the selection.
        :param exclude: an optional face mask marking a region the expansion may not enter, or which may not erode.
        :return: the same handle, to allow chaining.
        :raises ValueError: if the exclude mask length does not match the mesh's face count.
        """
        ...

    def faces_overlap(
            self,
            other: Mesh3,
            angle_tol: float,
            distance_tol: float,
            mode: engeom.SelectOp
    ) -> FaceFilterHandle:
        """
        Select faces which lie on top of the other mesh, meaning their vertices all project onto it within the
        distance tolerance and their normal agrees with the other surface's normal there.

        :param other: the mesh to test against.
        :param angle_tol: the maximum angle, in radians, between the face normal and the direction to its projection.
        :param distance_tol: the maximum distance a vertex may be from the other mesh.
        :param mode: whether to add the matching faces, remove them, or keep only them.
        :return: the same handle, to allow chaining.
        """
        ...

    def by_mask(self, mask: IndexMask, mode: engeom.SelectOp) -> FaceFilterHandle:
        """
        Modify the selection directly with a face mask.

        :param mask: a mask over the mesh's faces, which must have the same length as the mesh's face count.
        :param mode: whether to add the masked faces to the selection, remove them from it, or keep only the faces
            which are in both the current selection and the mask.
        :return: the same handle, to allow chaining.
        :raises ValueError: if the mask length does not match the mesh's face count.
        """
        ...

    def collect_indices(self) -> List[int]:
        """
        Finalize the handle by collecting the final indices of the triangles that passed the filter.
        :return: a list of the final indices of the triangles that passed the filter.
        """
        ...

    def to_mask(self) -> IndexMask:
        """
        Return the current selection as a mask over the mesh's faces.

        Unlike the Rust `take_mask`, this does not consume the handle, which stays usable afterwards.

        :return: a mask whose length is the mesh's face count.
        """
        ...

    def to_mesh(self) -> Mesh3:
        """
        Create a new mesh from the filtered faces. This will build a new mesh object containing only the faces (and
        the points they reference) that are still retained in the filter. Every attribute is carried through.

        Raises if the selection is empty, since a mesh needs at least one face.

        :return: a new mesh object containing only the filtered faces.
        """
        ...

    def facing(self, x: float, y: float, z: float, angle: float, mode: engeom.SelectOp) -> FaceFilterHandle:
        """
        Add, remove, or keep only the faces whose normals are facing a given direction within a certain angle tolerance.

        This method will alter the filter handle object in place and return `self` to allow for the use of a fluent-like
        interface if desired.

        :param x: the x component of the direction to check against
        :param y: the y component of the direction to check against
        :param z: the z component of the direction to check against
        :param angle: the maximum angle in radians between the face normal and the filter direction
        :param mode: the operation to perform on the faces, one of ``"add"``, ``"remove"``, or ``"keep"``
        :return: the altered filter handle object
        """
        ...

    def keep_patches(self, filter: PatchFilter, mode: engeom.SelectOp) -> FaceFilterHandle:
        """
        Add, remove, or keep only the faces belonging to connected patches which pass a filter.

        Patch structure is computed among the faces this operation would consider, not the whole mesh, which is what
        makes the filter chain compose. Under ``"keep"`` and ``"remove"`` that is the current selection, so a preceding
        step which carves the mesh up decides what counts as connected here; under ``"add"`` it is everything not
        currently selected.

        This method will alter the filter handle object in place and return `self` to allow for the use of a fluent-like
        interface if desired.

        :param filter: which patches are worth keeping
        :param mode: the operation to perform on the faces, one of ``"add"``, ``"remove"``, or ``"keep"``
        :return: the altered filter handle object
        """
        ...

    def near_mesh(
            self,
            other: Mesh3,
            all_points: bool,
            distance_tol: float,
            mode: engeom.SelectOp,
            planar_tol: float | None = None,
            angle_tol: float | None = None,
    ) -> FaceFilterHandle:
        """
        Add, remove, or keep only the faces that are within a certain distance of their closest projection onto another
        mesh. The distance can require that all three vertices of the triangle are within the tolerance, or just one.

        There are two additional optional tolerances that can be applied.

        1. A planar tolerance, which checks the distance of the vertex projected onto the plane of the reference mesh
           triangle and looks at how far it is from the projection point. This is useful to filter out triangles
           that go past the edge of the reference mesh.

        2. An angle tolerance, which checks the angle between the normal of the current triangle and the normal of the
           reference triangle. This is useful to filter out triangles that are not facing the same direction as the
           reference mesh.

        :param other: the mesh to use as a reference
        :param all_points: if True, all points of the triangle must be within the tolerance, if False, only one point
        :param distance_tol: the maximum distance between the triangle and its projection onto the reference mesh
        :param mode: the operation to perform on the faces, one of ``"add"``, ``"remove"``, or ``"keep"``
        :param planar_tol: the maximum in-plane distance between the triangle and its projection onto the reference mesh
        :param angle_tol: the maximum angle between the normals of the triangle and the reference mesh
        """
        ...


class MeshCollisionSet:
    """
    A class holding a set of meshes for collision detection. This class is used to perform collision detection between
    a set of moving and stationary meshes in 3D space.
    """

    def __init__(self):
        """
        Creates an empty collision set.
        """
        ...

    def add_stationary(self, mesh: Mesh3) -> int:
        """
        Add a stationary mesh to the collision set. This mesh will be used as a reference for collision detection.
        :param mesh: the mesh to add to the collision set.
        :return: the ID of the mesh in the collision set.
        """
        ...

    def add_moving(self, mesh: Mesh3) -> int:
        """
        Add a moving mesh to the collision set. This mesh will be used to check for collisions against the stationary
        meshes in the set.
        :param mesh: the mesh to add to the collision set.
        :return: the ID of the mesh in the collision set.
        """
        ...

    def add_exception(self, id1: int, id2: int):
        """
        Add an exception to the collision set. This will prevent the two meshes from being checked for collisions.
        :param id1: the ID of the first mesh.
        :param id2: the ID of the second mesh.
        """
        ...

    def check_all(self, transforms: List[Tuple[int, Iso3]], stop_at_first: bool) -> List[Tuple[int, int]]:
        """
        Check all moving meshes against all stationary meshes for collisions. This will return a list of tuples
        containing the IDs of the two meshes that are colliding.
        :return: a list of tuples containing the IDs of the colliding meshes.
        """
        ...


class CurveStation3:
    """
    A class representing a station along a curve in 3D space. The station is represented by a point on the curve, a
    tangent (direction) vector, and a length along the curve.

    These are created as the result of position finding operations on `Polyline3` objects.
    """

    @property
    def point(self) -> Point3:
        """
        Get the point in 3D world space where the station is located.
        :return: the point in 3D world space
        """
        ...

    @property
    def direction(self) -> Vector3:
        """
        Get the direction vector of the curve at the location of the station. This is the tangent vector of the curve,
        and is typically the direction from the previous vertex to the next vertex.
        :return: the direction vector of the curve at the station.
        """
        ...

    @property
    def direction_point(self) -> SurfacePoint3:
        """
        A `SurfacePoint3` object representing the point on the curve and the curve's tangent/direction vector.
        """
        ...

    @property
    def index(self) -> int:
        """
        Get the index of the previous vertex on the curve, at or before the station.
        :return: the index of the previous vertex on the curve.
        """
        ...

    @property
    def fraction(self) -> float:
        """
        Get the fractional position of the station between the previous vertex and the next vertex
        on the curve, in the range [0, 1].
        :return: the fraction between the previous and next vertex.
        """
        ...

    @property
    def length_along(self) -> float:
        """
        Get the length along the curve to the station, starting at the first vertex of the curve.
        :return: the length along the curve to the station.
        """
        ...


class Polyline3:
    """
    A class representing a polyline in 3D space. The curve is represented by a set of vertices and the lien segments
    between them (also known as a polyline).

    !!! note
        Because this curve is a simplicial 1-complex in 3D space it cannot divide space the way a `Polyline2` can in 2D
        space. As a result, it lacks the concept of left/right or inside/outside, and so does not have all the same
        features that exist in the 2D curve class.
    """

    def __init__(self, vertices: NDArray[float], tol: float = 1.0e-6):
        """
        Create a curve from a set of vertices. The vertices should be a numpy array of shape (n, 3).

        :param vertices: a numpy array of shape (n, 3) containing the vertices of the curve.
        :param tol: the inherent tolerance of the curve; points closer than this distance will be considered the same.
        """
        ...

    def clone(self) -> Polyline3:
        """
        Will return a copy of the curve. This is a copy of the data, so modifying the returned curve will not modify
        the original curve.

        :return: a copy of the curve.
        """
        ...

    @property
    def length(self) -> float:
        """
        The total length of the curve in the units of its vertices.

        :return: the length of the curve.
        """
        ...

    @property
    def points(self) -> NDArray[float]:
        """
        Will return an immutable view of the vertices of the mesh as a numpy array of shape (n, 3).
        :return: a numpy array of shape (n, 3) containing the vertices of the mesh.
        """
        ...

    def at_length(self, length: float) -> CurveStation3:
        """
        Return a station along the curve at the given length. The length is measured from the start of the curve to the
        station. If the length is greater than the length of the curve or less than 0, an error will be raised.

        :param length: the length along the curve to return the station at.
        :return: a `CurveStation3` object representing the station along the curve.
        """
        ...

    def at_fraction(self, fraction: float) -> CurveStation3:
        """
        Return a station along the curve at the given fraction of the length of the curve. If the fraction is greater
        than 1 or less than 0, an error will be raised.

        :param fraction: the fraction of the length of the curve to return the station at.
        :return: a `CurveStation3` object representing the station along the curve.
        """
        ...

    def at_closest_to_point(self, point: Point3) -> CurveStation3:
        """
        Return a station along the curve at the closest point to the given point. The station will be the point on the
        curve that is closest to the given point.

        :param point: the point to find the closest station to.
        :return: a `CurveStation3` object representing the station along the curve.
        """
        ...

    def at_front(self) -> CurveStation3:
        """
        Return a station at the front of the curve. This is equivalent to calling `at_length(0)`.

        :return: a `CurveStation3` object representing the station at the front of the curve.
        """
        ...

    def at_back(self) -> CurveStation3:
        """
        Return a station at the back of the curve. This is equivalent to calling `at_length(length)`.

        :return: a `CurveStation3` object representing the station at the back of the curve.
        """
        ...

    def resample(self, resample: engeom.ResampleEnum) -> Polyline3:
        """
        Resample the curve using the given resampling method. The resampling method can be one of the following:

        - `Resample.ByCount(count: int)`: resample the curve to have the given number of points.
        - `Resample.BySpacing(distance: float)`: resample the curve to have points spaced by the given distance.
        - `Resample.ByMaxSpacing(distance: float)`: resample the curve to have points spaced by a maximum distance.

        :param resample: the resampling method to use.
        :return: a new curve object with the resampled vertices.
        """
        ...

    def simplify(self, tolerance: float) -> Polyline3:
        """
        Simplify the curve using the Ramer-Douglas-Peucker algorithm. This will remove vertices from the curve that are
        within the given tolerance of the line between the previous and next vertices.

        :param tolerance: the tolerance to use when simplifying the curve.
        :return: a new curve object with the simplified vertices.
        """
        ...

    def new_transformed_by(self, iso: Iso3) -> Polyline3:
        """
        Transform the curve by an isometry. This will return a new curve object with the transformed vertices.

        :param iso: the isometry to transform the curve by.
        :return: a new curve object with the transformed vertices.
        """
        ...

    def to_2d(self) -> Polyline2:
        """
        Convert the curve to a 2D curve by dropping the z-coordinate of all vertices, effectively
        projecting the curve into the x-y plane. The tolerance of this curve is preserved, and the
        resulting curve will be considered closed if its first and last vertices end up within that
        tolerance of each other.

        Beware that this operation can fail, raising a `ValueError`, because the projection may
        bring vertices closer together than the tolerance. The de-duplication which follows may
        leave fewer than two distinct points, for instance when this curve is parallel to the z
        axis.

        :return: a new `Polyline2` object representing the curve projected into the x-y plane.
        """
        ...

    @staticmethod
    def load_tccurve3(path: str | Path) -> Polyline3:
        """
        Load a curve from a tolerance-compressed 3D curve (.tccurve3) file. The tccurve3 format
        stores vertex positions as integers scaled within the bounding box of the point data, using
        the narrowest bit width per axis needed to guarantee a round-trip accuracy at or below the
        tolerance that was specified when the file was written. The curve's reconstruction tolerance
        is also stored in the file.

        These files may hold more than one curve. This raises an IOError on such a file rather
        than returning its first curve, since that would silently discard the rest.

        :param path: the path to the .tccurve3 file to load.
        :return: the curve loaded from the file.
        """
        ...

    def save_tccurve3(self, path: str | Path, tol: float):
        """
        Write the curve to a tolerance-compressed 3D curve (.tccurve3) file. The tolerance controls
        the maximum allowable round-trip position error for any vertex: a smaller tolerance produces
        a more accurate file at the cost of more bytes per vertex, while a larger tolerance allows
        greater compression.

        :param path: the path to the .tccurve3 file to write.
        :param tol: the maximum acceptable round-trip position error, in model units.
        """
        ...


class CurveGroup3:
    """
    A collection of disjoint `Polyline3` polylines treated as a single rigid entity, such as the loops
    and open segments produced by a planar section of a `Mesh3` before they are brought into two
    dimensions.

    Members keep their identity, and queries that land on the group report which member they landed
    on. A group is never empty; construction rejects an empty collection.

    The group behaves as a sequence, so `len(group)`, `group[i]` and `for curve in group` all work
    and yield the member curves in order.

    Unlike `CurveGroup2`, a `Polyline3` carries no notion of being closed, so a loop is represented by
    its first and last vertices coinciding. `PlanarMap.curve_group_to_2d` relies on that to recover
    the closure.
    """

    def __init__(self, curves: List[Polyline3]) -> None:
        """
        Create a curve group from its member curves, which are kept in the order given. That order
        defines the member indices reported by queries.

        :param curves: the member curves. At least one is required.
        :raises ValueError: if no curves are given.
        """
        ...

    def __len__(self) -> int:
        """
        The number of member curves.
        """
        ...

    @overload
    def __getitem__(self, index: int) -> Polyline3:
        ...

    @overload
    def __getitem__(self, index: slice) -> List[Polyline3]:
        ...

    def __getitem__(self, index):
        """
        Return a member curve by index or a list of member curves by slice.

        Negative indices count from the end, and a slice behaves as it does on any Python
        sequence. A slice returns a plain list rather than another `CurveGroup3`, because a slice is
        allowed to select nothing while a `CurveGroup3` must have at least one member curve.

        :param index: the member index, or a slice of member indices.
        :return: the member curve at that index or the list of member curves selected by the slice.
        :raises IndexError: if an integer index is out of range.
        """
        ...

    def __iter__(self) -> Iterator[Polyline3]:
        """
        Iterate over the member curves, in member order.
        """
        ...

    @property
    def curves(self) -> List[Polyline3]:
        """
        The member curves, in member order.
        """
        ...

    @property
    def aabb(self) -> Aabb3:
        """
        The axis-aligned bounding box enclosing every member curve.
        """
        ...

    @property
    def length(self) -> float:
        """
        The total arc length of all member curves.
        """
        ...

    def at_closest_to_point(self, point: Point3) -> Tuple[int, CurveStation3]:
        """
        Find the closest position on any member curve to a test point. Ties between members are
        broken in favor of the lower member index.

        :param point: the test point.
        :return: a tuple of the owning member index and the station on that member.
        """
        ...

    def new_transformed_by(self, iso: Iso3) -> CurveGroup3:
        """
        Get a new group with every member transformed by the isometry. Member order is preserved.

        :param iso: the isometry to transform the group by.
        :return: a new, transformed curve group.
        """
        ...

    @staticmethod
    def load_tccurve3(path: str | Path) -> CurveGroup3:
        """
        Load a group from a tolerance-compressed 3D curve (.tccurve3) file, taking every curve in
        the file as a member in the order the file stores them.

        These files are collections, so this also reads a file written by `Polyline3.save_tccurve3`,
        which arrives as a group of one.

        :param path: the path to the .tccurve3 file to load.
        :return: the curve group loaded from the file.
        :raises IOError: if the file holds no curves at all, since a group is never empty.
        """
        ...

    def save_tccurve3(self, path: str | Path, tol: float):
        """
        Write the group to a single tolerance-compressed 3D curve (.tccurve3) file, one item per
        member. Member order is the file order, so a group read back has the same member indices it
        was saved with, and each member keeps its own reconstruction tolerance.

        :param path: the path to the .tccurve3 file to write.
        :param tol: the maximum acceptable round-trip position error, in model units.
        """
        ...



class PlanarMap:
    """
    Maps geometry between the world and the two-dimensional coordinate system of a plane.

    A planar section of a mesh is nearly always followed by the same three steps: bring the section
    into the x-y plane, work on it with the tools in `engeom.geom2`, and bring the 2D results back
    into the original 3D space. This object carries both directions of that trip, so the frame is
    chosen once and every conversion uses it consistently. It is returned by
    `Mesh3.section_with_plane` and can also be built directly from a plane.

    The map stores the plane's frame—the isometry that takes a point expressed in the plane's
    coordinates to its position in the world—together with its inverse. Mapping to 2D applies the
    inverse and then drops z; mapping to 3D adds a zero z and then applies the frame.

    Going to 3D never fails. Going to 2D loses the component along the plane normal, so any entity
    with a direction can collapse. Examples include a unit vector or normal parallel to the plane
    normal, a segment running along it, or a curve whose vertices fall together. Those conversions
    raise `ValueError` rather than returning a degenerate result. A point off the plane is projected
    onto it when mapped to 2D.
    """

    @staticmethod
    def from_plane(plane: Plane3) -> PlanarMap:
        """
        Create the map for a plane's own deterministic frame. The origin is the point of the plane
        nearest the world origin and x is the world x axis projected into the plane (falling back to
        the world y axis when the normal is too close to x). For the x-y plane this is the identity,
        so going to 2D is the same as dropping z.

        :param plane: the plane whose frame the map uses.
        """
        ...

    @staticmethod
    def from_plane_oriented(plane: Plane3, origin: Point3, x: Vector3) -> PlanarMap:
        """
        Create a map whose origin and x direction are chosen by the caller. The origin is projected
        onto the plane and `x` is projected into it, so neither needs to lie there already. The
        frame's z axis is the plane normal and y completes a right-handed set.

        :param plane: the plane the map lies in.
        :param origin: the point that becomes `(0, 0)` in the plane after projection onto it.
        :param x: the direction that becomes the plane's x axis after projection into it.
        :raises ValueError: if `x` is zero or parallel to the plane normal.
        """
        ...

    @staticmethod
    def from_plane_svd(
            plane: Plane3,
            points: NDArray[float],
            weights: NDArray[float] | None = None,
    ) -> PlanarMap:
        """
        Create a map from the principal axes of a set of points lying in (or near) the plane. The
        origin is the (weighted) centroid of the points projected onto the plane, and x is the
        direction of greatest extent projected into it, with its sign chosen to agree with the x
        axis `from_plane` would give, so that the result is deterministic for a given plane and set
        of points. The z axis is the plane normal.

        The x direction is ill-conditioned when the two largest singular values are close, as they
        are for a circle. The result is deterministic, but a small change in the data can alter the
        direction substantially. A caller who needs a stable direction in that case should use
        `from_plane_oriented`.

        :param plane: the plane the map lies in.
        :param points: an `(n, 3)` array of the points whose principal axes decide the frame.
        :param weights: an optional `(n,)` array of per-point weights. `Mesh3.section_with_plane`
            assigns each vertex half the length of every segment it touches so that the frame
            does not depend on tessellation density.
        :raises ValueError: if there are no points, the number of weights does not match the number
            of points, or the direction of greatest extent is parallel to the plane normal.
        """
        ...

    @property
    def frame(self) -> Iso3:
        """
        The frame isometry, which takes a point expressed in the plane's coordinates (with z zero
        for a point on the plane) to where it lies in the world.
        """
        ...

    def inverse(self) -> Iso3:
        """
        The inverse frame, which takes a world point into the plane's coordinates. A point on the
        plane has a zero z coordinate, while the z coordinate of any other point is its signed
        distance from the plane.
        """
        ...

    @property
    def plane(self) -> Plane3:
        """The plane this map lies in, whose normal is the frame's z axis."""
        ...

    def point_to_2d(self, point: Point3) -> Point2:
        """Map a point into the plane's coordinates, dropping its distance from the plane."""
        ...

    def point_to_3d(self, point: Point2) -> Point3:
        """Map a point in the plane's coordinates to where it lies on the plane in the world."""
        ...

    def points_to_2d(self, points: NDArray[float]) -> NDArray[float]:
        """
        Map an `(n, 3)` array of points into the plane's coordinates, returning an `(n, 2)` array.
        See `point_to_2d`.
        """
        ...

    def points_to_3d(self, points: NDArray[float]) -> NDArray[float]:
        """
        Map an `(n, 2)` array of points in the plane's coordinates onto the plane in the world,
        returning an `(n, 3)` array. See `point_to_3d`.
        """
        ...

    def vector_to_2d(self, vector: Vector3) -> Vector2:
        """Map a vector into the plane's coordinates, dropping its component along the normal."""
        ...

    def vector_to_3d(self, vector: Vector2) -> Vector3:
        """Map a vector in the plane's coordinates to the world."""
        ...

    def unit_vector_to_2d(self, vector: Vector3) -> Vector2:
        """
        Map a direction into the plane's coordinates, dropping its component along the normal and
        renormalizing what remains so the result has unit length.

        :param vector: the direction; it is normalized before use.
        :raises ValueError: if the vector is zero or parallel to the plane normal.
        """
        ...

    def unit_vector_to_3d(self, vector: Vector2) -> Vector3:
        """
        Map a direction in the plane's coordinates to the world, returning a unit vector.

        :param vector: the direction; it is normalized before use.
        :raises ValueError: if the vector is zero.
        """
        ...

    def surface_point_to_2d(self, sp: SurfacePoint3) -> SurfacePoint2:
        """
        Map a surface point into the plane's coordinates. The point is projected onto the plane
        and the normal into it.

        :raises ValueError: if the normal is parallel to the plane normal.
        """
        ...

    def surface_point_to_3d(self, sp: SurfacePoint2) -> SurfacePoint3:
        """Map a surface point in the plane's coordinates to the world."""
        ...

    def line_to_2d(self, line: Line3) -> Line2:
        """
        Map a line into the plane's coordinates. The origin is projected onto the plane and the
        direction into it. The direction's length is whatever survives the projection.

        :raises ValueError: if the direction is parallel to the plane normal.
        """
        ...

    def line_to_3d(self, line: Line2) -> Line3:
        """Map a line in the plane's coordinates to the world."""
        ...

    def segment_to_2d(self, segment: Segment3) -> Segment2:
        """
        Map a segment into the plane's coordinates by projecting both endpoints.

        :raises ValueError: if the endpoints fall together, which happens when the segment runs
            along the plane normal.
        """
        ...

    def segment_to_3d(self, segment: Segment2) -> Segment3:
        """Map a segment in the plane's coordinates to the world."""
        ...

    def curve_to_2d(self, curve: Polyline3) -> Polyline2:
        """
        Project a curve onto the plane and return it as a two-dimensional curve in the plane's
        coordinates. The curve's tolerance carries over, and the result is closed when the projected
        first and last vertices are within that tolerance of each other. A section loop therefore
        remains closed after projection.

        :raises ValueError: if the projection leaves fewer than two distinct vertices, as it does
            for a curve running along the plane normal.
        """
        ...

    def curve_to_3d(self, curve: Polyline2) -> Polyline3:
        """
        Lift a two-dimensional curve in the plane's coordinates onto the plane in the world. The
        tolerance carries over, and a closed curve keeps its first vertex repeated as its last so
        that `curve_to_2d` recovers the closure on the way back.
        """
        ...

    def curve_group_to_2d(self, group: CurveGroup3) -> CurveGroup2:
        """
        Project every member of a group onto the plane and return the result as a two-dimensional
        group in the plane's coordinates. Member order is preserved.

        :raises ValueError: if any member collapses under the projection. A collapsing member fails
            the whole group rather than being dropped from it, which would renumber the remaining
            members.
        """
        ...

    def curve_group_to_3d(self, group: CurveGroup2) -> CurveGroup3:
        """
        Lift every member of a two-dimensional group onto the plane in the world. Member order is
        preserved.
        """
        ...

class Aabb3:
    """
    A class representing an axis-aligned bounding box in 3D space. The bounding box is defined by a minimum point and a
    maximum point, which are the lower-left and upper-right corners of the box, respectively.

    Bounding boxes are typically used for accelerating intersection and distance queries and are used internally inside
    the Rust language `engeom` library for this purpose.  However, they have other useful applications and so are
    exposed here in the Python API.

    Typically, `Aabb3` objects will be retrieved from other `engeom` objects which use them internally, such as
    `Polyline3` and `Mesh3` entities.  However, they can also be created and manipulated directly.
    """

    def __init__(self, x_min: float, y_min: float, z_min: float, x_max: float, y_max: float, z_max: float):
        """
        Create an axis-aligned bounding box from the minimum and maximum coordinates.
        :param x_min: the minimum x coordinate of the box.
        :param y_min: the minimum y coordinate of the box.
        :param z_min: the minimum z coordinate of the box.
        :param x_max: the maximum x coordinate of the box.
        :param y_max: the maximum y coordinate of the box.
        :param z_max: the maximum z coordinate of the box.
        """
        ...

    @property
    def min(self) -> Point3:
        """
        Get the minimum point of the AABB.
        :return: the minimum point of the AABB.
        """
        ...

    @property
    def max(self) -> Point3:
        """
        Get the maximum point of the AABB.
        :return: the maximum point of the AABB.
        """
        ...

    @property
    def center(self) -> Point3:
        """
        Get the center point of the AABB.
        :return: the center point of the AABB.
        """
        ...

    @property
    def extent(self) -> Vector3:
        """
        The extent of the box (equivalent to `self.max - self.min`).
        :return: A vector representing the extent of the box.
        """
        ...

    @staticmethod
    def at_point(x: float, y: float, z: float, w: float, h: float | None = None, l: float | None = None) -> Aabb3:
        """
        Create an AABB centered at a point with a given width and height.
        :param x: The x-coordinate of the center of the AABB.
        :param y: The y-coordinate of the center of the AABB.
        :param z: The z-coordinate of the center of the AABB.
        :param w: The width (x extent) of the AABB.
        :param h: The height (y extent) of the AABB. If not provided, it will have the same value as the width.
        :param l: The length (z extent) of the AABB. If not provided, it will have the same value as the width.
        :return: A new axis aligned bounding box object.
        """
        ...

    @staticmethod
    def from_points(points: NDArray[float]) -> Aabb3:
        """
        Create an AABB that bounds a set of points. If the point array is empty or the wrong shape, an error will be
        thrown.
        :param points: a numpy array of shape (N, 2) containing the points to bound
        :return: a new AABB object
        """
        ...

    def expand(self, d: float) -> Aabb3:
        """
        Expand the AABB by a given distance in all directions. The resulting height and
        width will be increased by 2 * d.

        :param d: the distance to expand the AABB by.
        :return: a new AABB object with the expanded bounds.
        """
        ...

    def shrink(self, d: float) -> Aabb3:
        """
        Shrink the AABB by a given distance in all directions. The resulting height and
        width will be decreased by 2 * d.

        :param d: the distance to shrink the AABB by.
        :return: a new AABB object with the shrunk bounds.
        """
        ...

    def merged(self, other: Aabb3) -> Aabb3:
        """
        Merge this AABB with another AABB. The resulting AABB will be the smallest AABB that contains both AABBs.

        :param other: the other AABB to merge with.
        :return: a new AABB object representing the merged bounds.
        """
        ...

    def indices_contained(self, points: NDArray[float]) -> NDArray[int]:
        """
        Get the indices of the points that are contained within this AABB. The points should be a numpy array of shape
        (n, 3) where n is the number of points.

        :param points: a numpy array of shape (n, 3) containing the points to check.
        :return: a numpy array of shape (m,) containing the indices of the points that are contained within this AABB,
        where m is the number of points contained within the AABB.
        """
        ...

    def contains_point(self, point: Point3) -> bool:
        """
        Check if a point is contained within this AABB.

        :param point: the point to check.
        :return: True if the point is contained within the AABB, False otherwise.
        """
        ...


class RayBundle3:
    """
    A class representing a bundle of rays in 3D space. The rays are represented by a set of origins and directions,
    which are used to define the rays.

    This class is used for ray tracing operations, such as intersection tests with meshes or other geometric objects.
    """

    def __init__(self, array: NDArray[float]):
        """
        Create a ray bundle from a numpy array of shape (n, 6) containing the origins and directions of the rays.
        :param array: a numpy array of shape (n, 6) containing the origins and directions of the rays.
        """
        ...

    def intersect_mesh(
            self,
            mesh: Mesh3,
            iso: Iso3 | None = None,
            angle: float | None = None,
            face_side: str = "either",
    ) -> NDArray[float]:
        """

        :param angle:
        :param mesh:
        :param iso:
        :param face_side: which side of the mesh's faces a ray may strike, one of "front", "back",
            or "either". A ray restricted to one side passes through the faces it may not strike
            and reports whatever lies behind them, rather than stopping there. The default
            "either" strikes whichever face is nearest.
        :return:
        """
        ...




class CubicSpline3:
    """
    A cubic Bezier curve in 3D space, defined by four control points `p0`, `p1`, `p2`, `p3`.

    The curve is parameterized by a scalar `t`, conventionally in the range `[0, 1]`. At `t = 0`
    the curve passes through `p0` and at `t = 1` it passes through `p3`. The two interior control
    points influence the curve's shape but are not generally interpolated by it.
    """

    def __init__(
            self,
            x0: float, y0: float, z0: float,
            x1: float, y1: float, z1: float,
            x2: float, y2: float, z2: float,
            x3: float, y3: float, z3: float,
    ):
        """
        Create a cubic Bezier curve from the coordinates of its four control points, ordered from
        the start of the curve to the end.

        :param x0: x-coordinate of the first control point (curve start).
        :param y0: y-coordinate of the first control point (curve start).
        :param z0: z-coordinate of the first control point (curve start).
        :param x1: x-coordinate of the second control point.
        :param y1: y-coordinate of the second control point.
        :param z1: z-coordinate of the second control point.
        :param x2: x-coordinate of the third control point.
        :param y2: y-coordinate of the third control point.
        :param z2: z-coordinate of the third control point.
        :param x3: x-coordinate of the fourth control point (curve end).
        :param y3: y-coordinate of the fourth control point (curve end).
        :param z3: z-coordinate of the fourth control point (curve end).
        """
        ...

    @staticmethod
    def from_fit_with_ends(points: NDArray[float], p0: Point3, p3: Point3,
                           weights: NDArray[float] | None = None) -> CubicSpline3:
        """
        Fit a cubic Bézier curve to a set of points, holding the two endpoints fixed and solving
        for the two interior control points. Fixing the endpoints is what makes the problem
        well-posed: the residuals are closest-point distances to the curve, which do not change when
        the curve extends beyond the points, so with free endpoints nothing stops the ends from
        sliding.

        The fit starts from the best of three closed-form seeds: the straight chord and two linear
        least-squares solutions using a chord-length parameterization. One solution orders the
        points by projection onto the chord, while the other uses the input order. It then refines
        the selected seed against the true closest-point distances with a weighted
        Levenberg-Marquardt minimization. The points may be in any order; ordered input helps only
        for curves that double back along their chord.

        The fit determines the curve shape more strongly than the exact control-point locations.
        Compare curves, rather than their control points, when checking a fit.

        :param points: the points to fit the curve to, as an (n, 3) array, in any order. At least
            two are required.
        :param p0: the start point of the curve, held fixed.
        :param p3: the end point of the curve, held fixed. Must be distinct from `p0`.
        :param weights: if provided, a length-`n` array of non-negative weights that scale each
            point's residual. Points with zero weight have no effect. If `None`, all points are
            weighted equally.
        :return: a new `CubicSpline3` with the given endpoints and the fitted interior control
            points.
        :raises ValueError: if there are fewer than two points, the endpoints coincide, the weight
            count does not match the point count, or the minimization fails.
        """
        ...

    @staticmethod
    def from_fit_hermite(points: NDArray[float], p0: Point3, tangent0: Vector3, p3: Point3,
                         tangent3: Vector3, weights: NDArray[float] | None = None) -> CubicSpline3:
        """
        Fit a cubic Bézier curve to a set of points, holding the two endpoints and the tangent
        directions at each end fixed and solving only for the lengths of the two tangent arms
        (the distances from `p0` to `p1` and from `p3` to `p2`). This is the most constrained and
        best-conditioned of the fits. It is a natural choice for a curve that must leave one known
        feature tangentially and arrive at another feature in the same way.

        Both tangents point in the direction of travel along the curve, from `p0` toward `p3`:
        `tangent0` is the direction the curve leaves `p0` (`p1 = p0 + a0 * tangent0`) and
        `tangent3` is the direction the curve is traveling as it arrives at `p3`
        (`p2 = p3 - a1 * tangent3`). The arm lengths are held positive during the fit.

        The fit starts from the best of several closed-form seeds. Schneider's linear least-squares
        arm lengths under a chord-length parameterization are computed with the points ordered both
        by projection onto the chord and in their given order. One-third of the chord length for
        each arm provides a fallback seed; when the endpoints coincide, the fallback uses the reach
        of the points from `p0` instead. The selected seed is refined against the true closest-point
        distances with a weighted Levenberg-Marquardt minimization. The endpoints may coincide.

        The fit determines the curve shape more strongly than the exact control-point locations.
        Compare curves, rather than their control points, when checking a fit.

        :param points: the points to fit the curve to, as an (n, 3) array, in any order. At least
            two are required.
        :param p0: the start point of the curve, held fixed.
        :param tangent0: the direction the curve leaves `p0` in; normalized internally, must be
            non-zero.
        :param p3: the end point of the curve, held fixed.
        :param tangent3: the direction the curve is traveling in as it arrives at `p3`;
            normalized internally, must be non-zero.
        :param weights: if provided, a length-`n` array of non-negative weights that scale each
            point's residual. Points with zero weight have no effect. If `None`, all points are
            weighted equally.
        :return: a new `CubicSpline3` with the given endpoints and tangents and the fitted arm
            lengths.
        :raises ValueError: if there are fewer than two points, a tangent is zero, the weight
            count does not match the point count, or the minimization fails.
        """
        ...

    @staticmethod
    def from_fit_principal_axis(points: NDArray[float],
                                weights: NDArray[float] | None = None) -> CubicSpline3:
        """
        Fit a cubic Bézier curve to a set of points whose endpoints are unknown, assuming that the
        curve runs from one end of the points' principal axis (their direction of greatest
        variance) to the other. The points are ordered by projection onto that axis, and the two
        extreme points anchor the ends. Each end may slide perpendicular to the axis to absorb the
        noise of a single sample, while the interior control points are fitted as in
        `from_fit_with_ends`. This approach covers lines, arcs of up to about a half turn, S-curves,
        and any other shape that is single-valued along its own principal axis.

        The assumption is checked first. When the points double back along the axis (a hairpin, a
        loop, or an arc well past a half turn), the fit is refused with a `ValueError`. The check
        catches gross violations: an arc that only slightly overhangs its ends (roughly 190 to 240
        degrees) passes and is fitted between its extreme points, while noise-dominated straight
        data with only a couple of dozen points can be falsely rejected. Use `from_fit_with_ends`
        when the endpoints are known.

        :param points: the points to fit the curve to, as an (n, 3) array, in any order. At least
            two with positive weight are required.
        :param weights: if provided, a length-`n` array of non-negative weights that scale each
            point's residual. Points with zero weight take no part in the fit, the principal axis,
            or the choice of endpoints. If `None`, all points are weighted equally.
        :return: a new `CubicSpline3` fitted to the points.
        :raises ValueError: if there are too few points, the weight count does not match the
            point count, the points double back along their principal axis, or the minimization
            fails.
        """
        ...

    @property
    def p0(self) -> Point3:
        """ The first control point (curve start). """
        ...

    @property
    def p1(self) -> Point3:
        """ The second control point. """
        ...

    @property
    def p2(self) -> Point3:
        """ The third control point. """
        ...

    @property
    def p3(self) -> Point3:
        """ The fourth control point (curve end). """
        ...

    def position(self, t: float) -> Point3:
        """
        Evaluate the curve position at parameter `t`. At `t = 0` this returns `p0`, and at
        `t = 1` it returns `p3`. Values outside `[0, 1]` will extrapolate the underlying
        polynomial.

        :param t: the curve parameter.
        :return: the point on the curve at parameter `t`.
        """
        ...

    def derivative(self, t: float) -> Vector3:
        """
        Evaluate the derivative of the curve at parameter `t`, returning the velocity vector
        (un-normalized). At `t = 0` this is `3 * (p1 - p0)`; at `t = 1` it is `3 * (p3 - p2)`.

        :param t: the curve parameter.
        :return: the derivative vector at parameter `t`.
        """
        ...

    def tangent(self, t: float) -> Vector3:
        """
        Evaluate the unit tangent vector of the curve at parameter `t`. This is the derivative
        normalized to unit length. The result is undefined (will contain NaN entries) at cusps
        where the derivative vanishes.

        :param t: the curve parameter.
        :return: the unit tangent vector at parameter `t`.
        """
        ...

    def curvature(self, t: float) -> float:
        """
        Evaluate the curvature magnitude at parameter `t`. The result is always non-negative;
        its reciprocal is the radius of the osculating circle. Returns NaN at a cusp.

        :param t: the curve parameter.
        :return: the curvature magnitude at parameter `t`.
        """
        ...

    def find_max_curvature(self) -> Tuple[float, float]:
        """
        Find the point of maximum curvature on the curve over the parameter range `[0, 1]`,
        returned as a `(t, curvature)` tuple: the parameter `t` at which the maximum occurs and the
        curvature magnitude there. For a fully degenerate curve whose curvature is undefined
        everywhere, `t` is `0.0` and the curvature is NaN.

        :return: a `(t, curvature)` tuple at the point of maximum curvature.
        """
        ...

    def second_derivative(self, t: float) -> Vector3:
        """
        Evaluate the second derivative of the curve at parameter `t`, returning the acceleration
        vector (un-normalized). At `t = 0` this is `6 * (p0 - 2*p1 + p2)`; at `t = 1` it is
        `6 * (p1 - 2*p2 + p3)`.

        :param t: the curve parameter.
        :return: the second derivative vector at parameter `t`.
        """
        ...

    def polyline(self, tolerance: float) -> NDArray[float]:
        """
        Return an adaptive polyline approximation of the curve as an `Nx3` numpy array of points.
        The linear interpolation between consecutive returned points deviates from the underlying
        spline by no more than `tolerance` (measured as Euclidean distance). Regions where the
        curve is locally close to straight produce widely spaced points; regions of high curvature
        are subdivided more finely. The returned array always starts at `p0` and ends at `p3`.

        :param tolerance: maximum allowed Euclidean deviation between the polyline and the spline.
            Must be positive. Smaller values produce more points.
        :return: an `Nx3` array of the polyline vertices.
        """
        ...

    def query(self) -> CubicSplineQueries3:
        """
        Build a reusable acceleration structure for closest-point queries against this spline.
        Build the structure once and reuse it across many queries rather than rebuilding it per
        query.

        :return: a `CubicSplineQueries3` built from this spline.
        """
        ...

    def project_point(self, point: Point3) -> SplineProjection:
        """
        Find the closest point on the spline to the given point. This builds a temporary query
        structure on each call; for repeated queries against the same spline, build a `query()`
        once and reuse it.

        :param point: the point to project onto the spline.
        :return: a `SplineProjection` holding the closest-point parameter and distance.
        """
        ...

    def line_at(self, t: float) -> Line3:
        """
        Return the position and derivative direction of the curve at parameter `t` in the form of
        a parameterized line.

        :param t: the curve parameter.
        :return: a `Line3` through the curve's position at `t`, in the direction of the derivative.
        """
        ...

    def derivative_roots(self) -> Tuple[List[float], List[float], List[float]]:
        """
        Returns the real roots of the derivative of each component of the curve, as an
        `(x_roots, y_roots, z_roots)` tuple where each is a list of 0, 1, or 2 parameter values,
        sorted ascending. Roots are not filtered to `[0, 1]`.

        :return: the per-axis derivative roots.
        """
        ...

    def find_cusp(self) -> float | None:
        """
        Returns the parameter `t` of a cusp if one exists in `[0, 1]`, otherwise `None`. A cusp is
        a point where the velocity vector vanishes (`B'(t) = 0`).

        :return: the parameter of the cusp, or `None`.
        """
        ...

    def find_curvature_zeros(self) -> List[float]:
        """
        Returns parameter values in `[0, 1]` where the curve's curvature is zero, as a list of 0,
        1, or 2 parameter values.

        :return: the curvature-zero parameters.
        """
        ...

    def find_curvature_maxima(self) -> List[Tuple[float, float]]:
        """
        Returns every local maximum of the curvature over `[0, 1]`, each as a `(t, curvature)`
        tuple, ordered by ascending `t`.

        :return: a list of `(t, curvature)` tuples, one per local maximum.
        """
        ...

    def compute_bounds(self) -> Tuple[Point3, Point3]:
        """
        Returns the corners `(min, max)` of the tight axis-aligned bounding box of the curve over
        the parameter range `[0, 1]`.

        :return: a `(min, max)` tuple of points.
        """
        ...

    def arc_length_between(self, t0: float, t1: float) -> float:
        """
        Returns the arc length of the curve over the parameter range `[t0, t1]`.

        :param t0: the start parameter.
        :param t1: the end parameter.
        :return: the arc length between the two parameters.
        """
        ...

    def arc_length(self) -> float:
        """
        Returns the total arc length of the curve over the parameter range `[0, 1]`.
        """
        ...

    def split(self, t: float) -> Tuple[CubicSpline3, CubicSpline3]:
        """
        Splits the curve at parameter `t` using de Casteljau's algorithm, returning the left and
        right sub-curves. Concatenating the left and right curves reproduces the original.

        :param t: the parameter at which to split, expected to be in `[0, 1]`.
        :return: a `(left, right)` tuple of the two sub-curves.
        """
        ...

    def try_split(self, t: float) -> Tuple[CubicSpline3, CubicSpline3] | None:
        """
        Splits the curve at parameter `t`, returning `None` if `t` is not in `[0, 1]`.

        :param t: the parameter at which to split.
        :return: a `(left, right)` tuple of the two sub-curves, or `None`.
        """
        ...

    @property
    def aabb(self) -> Aabb3:
        """
        Get the axis-aligned bounding box of the curve, computed on demand.
        :return: the axis-aligned bounding box of the curve.
        """
        ...

    def transformed_by(self, iso: Iso3) -> CubicSpline3:
        """
        Return a new curve with all four control points transformed by the given isometry.

        :param iso: the isometry to apply.
        :return: a new transformed `CubicSpline3`.
        """
        ...


class CubicSplineQueries3:
    """
    A prebuilt acceleration structure for running repeated closest-point queries against a
    `CubicSpline3`. Build it once and reuse it across many queries.
    """

    def __init__(self, spline: CubicSpline3):
        """
        Build the query acceleration structure for the given spline.

        :param spline: the `CubicSpline3` to build queries against.
        """
        ...

    def project_point(self, point: Point3) -> SplineProjection:
        """
        Find the closest point on the spline to the given point.

        :param point: the point to project onto the spline.
        :return: a `SplineProjection` holding the closest-point parameter and distance.
        """
        ...

    def project_points(self, points: NDArray[float]) -> NDArray[float]:
        """
        Project an `Nx3` array of points onto the spline.

        :param points: an `Nx3` numpy array of points to project.
        :return: an `Nx2` array whose columns are the closest-point parameter `t` and the distance
            to the curve, one row per input point.
        """
        ...


def fit_spline_to_points(
        points: NDArray[float],
        builder: Callable[[NDArray[float]], CubicSpline3],
        initial: NDArray[float],
) -> NDArray[float]:
    """
    Fit a `CubicSpline3` to a set of 3D points using Levenberg-Marquardt optimization and a
    user-supplied builder function.

    Residuals are the unsigned distances from each point to its nearest location on the spline.
    There is no inherent pressure keeping the curve from sliding or growing past the points unless
    the parameterization forbids it, so write the builder so that the desired constraints are
    inherently contained within it.

    :param points: a numpy array of shape ``(N, 3)`` containing the sample points.
    :param builder: a callable that accepts a 1-D ``float64`` numpy array of parameters and returns
        a ``CubicSpline3``. Raise any exception to signal that the parameter vector produces invalid
        geometry; the optimizer treats that step as a failed evaluation.
    :param initial: a 1-D ``float64`` numpy array containing the initial parameter guess. The length
        determines the number of optimization parameters, and the builder must succeed on it.
    :return: a 1-D ``float64`` numpy array of the optimized parameters.
    :raises ValueError: if the initial guess causes the builder to fail, or if the optimizer does
        not converge.
    """
    ...


class MeshData3:
    """
    The unaccelerated mesh container: a buffer of points, a buffer of faces indexing into it, and the per-element
    attributes attached to either domain.

    This is the type to reach for when reading or writing files, or when editing mesh data, since it pays no cost for
    a spatial acceleration structure. Call `to_mesh()` to build the queryable `Mesh3` when you need spatial queries.

    Unlike `Mesh3`, this type carries per-element attributes (normals, colors, standard deviations, labels) through
    serialization, so a PLY loaded here keeps every property the file declared.
    """

    def __init__(self, points: NDArray[float], faces: NDArray[numpy.uint32]):
        """
        Create mesh data from a point buffer and a face buffer.

        :param points: a numpy array of shape (n, 3) and dtype float64 with the point positions.
        :param faces: a numpy array of shape (m, 3) and dtype uint32 with triples of indices into `points`.
        """
        ...

    @staticmethod
    def load_ply(path: str | Path) -> MeshData3:
        """
        Load a mesh from a PLY file, preserving every property the file carries.

        :param path: the path to the PLY file.
        :return: the loaded mesh data.
        """
        ...

    def save_ply(self, path: str | Path, binary: bool = True):
        """
        Write this mesh to a PLY file, preserving every attribute it carries.

        :param path: the path to write to, which is overwritten if it exists.
        :param binary: write a binary payload rather than ascii. Binary is smaller, faster, and round-trips floating
        point exactly.
        """
        ...

    @staticmethod
    def load_stl(path: str | Path) -> MeshData3:
        """
        Load a mesh from an STL file, in either the ascii or binary encoding. STL is a triangle soup with no point
        identity, so the points are recovered by welding on exact coordinate equality.

        :param path: the path to the STL file.
        :return: the loaded mesh data.
        """
        ...

    @staticmethod
    def load_g3d(path: str | Path) -> MeshData3:
        """
        Load a mesh from a GOM `.g3d` file, the format written by GOM's Atos scanner and GOM/Zeiss Inspect.

        A `.g3d` file can in principle carry several kinds of view (point clouds, scan sections, colored
        meshes), but only the triangle mesh view is read; any other view present in the file is skipped.

        :param path: the path to the `.g3d` file.
        :return: the loaded mesh data.
        """
        ...

    def save_stl(self, path: str | Path, binary: bool = True, allow_attribute_loss: bool = False):
        """
        Write this mesh to an STL file, which carries geometry and nothing else.

        A mesh carrying any attributes at all is refused rather than silently stripped, unless `allow_attribute_loss`
        is set.

        :param path: the path to write to, which is overwritten if it exists.
        :param binary: write the binary encoding rather than ascii.
        :param allow_attribute_loss: accept the loss of every attribute this mesh carries.
        """
        ...

    @staticmethod
    def load_lptf3(
        path: str | Path,
        take_every: int = 1,
        look_scale: float | None = None,
        weight_scale: float | None = None,
        max_move: float | None = None,
    ) -> MeshData3:
        """
        Read a LPTF3 laser profile scan and build a triangle mesh from it, connecting points in adjacent rows.

        Points which end up in no face are discarded, so the point buffer is a subset of what
        `PointCloud3.load_lptf3` returns for the same file. Use that instead when every measured point matters.

        The way the data is loaded is controlled by the keyword arguments:

        * If `take_every` is 1 (the default) and no smoothing parameters are given, every point is loaded.
        * If `take_every` is greater than 1, every Nth row is loaded.
        * If `look_scale`, `weight_scale`, and `max_move` are all given, a gaussian smoothing filter is applied.
          These three form an all-or-nothing group.

        :param path: the path to the LPTF3 file.
        :param take_every: load every Nth row.
        :param look_scale: the smoothing neighborhood size, as a multiple of the row spacing.
        :param weight_scale: the gaussian weight sigma, as a fraction of the look distance.
        :param max_move: the furthest a point may be moved by the smoothing, in the file's length units.
        :return: the loaded mesh data.
        """
        ...

    @staticmethod
    def load_tc_row_points(
        path: str | Path,
        take_every: int = 1,
        look_scale: float | None = None,
        weight_scale: float | None = None,
        max_move: float | None = None,
    ) -> MeshData3:
        """
        Read a `.tcrpf3` row-organized point file and mesh it by triangulating adjacent rows.

        Points that belong to no face are discarded, so the point buffer is a subset of what
        `PointCloud3.load_tc_row_points` returns for the same file.

        The load keywords mean what they do for `load_lptf3`:

        * If `take_every` is 1 (the default) and no smoothing parameters are given, every point is loaded.
        * If `take_every` is greater than 1, the scan is thinned to approximately one point per N row pitches in
          both directions, producing approximately square spacing.
        * If `look_scale`, `weight_scale`, and `max_move` are all given, a Gaussian smoothing filter is applied
          after thinning and uses the discarded full-resolution points. These three parameters form an
          all-or-nothing group.

        :param path: the path to the tcrpf3 file.
        :param take_every: thin to approximately one point per N row pitches.
        :param look_scale: the smoothing neighborhood size, as a multiple of the row spacing.
        :param weight_scale: the Gaussian-weight sigma, as a fraction of the look distance.
        :param max_move: the maximum smoothing displacement, in the file's length units.
        :return: the loaded mesh.
        """
        ...

    @property
    def points(self) -> NDArray[float]:
        """
        The point positions, as a numpy array of shape (n, 3) and dtype float64.
        """
        ...

    @property
    def faces(self) -> NDArray[numpy.uint32]:
        """
        The face indices, as a numpy array of shape (m, 3) and dtype uint32.
        """
        ...

    @property
    def point_normals(self) -> NDArray[float] | None:
        """
        The per-point unit normals as a numpy array of shape (n, 3) and dtype float64, or None if the mesh carries
        none. These are stored normals, not a computed quantity.
        """
        ...

    @property
    def point_colors(self) -> NDArray[numpy.uint8] | None:
        """
        The per-point RGB colors as a numpy array of shape (n, 3) and dtype uint8, or None if the mesh carries none.
        """
        ...

    @property
    def point_stdev(self) -> NDArray[float] | None:
        """
        The per-point standard deviations as a numpy array of shape (n,) and dtype float64, or None if the mesh
        carries none. These are 1-sigma values in the mesh's own length units.
        """
        ...

    @property
    def point_flat(self) -> NDArray[float] | None:
        """
        The per-point flat coordinates as a numpy array of shape (n, 2) and dtype float64, or None if the mesh carries
        none. Each coordinate is a point's position in a flattened 2D chart of the surface, expressed in the mesh's
        own length units rather than as texture coordinates. See `Mesh3.set_point_flat`.
        """
        ...

    @property
    def face_colors(self) -> NDArray[numpy.uint8] | None:
        """
        The per-face RGB colors as a numpy array of shape (m, 3) and dtype uint8, or None if the mesh carries none.
        """
        ...

    @property
    def face_labels(self) -> NDArray[numpy.uint32] | None:
        """
        The per-face labels as a numpy array of shape (m,) and dtype uint32, or None if the mesh carries none. These
        identify which region, patch, scan pass, or material each face belongs to.
        """
        ...

    def set_point_normals(self, values: NDArray[float] | None = None):
        """
        Set or clear the per-point unit normals. Rows are normalized on the way in, and a row of zero length is an
        error.

        :param values: an array of shape (n, 3) matching the point count, or None to clear.
        """
        ...

    def set_point_colors(self, values: NDArray[numpy.uint8] | None = None):
        """
        Set or clear the per-point RGB colors.

        :param values: an array of shape (n, 3) and dtype uint8 matching the point count, or None to clear.
        """
        ...

    def set_point_stdev(self, values: NDArray[float] | None = None):
        """
        Set or clear the per-point standard deviations, which must be finite and non-negative.

        :param values: an array of shape (n,) matching the point count, or None to clear.
        """
        ...

    def set_point_flat(self, values: NDArray[float] | None = None):
        """
        Set or clear the per-point flat coordinates, which give each point's position in a flattened 2D chart of the
        surface in the mesh's own length units. See `Mesh3.set_point_flat`.

        :param values: an array of shape (n, 2) matching the point count, or None to clear.
        """
        ...

    def set_face_colors(self, values: NDArray[numpy.uint8] | None = None):
        """
        Set or clear the per-face RGB colors.

        :param values: an array of shape (m, 3) and dtype uint8 matching the face count, or None to clear.
        """
        ...

    def set_face_labels(self, values: NDArray[numpy.uint32] | None = None):
        """
        Set or clear the per-face labels.

        :param values: an array of shape (m,) and dtype uint32 matching the face count, or None to clear.
        """
        ...

    def transform_in_place(self, iso: Iso3):
        """
        Transform the mesh in place by a rigid isometry. Stored normals and vector attributes are rotated with the
        geometry.

        :param iso: the isometry to apply.
        """
        ...

    def transform_copy(self, iso: Iso3) -> MeshData3:
        """
        Return a copy of the mesh transformed by a rigid isometry, leaving this one unchanged.

        :param iso: the isometry to apply.
        :return: the transformed copy.
        """
        ...

    def scale_in_place(self, scale: float):
        """
        Scale the mesh in place about the origin by a uniform factor.

        Stored standard deviations are scaled with the geometry, since they are lengths in the mesh's own units. A
        negative factor mirrors the mesh, which reverses the face winding and negates the stored normals.

        :param scale: the factor to scale by, which must be finite and non-zero.
        """
        ...

    def scale_copy(self, scale: float) -> MeshData3:
        """
        Return a copy of the mesh scaled about the origin by a uniform factor, leaving this one unchanged.

        :param scale: the factor to scale by, which must be finite and non-zero.
        :return: the scaled copy.
        """
        ...

    def flip_faces_in_place(self):
        """
        Reverse the winding order of every face, turning the surface inside out. Stored point normals are negated to
        match.
        """
        ...

    def append_in_place(self, other: MeshData3):
        """
        Append another mesh onto the end of this one, re-indexing its faces to match. No points are welded and no
        faces are merged.

        Attributes are all-or-nothing: an attribute present on one side and absent on the other is an error. The
        append is validated before anything is modified, so a failure leaves this mesh untouched.

        :param other: the mesh to append.
        """
        ...

    def to_mesh(self, is_solid: bool = False) -> Mesh3:
        """
        Build the accelerated `Mesh3` from this data, carrying every attribute across.

        A mesh with no faces is refused, because there is nothing for an acceleration structure to be built over.

        :param is_solid: whether distance queries should treat points inside the mesh as being at zero distance.
        :return: the accelerated mesh.
        """
        ...

    @staticmethod
    def from_mesh(mesh: Mesh3) -> MeshData3:
        """
        Copy the buffers and attributes out of an accelerated `Mesh3`.

        :param mesh: the mesh to copy from.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_box(length: float, width: float, height: float) -> MeshData3:
        """
        Create a box mesh with the given dimensions, centered at the origin.

        :param length: the dimension of the box in the x direction.
        :param width: the dimension of the box in the y direction.
        :param height: the dimension of the box in the z direction.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_sphere(radius: float, tol: float) -> MeshData3:
        """
        Create a closed spherical mesh centered at the origin, with its poles on the local z-axis. Every vertex lies
        on the true sphere, so the facets sag inward by at most `tol`.

        :param radius: the radius of the sphere, which must be positive and finite.
        :param tol: the maximum deviation of a facet from the true sphere, which must be positive and finite. No
        matter how loose this is, a full turn around the equator never gets fewer than 8 segments and a pole-to-pole
        sweep never gets fewer than 4.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_cylinder(radius: float, height: float, tol: float) -> MeshData3:
        """
        Create a closed cylindrical mesh centered at the origin and aligned with the local z-axis. The wall vertices
        lie on the true cylinder, so the flat chords between them sag inward by at most `tol`.

        :param radius: the radius of the cylinder, which must be positive and finite.
        :param height: the full height of the cylinder, along the z-axis.
        :param tol: the maximum chordal deviation of the wall, which must be positive and finite. The circumference
        never gets fewer than 8 segments, no matter how loose this is.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_cone(radius: float, height: float, tol: float) -> MeshData3:
        """
        Create a closed conical mesh centered at the origin and aligned with the local z-axis, with its apex at
        +height/2 and its base at -height/2. The lateral surface is ruled, so only the base circle carries curvature
        and `tol` is the chordal deviation of that circle.

        :param radius: the radius of the base of the cone, which must be positive and finite.
        :param height: the full height of the cone, along the z-axis.
        :param tol: the maximum chordal deviation of the base circle, which must be positive and finite. The base
        never gets fewer than 8 segments, no matter how loose this is.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_circle(radius: float, tol: float) -> MeshData3:
        """
        Create a flat, filled circle mesh lying in the XY plane, centered at the origin, with the normal pointing
        along +Z. The perimeter points lie on the true circle so the chords sag inward by at most `tol`.

        :param radius: the radius of the circle, which must be positive and finite.
        :param tol: the maximum allowed chordal deviation of the perimeter, which must be positive and finite. A
            full circle never gets fewer than 8 segments, no matter how loose this is.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_capsule(p0: Point3, p1: Point3, radius: float, tol: float) -> MeshData3:
        """
        Create a capsule mesh, a cylinder with a hemispherical cap on each end, spanning the segment between two
        points. The two points are the centers of the caps, so the capsule extends by `radius` beyond each of them.
        Every vertex lies on the true surface, so the facets sag inward by at most `tol`.

        :param p0: one end of the segment.
        :param p1: the other end of the segment.
        :param radius: the radius of the cylinder and of the caps, which must be positive and finite.
        :param tol: the maximum deviation of a facet from the true surface, which must be positive and finite. No
        matter how loose this is, a full turn around the tube never gets fewer than 8 segments and each cap never gets
        fewer than 2 rows.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_cylinder_between(p0: Point3, p1: Point3, radius: float, tol: float) -> MeshData3:
        """
        Create a cylindrical mesh spanning the segment between two points.

        :param p0: one end of the segment.
        :param p1: the other end of the segment.
        :param radius: the radius of the cylinder, which must be positive and finite.
        :param tol: the maximum chordal deviation of the wall, which must be positive and finite. The circumference
        never gets fewer than 8 segments, no matter how loose this is.
        :return: the mesh data.
        """
        ...

    @staticmethod
    def create_rect_beam_between(
            p0: Point3,
            p1: Point3,
            width: float,
            height: float,
            up: Vector3 | None = None
    ) -> MeshData3:
        """
        Create a rectangular beam spanning the segment between two points.

        :param p0: one end of the segment.
        :param p1: the other end of the segment.
        :param width: the dimension of the cross section across the `up` direction.
        :param height: the dimension of the cross section along the `up` direction.
        :param up: the direction taken as up for the cross section, defaulting to +Z.
        :return: the mesh data.
        :raises ValueError: if `up` is parallel to the segment, leaving the cross section undetermined.
        """
        ...

    @staticmethod
    def stanford_bunny_res4() -> MeshData3:
        """
        Load the Stanford bunny embedded in the binary at resolution 4, with 453 points and 948 faces.

        :return: the mesh data.
        """
        ...

    @staticmethod
    def stanford_bunny_res3() -> MeshData3:
        """
        Load the Stanford bunny embedded in the binary at resolution 3, with 1889 points and 3851 faces.

        :return: the mesh data.
        """
        ...

    @staticmethod
    def stanford_bunny_res2() -> MeshData3:
        """
        Load the Stanford bunny embedded in the binary at resolution 2.

        :return: the mesh data.
        """
        ...

    def cloned(self) -> MeshData3:
        """
        Create a copy of this mesh data.
        """
        ...

    @staticmethod
    def empty() -> MeshData3:
        """
        Create mesh data with no points, no faces, and no attributes, as a starting point for building one up with
        `push_point` and `push_face`.

        :return: empty mesh data.
        """
        ...

    @property
    def is_empty(self) -> bool:
        """ Whether the mesh data holds no points and no faces. """
        ...

    @property
    def point_count(self) -> int:
        """ The number of points. """
        ...

    @property
    def face_count(self) -> int:
        """ The number of faces. """
        ...

    def push_point(self, point: Point3) -> int:
        """
        Add a point to the end of the point buffer and return its index, so it can be fed straight into a face.

        :param point: the position to add.
        :return: the index of the new point.
        :raises ValueError: if the mesh carries per-point attributes, since there would be no value to give them for
            the new point. Remove them first, or build the point buffer before attaching attributes.
        """
        ...

    def push_face(self, face: Tuple[int, int, int]) -> int:
        """
        Add a face to the end of the face buffer and return its index.

        :param face: three indices into the point buffer, each of which must refer to a point which exists.
        :return: the index of the new face.
        :raises ValueError: if any index is out of range, or if the mesh carries per-face attributes.
        """
        ...

    def set_point(self, index: int, point: Point3):
        """
        Move a point to a new position. Nothing else is touched: a stored normal at this point is not recomputed and
        will be stale if the surrounding geometry changed meaningfully.

        :param index: the point to move.
        :param point: its new position.
        :raises ValueError: if the index is out of range.
        """
        ...

    def set_face(self, index: int, face: Tuple[int, int, int]):
        """
        Replace a face with a different triple of point indices.

        :param index: the face to replace.
        :param face: three indices into the point buffer, each of which must refer to a point which exists.
        :raises ValueError: if the face index or any point index is out of range.
        """
        ...

    def remove_point(self, index: int):
        """
        Remove a point, along with every face which references it. Attribute values are carried through for both
        domains.

        Removal is ordered rather than a swap, so **every point index above the one removed shifts down by one**, and
        any index held above it is invalidated. Face indices shift too, wherever a face was dropped.

        :param index: the point to remove.
        :raises ValueError: if the index is out of range.
        """
        ...

    def remove_face(self, index: int):
        """
        Remove a face, leaving the points alone. Points which the removed face was the last to reference become
        orphans, which is a legal state for this type, and nothing renumbers them. Face indices above the one removed
        shift down by one.

        :param index: the face to remove.
        :raises ValueError: if the index is out of range.
        """
        ...

    def compute_point_normals(self) -> NDArray[float]:
        """
        Compute a smoothed normal for every point by averaging the normals of the faces which touch it, weighted by
        the interior angle of that face at that point.

        Unlike the `Mesh3` method of the same name, this is not cached, because this is the editable type.

        :return: a numpy array of shape (n, 3) containing one unit normal per point.
        :raises ValueError: if any point has no well-defined normal.
        """
        ...

    def compute_face_normals(self) -> NDArray[float]:
        """
        Compute the unit normal of every face.

        :return: a numpy array of shape (m, 3).
        :raises ValueError: if any face is degenerate and so has no well-defined normal.
        """
        ...

    def compute_face_areas(self) -> NDArray[float]:
        """
        Compute the area of every face.

        :return: a numpy array of shape (m,).
        """
        ...

    def compute_face_centers(self) -> NDArray[float]:
        """
        Compute the centroid of every face, which is the mean of its three points.

        :return: a numpy array of shape (m, 3).
        """
        ...

    def extract_subset_faces(self, face_mask: IndexMask) -> MeshData3:
        """
        Create new mesh data from the faces selected by a mask. Points which no surviving face references are dropped
        and the remaining ones are renumbered. Every attribute is carried through.

        :param face_mask: a mask over the faces, which must have the same length as the face count.
        :return: new mesh data containing only the selected faces.
        :raises ValueError: if the mask length does not match the face count.
        """
        ...

    def extract_subset_points(self, point_mask: IndexMask) -> MeshData3:
        """
        Create new mesh data from the points selected by a mask. A face survives only if all three of its points do.
        Every attribute is carried through.

        :param point_mask: a mask over the points, which must have the same length as the point count.
        :return: new mesh data containing only the selected points.
        :raises ValueError: if the mask length does not match the point count.
        """
        ...

    def compute_unique_point_mask(self, face_mask: IndexMask) -> IndexMask:
        """
        Compute the mask of points which are referenced by at least one of the faces selected by `face_mask`.

        :param face_mask: a mask over the faces.
        :return: a mask whose length is the point count.
        :raises ValueError: if the mask length does not match the face count.
        """
        ...

    def compute_unique_face_mask(self, point_mask: IndexMask) -> IndexMask:
        """
        Compute the mask of faces whose three points are all selected by `point_mask`.

        :param point_mask: a mask over the points.
        :return: a mask whose length is the face count.
        :raises ValueError: if the mask length does not match the point count.
        """
        ...

    def __len__(self) -> int:
        ...

    def __repr__(self) -> str:
        ...


class RowPointsScan3:
    """
    A scan whose points are grouped into the rows produced by a rasterizing sensor. This is the in-memory form of a
    `.tcrpf3` file.

    Use this type to read and write the row structure. To process the geometry, load the file as `PointCloud3` or
    `Mesh3`, which applies thinning and, for a mesh, row-strip triangulation.
    """

    @staticmethod
    def from_rows(
        rows: list[NDArray[float]],
        ordinals: NDArray[numpy.uint32],
        row_pitch: float,
        *,
        columns: list[NDArray[numpy.uint32]] | None = None,
        col_pitch: float | None = None,
        along: str = "x",
        name: str | None = None,
        metadata: dict[str, bool | int | float | str | bytes] | None = None,
    ) -> RowPointsScan3:
        """
        Build a scan from its rows.

        Each row is an (n, 3) point array with an ordinal that records its position in the sensor sweep. Ordinals
        must strictly increase. A skipped row leaves an ordinal gap instead of causing later rows to be renumbered.

        :param rows: one (n, 3) float64 array of points per row.
        :param ordinals: a (rows,) uint32 array giving each row's position in the sweep.
        :param row_pitch: the nominal distance between consecutive row ordinals.
        :param columns: one (n,) uint32 array per row of each point's index across the row, if the sensor has one.
        :param col_pitch: the nominal spacing between points along a row, if it is known.
        :param along: which world axis varies along a row, "x" (the default) or "y".
        :param name: an optional identifier, preserved through a round trip.
        :param metadata: additional scan data, stored without interpretation.
        :return: the scan, ready to be written.
        """
        ...

    @staticmethod
    def read(path: str | Path) -> RowPointsScan3:
        """
        Read a scan from a `.tcrpf3` file, without thinning or meshing it.

        :param path: the path to the tcrpf3 file.
        :return: the scan as it was written.
        """
        ...

    def write(self, path: str | Path, tol: float) -> None:
        """
        Write the scan to a `.tcrpf3` file.

        `tol` is the maximum round-trip position error for any point, in the coordinate units. The format uses the
        narrowest storage width that guarantees this tolerance, so a looser `tol` produces a smaller file. When
        studying the source data's quantization, set `tol` well below that quantization to make storage error
        negligible.

        :param path: the path to write to, which is overwritten if it exists.
        :param tol: the largest acceptable round-trip position error for any point.
        """
        ...

    @property
    def row_count(self) -> int:
        """
        The number of rows in the scan.
        """
        ...

    @property
    def point_count(self) -> int:
        """
        The total number of points across every row.
        """
        ...

    @property
    def row_pitch(self) -> float:
        """
        The nominal distance between consecutive row ordinals.
        """
        ...

    @property
    def col_pitch(self) -> float | None:
        """
        The nominal spacing between points along a row, if the scan records one.
        """
        ...

    @property
    def along(self) -> str:
        """
        Which world axis varies along a row, "x" or "y".
        """
        ...

    @property
    def name(self) -> str | None:
        """
        The scan's name, if it has one.
        """
        ...

    @property
    def ordinals(self) -> NDArray[numpy.uint32]:
        """
        Each row's position in the sensor's sweep, as a (rows,) array of dtype uint32.
        """
        ...

    @property
    def metadata(self) -> dict[str, bool | int | float | str | bytes]:
        """
        Additional scan data recorded by the writer.

        Row pitch, column pitch, and the along axis are exposed through attributes with those names and do not
        appear in this dictionary.
        """
        ...

    def row(self, index: int) -> NDArray[float]:
        """
        The points of one row, as an (n, 3) array of dtype float64.

        :param index: the row's position in the scan, independent of its ordinal.
        :return: the row's points.
        """
        ...

    def row_columns(self, index: int) -> NDArray[numpy.uint32] | None:
        """
        The column indices of one row, or None if the scan has no column indices.

        :param index: the row's position in the scan, independent of its ordinal.
        :return: the row's column indices, as an (n,) array of dtype uint32.
        """
        ...


class PointCloud3:
    """
    A 3D point cloud: a buffer of points and the per-point attributes attached to them.

    Spatial queries (`estimate_normals`, the `overlap_*` pair) are backed by a k-d tree which is built the first
    time one is needed and then reused. Any method which changes the points discards it, so the tree can never
    answer from stale positions. Building it is not free on a large cloud, so a cloud you only load, filter and
    save never pays for one.

    Attributes are carried through serialization, so a PLY loaded here keeps every property the file declared.
    """

    def __init__(self, points: NDArray[float]):
        """
        Create point data from a point buffer.

        :param points: a numpy array of shape (n, 3) and dtype float64 with the point positions.
        """
        ...

    @staticmethod
    def empty() -> PointCloud3:
        """
        Create an empty point cloud, with no points and no attributes.
        """
        ...

    @staticmethod
    def load_ply(path: str | Path) -> PointCloud3:
        """
        Load a point cloud from a PLY file, preserving every property the file carries.

        A file which declares faces is refused, because it is a mesh and loading it here would discard the
        connectivity. Use `MeshData3.load_ply` for those.

        :param path: the path to the PLY file.
        :return: the loaded point data.
        """
        ...

    @staticmethod
    def load_pcd(
            path: str | Path,
            *,
            invalid_normals: Literal["error", "drop_points", "drop_normals"] = "error",
    ) -> PointCloud3:
        """
        Load a point cloud from a PCD file, the Point Cloud Library's format, preserving every field the file carries.

        This method reads all three payload encodings: `ascii`, `binary`, and `binary_compressed`. It drops points
        whose position is not finite because PCL marks the invalid cells of an organized cloud with NaN positions,
        and a `PointCloud3` has no grid to hold them in. The method does not apply the file's `VIEWPOINT`, so the
        points stay in their stored frame.

        `normal_x`, `normal_y`, and `normal_z` become `point_normals`. The `rgb` or `rgba` field becomes
        `point_colors`, with any alpha discarded. Every other field is carried as an open attribute under its own
        name. A field with more than one value per point is split into `name_0`, `name_1`, and so on. Integer fields
        become labels when every value fits in an unsigned 32-bit integer. The method refuses a 64-bit integer that
        a double cannot represent exactly rather than rounding it.

        :param path: the path to the PCD file.
        :param invalid_normals: how to handle a point whose position is finite but whose normal has a non-finite
            component or zero length, such as the NaN normals PCL's normal estimation writes for points with too few
            neighbors. `"error"` refuses the file, `"drop_points"` removes those points along with all their
            attributes, and `"drop_normals"` keeps every point but discards the normals of the whole cloud.
        :return: the loaded point data.
        """
        ...

    @staticmethod
    def load_tc_row_points(
        path: str | Path,
        take_every: int = 1,
        look_scale: float | None = None,
        weight_scale: float | None = None,
        max_move: float | None = None,
    ) -> PointCloud3:
        """
        Read a `.tcrpf3` row-organized point file.

        The load keywords mean what they do for `load_lptf3`:

        * If `take_every` is 1 (the default) and no smoothing parameters are given, every point is loaded.
        * If `take_every` is greater than 1, the scan is thinned to approximately one point per N row pitches in
          both directions, producing approximately square spacing.
        * If `look_scale`, `weight_scale`, and `max_move` are all given, a Gaussian smoothing filter is applied
          after thinning and uses the discarded full-resolution points. These three parameters form an
          all-or-nothing group.

        :param path: the path to the tcrpf3 file.
        :param take_every: thin to approximately one point per N row pitches.
        :param look_scale: the smoothing neighborhood size, as a multiple of the row spacing.
        :param weight_scale: the Gaussian-weight sigma, as a fraction of the look distance.
        :param max_move: the maximum smoothing displacement, in the file's length units.
        :return: the loaded point data.
        """
        ...

    def save_ply(self, path: str | Path, binary: bool = True):
        """
        Write this point cloud to a PLY file, preserving every attribute it carries.

        :param path: the path to write to, which is overwritten if it exists.
        :param binary: write a binary payload rather than ascii.
        """
        ...

    @staticmethod
    def load_lptf3(
        path: str | Path,
        take_every: int = 1,
        look_scale: float | None = None,
        weight_scale: float | None = None,
        max_move: float | None = None,
    ) -> PointCloud3:
        """
        Read a LPTF3 laser profile scan as a point cloud, keeping every measured point.

        If the file has a color channel it is expanded to grayscale and stored as `point_colors`. The channel is a
        single 8-bit laser return intensity, not a true color.

        The way the data is loaded is controlled by the keyword arguments:

        * If `take_every` is 1 (the default) and no smoothing parameters are given, every point is loaded.
        * If `take_every` is greater than 1, every Nth row is loaded.
        * If `look_scale`, `weight_scale`, and `max_move` are all given, a gaussian smoothing filter is applied.
          These three form an all-or-nothing group.

        :param path: the path to the LPTF3 file.
        :param take_every: load every Nth row.
        :param look_scale: the smoothing neighborhood size, as a multiple of the row spacing.
        :param weight_scale: the gaussian weight sigma, as a fraction of the look distance.
        :param max_move: the furthest a point may be moved by the smoothing, in the file's length units.
        :return: the loaded point data.
        """
        ...

    @property
    def points(self) -> NDArray[float]:
        """
        The point positions, as a numpy array of shape (n, 3) and dtype float64.
        """
        ...

    @property
    def point_normals(self) -> NDArray[float] | None:
        """
        The per-point unit normals as a numpy array of shape (n, 3) and dtype float64, or None if the cloud carries
        none.
        """
        ...

    @property
    def point_colors(self) -> NDArray[numpy.uint8] | None:
        """
        The per-point RGB colors as a numpy array of shape (n, 3) and dtype uint8, or None if the cloud carries none.
        """
        ...

    @property
    def point_stdev(self) -> NDArray[float] | None:
        """
        The per-point standard deviations as a numpy array of shape (n,) and dtype float64, or None if the cloud
        carries none. These are 1-sigma values in the cloud's own length units.
        """
        ...

    @property
    def point_flat(self) -> NDArray[float] | None:
        """
        The per-point flat coordinates as a numpy array of shape (n, 2) and dtype float64, or None if the cloud
        carries none. Each coordinate is a point's position in a flattened 2D chart of a surface, expressed in the
        cloud's own length units rather than as texture coordinates. A cloud projected onto a flattened reference
        surface can store each point's flat position here alongside its depth in a scalar attribute.
        """
        ...

    def set_point_normals(self, values: NDArray[float] | None = None):
        """
        Set or clear the per-point unit normals. Rows are normalized on the way in, and a row of zero length is an
        error.

        :param values: an array of shape (n, 3) matching the point count, or None to clear.
        """
        ...

    def set_point_colors(self, values: NDArray[numpy.uint8] | None = None):
        """
        Set or clear the per-point RGB colors.

        :param values: an array of shape (n, 3) and dtype uint8 matching the point count, or None to clear.
        """
        ...

    def set_point_stdev(self, values: NDArray[float] | None = None):
        """
        Set or clear the per-point standard deviations, which must be finite and non-negative.

        :param values: an array of shape (n,) matching the point count, or None to clear.
        """
        ...

    def set_point_flat(self, values: NDArray[float] | None = None):
        """
        Set or clear the per-point flat coordinates, which give each point's position in a flattened 2D chart of a
        surface in the cloud's own length units. See `Mesh3.set_point_flat`.

        :param values: an array of shape (n, 2) matching the point count, or None to clear.
        """
        ...

    def transform_in_place(self, iso: Iso3):
        """
        Transform the cloud in place by a rigid isometry. Stored normals and vector attributes are rotated with the
        geometry.

        :param iso: the isometry to apply.
        """
        ...

    def transform_copy(self, iso: Iso3) -> PointCloud3:
        """
        Return a copy of the cloud transformed by a rigid isometry, leaving this one unchanged.

        :param iso: the isometry to apply.
        :return: the transformed copy.
        """
        ...

    def scale_in_place(self, scale: float):
        """
        Scale the cloud in place about the origin by a uniform factor.

        Stored standard deviations are scaled with the geometry, since they are lengths in the cloud's own units. A
        negative factor mirrors the cloud, which negates the stored normals.

        :param scale: the factor to scale by, which must be finite and non-zero.
        """
        ...

    def scale_copy(self, scale: float) -> PointCloud3:
        """
        Return a copy of the cloud scaled about the origin by a uniform factor, leaving this one unchanged.

        :param scale: the factor to scale by, which must be finite and non-zero.
        :return: the scaled copy.
        """
        ...

    def append_in_place(self, other: PointCloud3):
        """
        Append another cloud onto the end of this one.

        Attributes are all-or-nothing: an attribute present on one side and absent on the other is an error. The
        append is validated before anything is modified, so a failure leaves this cloud untouched.

        :param other: the cloud to append.
        """
        ...

    def extract_subset_indices(self, indices: List[int]) -> PointCloud3:
        """
        Create a new cloud containing the points at the given indices, in the order given. Indices may repeat. Every
        attribute is carried through.

        :param indices: the points to take.
        :return: the new cloud.
        """
        ...

    def extract_subset_points(self, point_mask: IndexMask) -> PointCloud3:
        """
        Create a new cloud containing the points the mask selects, in their original order. Every attribute is
        carried through.

        :param point_mask: a mask whose length matches the point count.
        :return: the new cloud.
        """
        ...

    def reduce_by_voxel(self, voxel_size: float) -> PointCloud3:
        """
        Reduce the cloud onto a coarser grid, replacing the points in each voxel with a single averaged point.

        This *creates* new points rather than selecting existing ones, which is what distinguishes it from
        `sample_poisson_disk`. Averaging `n` measurements of a surface lowers their noise by `sqrt(n)`, so the result
        is smoother than the input, but its points are no longer measurements that were actually taken.

        Output points are voxel centroids rather than voxel centers, so two neighbouring output points can be closer
        together than `voxel_size`. There is no minimum spacing guarantee; use `sample_poisson_disk` if you need one.

        Attributes are each combined by a rule that suits them: normals are averaged and renormalized, standard
        deviations are propagated as the standard deviation of a mean, colors and scalars are averaged, and labels
        take the most common value in the voxel. Two attributes are added, readable through `voxel_coherence` and
        `voxel_count`.

        :param voxel_size: the edge length of the grid cells, which must be finite and positive.
        :return: the reduced cloud.
        :raises ValueError: if the voxel size is not positive and finite, or if the cloud already carries an
        attribute named `voxel_coherence` or `voxel_count`, which the reduction would otherwise overwrite.
        """
        ...

    @property
    def voxel_coherence(self) -> NDArray[float] | None:
        """
        How well the normals within each voxel agreed, as an `(n,)` float64 array in `[0, 1]`, or `None` on a cloud
        which is not the output of `reduce_by_voxel` or whose input carried no normals.

        Near 1 where a voxel's normals all pointed the same way, falling toward 0 where the voxel straddled an edge
        or a thin wall. A low value means the averaged point there is a blend of surfaces facing different
        directions, so this is a natural weight to apply when using a reduced cloud for fitting or alignment.
        """
        ...

    @property
    def voxel_count(self) -> NDArray[numpy.uint32] | None:
        """
        How many input points went into each output point, as an `(n,)` uint32 array, or `None` on a cloud which is
        not the output of `reduce_by_voxel`.

        Averaging `n` independent measurements lowers their noise by `sqrt(n)`, so this says how much each reduced
        point gained, and is useful as a weight in its own right.
        """
        ...

    def compute_aabb(self) -> Aabb3:
        """
        Compute the axis-aligned bounding box of the points.

        :return: the bounding box.
        """
        ...

    @property
    def point_count(self) -> int:
        """
        The number of points in the cloud. Same as `len(cloud)`.
        """
        ...

    @property
    def is_empty(self) -> bool:
        """
        Whether the cloud has no points.
        """
        ...

    def estimate_normals(
            self,
            must_match: NDArray[float] | None = None,
            radius: float | None = None,
            *,
            viewpoint: Iterable[float] | None = None,
            viewpoints: NDArray[float] | None = None,
            propagate_k: int | None = None,
    ) -> Tuple[NDArray[float], NDArray[float]]:
        """
        Estimate a normal at every point by fitting a plane to the neighbors within `radius`.

        A plane fit recovers an axis without a direction and cannot resolve the sign independently. Exactly one of
        `must_match`, `viewpoint`, `viewpoints`, or `propagate_k` must specify the normal orientation.

        `radius` is required despite its apparent default. It follows `must_match` because `must_match` was the only
        orientation method in the original API, and reordering the arguments would break existing positional calls.
        Pass `radius` by keyword when you do not supply `must_match`.

        * `must_match` gives one direction per point. Each estimated normal is flipped to agree with its direction.
        * `viewpoint` is a single position from which the surface was measured. A point cannot be seen from behind,
          so every normal is oriented toward this position. Use this option when the scan records its origin.
        * `viewpoints` is one position per point, for a scan taken while the sensor was moving.
        * `propagate_k` links each point to that many nearest neighbors and propagates orientation agreement outward
          from a seed. Use it for data without a known viewpoint. Twelve is a reasonable value. This method is a
          heuristic: it seeds each connected piece by orienting the topmost point upward, and an incorrect seed
          reverses the entire piece. It also assumes that sampling is fine relative to the rate of surface curvature;
          orientation becomes nearly arbitrary where this assumption does not hold.

        Points with fewer than three neighbors within the radius are given `+Z` at zero confidence.

        :param must_match: an `(n, 3)` array of directions, one per point, which the estimates are flipped to agree
        with.
        :param radius: the neighborhood radius used for the plane fit. Required, despite its default.
        :param viewpoint: a single `(3,)` position the surface was measured from.
        :param viewpoints: an `(n, 3)` array of positions, one per point.
        :param propagate_k: how many neighbors to link each point to when propagating agreement.
        :return: a tuple of an `(n, 3)` array of unit normals and an `(n,)` array of confidences in `[0, 1]`, where
        low confidence means the neighborhood was not plane-like, as on an edge or in a sparse region.
        :raises ValueError: if `radius` was left out, if the number of direction sources given is not exactly one, or
        if a per-point array is the wrong length.
        """
        ...

    def estimate_point_spacing(self) -> float:
        """
        The median distance from a point to its nearest neighbor.

        Use this value to select a voxel size for `reconstruct_surface`. A grid much finer than the point spacing
        provides no additional resolution and consumes memory in proportion to the cube of the size ratio. A much
        coarser grid discards available scan detail. The median prevents a few distant outliers from shifting the
        estimate, as they would shift the mean.

        :return: the median nearest neighbor distance, or 0.0 for a cloud of fewer than two points.
        """
        ...

    def reconstruct_surface(
            self,
            voxel_size: float,
            *,
            band_width: float = 2.0,
            normal_radius: float | None = None,
            viewpoint: Iterable[float] | None = None,
            viewpoints: NDArray[float] | None = None,
            propagate_k: int | None = None,
            min_normal_confidence: float = 0.0,
            repair: RepairOpts | None = None,
            patch_filter: PatchFilter | None = None,
            smooth_iterations: int = 0,
    ) -> Tuple[MeshData3, ReconstructReport3]:
        """
        Reconstruct triangle-mesh data from this cloud.

        This method creates a signed distance field by averaging each point's tangent plane over a weighted
        neighborhood. It samples the field onto a narrow band of voxels around the points and extracts the surface
        where the field crosses zero. It then repairs the raw triangles into a manifold mesh and optionally filters
        and smooths the result. These operations work directly on point and face buffers.

        ### Why the result is `MeshData3`

        Reconstruction does not query a bounding volume hierarchy. Building the hierarchy for more than half a
        million triangles takes longer than all other reconstruction stages combined, so this method returns
        unaccelerated `MeshData3`. This also avoids building an unused hierarchy when the caller only writes the
        result to a file or continues processing its buffers.

        Call `result.to_mesh(is_solid=...)` when you need closest-point queries, ray casts, or deviation measurement.
        The caller must select `is_solid` because reconstruction cannot determine whether the result encloses a
        volume.

        ### What the result promises

        The surface is not closed, and the API makes no claim that it is. A scan sees one side of an object, so
        reconstruction stops where the data stops and does not generate the missing surface.

        Vertices lie near the measured points and are not necessarily coincident with them. Averaging reduces
        measurement noise, but this method is unsuitable when every result vertex must be an actual measurement.

        ### What to expect from it

        Measured against the primitives the clouds were sampled from, at a voxel the same size as the point spacing:

        | Shape | Reference to result | Result to reference | Pieces |
        |---|---|---|---|
        | Sphere | 0.04 voxels | 0.04 voxels | 1 |
        | Cylinder | 0.32 voxels | 0.45 voxels | 28 |
        | Box | 0.43 voxels | 0.93 voxels | 9 |

        Smooth shapes reconstruct accurately. The field rounds sharp edges across its width, which moves the surface
        and can separate it where the rounding pulls away from both faces. The resulting pieces represent valid
        surface regions, so use `patch_filter` carefully.

        ### Normals

        Leave `normal_radius` unset to use the cloud's existing normals, which must be present and oriented. Set
        `normal_radius` to estimate normals. In that case, exactly one of `viewpoint`, `viewpoints`, or `propagate_k`
        must specify their orientation. See `estimate_normals` for details about each option.

        An incorrectly oriented normal creates a region with the wrong field sign and a surface bubble in the mesh.
        Reversing every normal turns the entire result inside out.

        :param voxel_size: the grid spacing, in the units of the cloud, which sets the result resolution. It should
        be at least the point spacing; see `estimate_point_spacing`.
        :param band_width: how far the field reaches, in voxels. Must be at least 1.75, because a cell holding a
        piece of surface has corners up to `sqrt(3)` voxels away from it and is left out if one of them was never
        evaluated. Larger values smooth more and cost more.
        :param normal_radius: the neighborhood radius for estimating normals, or `None` to use the cloud's existing
        normals.
        :param viewpoint: a single `(3,)` position the surface was measured from.
        :param viewpoints: an `(n, 3)` array of positions, one per point.
        :param propagate_k: how many neighbors to link each point to when propagating agreement.
        :param min_normal_confidence: points whose normal confidence falls below this are left out of the field
        entirely. A neighborhood too sparse to define a plane receives an arbitrary normal with zero confidence,
        which can otherwise add an incorrectly signed contribution to the field. Zero keeps all points. This option
        applies only when normals are estimated.
        :param repair: the repair passes to run over the raw triangles. `None` runs
        `RepairOpts.assuming_oriented_edges()`, which omits two passes made unnecessary by this extraction. Together,
        these passes account for most of the repair cost. Pass `RepairOpts()` to run the full set, or
        `RepairOpts.none()` to disable every pass, which can leave a nonmanifold mesh.
        :param patch_filter: the connected patches to keep, or `None` to keep all patches. Use this option carefully
        on shapes with sharp edges. A cylinder that reconstructs into 28 valid pieces is within 0.32 voxels of the
        original as a whole. `PatchFilter.keep_largest()` removes a cap and increases that distance to 8.86 voxels.
        Prefer a filter that defines debris explicitly, such as a minimum face count or area fraction, and compare
        the patch count with the expected part geometry.
        :param smooth_iterations: how many smoothing passes to run at the end. Zero leaves the surface as
        extracted.
        :return: a tuple of the unaccelerated mesh data and a report of what each stage did.
        :raises ValueError: if the voxel size is not positive and finite, the band width is below 1.75, the cloud is
        empty, the cloud has no normals when estimation is disabled, the confidence threshold removes all points,
        or the field and grid produce no surface.
        """
        ...

    def sample_poisson_disk(self, radius: float) -> List[int]:
        """
        Poisson disk sample the cloud, returning the indices of a subset of points no two of which are closer
        together than `radius`.

        :param radius: the minimum spacing between sampled points.
        :return: the indices of the sampled points.
        """
        ...

    def extract_poisson_sample(self, radius: float) -> PointCloud3:
        """
        Poisson disk sample the cloud and return the result as a new cloud, carrying attributes across.

        :param radius: the minimum spacing between sampled points.
        :return: the sampled cloud.
        """
        ...

    def overlap_points_by_reciprocity(self, other: PointCloud3, max_distance: float) -> List[int]:
        """
        Find the indices of points in this cloud which overlap another cloud, by checking that the closest point
        in each direction agrees.

        For each point `p_this`, the closest point in `other` is found, and then the closest point back in this
        cloud. Where the two clouds cover the same surface those agree, so `p_this` counts as overlapping when the
        round trip lands within `max_distance`.

        :param other: the cloud to check against.
        :param max_distance: how far the round trip may land from the original point.
        :return: the indices of the overlapping points.
        """
        ...

    def overlap_mesh_by_reciprocity(self, mesh: Mesh3, max_distance: float) -> List[int]:
        """
        Find the indices of points in this cloud which overlap a mesh, by checking that the closest point in each
        direction agrees.

        :param mesh: the mesh to check against.
        :param max_distance: how far the round trip may land from the original point.
        :return: the indices of the overlapping points.
        """
        ...

    def cloned(self) -> PointCloud3:
        """
        Create a copy of this point data.
        """
        ...

    def __len__(self) -> int:
        ...

    def __repr__(self) -> str:
        ...


class ReconstructReport3:
    """
    What a `PointCloud3.reconstruct_surface` call did at each stage.

    The report helps diagnose reconstruction problems. A `components` value greater than one indicates that normal
    orientation required a separate seed guess in multiple regions. A large `cells_skipped_unknown` value next to a
    small `cells_visited` value indicates that the band was too thin to contain the surface.
    """

    @property
    def points_used(self) -> int:
        """
        Points that contributed to the field after confidence filtering.
        """
        ...

    @property
    def points_dropped(self) -> int:
        """
        Points left out for falling below the confidence threshold.
        """
        ...

    @property
    def active_blocks(self) -> int:
        """
        Blocks of voxels the band covered.
        """
        ...

    @property
    def known_voxels(self) -> int:
        """
        Voxels the field wrote a value into.
        """
        ...

    @property
    def cells_visited(self) -> int:
        """
        Cells triangulated after all eight corners were evaluated.
        """
        ...

    @property
    def cells_skipped_unknown(self) -> int:
        """
        Cells omitted because they touch an unsupported voxel at the edge of the band.
        """
        ...

    @property
    def normals_flipped(self) -> int | None:
        """
        How many normals the orientation pass reversed, or `None` when the cloud arrived with its own normals.
        """
        ...

    @property
    def components(self) -> int | None:
        """
        The number of connected pieces that propagation seeded independently, or `None` when directions came from a
        viewpoint or the cloud's existing normals.

        A value greater than one is a warning. Each piece starts from a guessed orientation, and an incorrect guess
        reverses the entire piece.
        """
        ...

    @property
    def raw_vertices(self) -> int:
        """
        Vertices produced by extraction before repair.
        """
        ...

    @property
    def raw_faces(self) -> int:
        """
        Faces produced by extraction before repair.
        """
        ...

    @property
    def repair(self) -> RepairReport | None:
        """
        What the repair passes changed, or `None` when every pass was turned off.
        """
        ...

    @property
    def faces(self) -> int:
        """
        Faces in the returned mesh.
        """
        ...


class RepairOpts:
    """
    Which repair passes to attempt when building a `HalfEdgeMesh3` from measured data.

    Every pass defaults to on, which is what scan data normally wants. Each one discards or alters measured geometry,
    so what a repair actually had to do is reported back through `HalfEdgeMesh3.repair_report` rather than being
    silently absorbed.
    """

    def __init__(
            self,
            *,
            drop_degenerate: bool = True,
            drop_duplicate_faces: bool = True,
            resolve_nonmanifold_edges: bool = True,
            split_bowtie_vertices: bool = True,
            orient_consistently: bool = True,
            drop_isolated_vertices: bool = True,
    ):
        """
        Create a repair option set. All arguments are keyword-only.

        :param drop_degenerate: drop faces which repeat a vertex or enclose no area.
        :param drop_duplicate_faces: drop faces which repeat a triangle already present, in either winding.
        :param resolve_nonmanifold_edges: drop faces until no edge is shared by more than two of them.
        :param split_bowtie_vertices: split a vertex whose incident faces form more than one fan into one vertex per
            fan.
        :param orient_consistently: flip faces so that every face in a connected component agrees on which side is out.
        :param drop_isolated_vertices: drop points which no surviving face references.
        """
        ...

    @staticmethod
    def assuming_oriented_edges() -> RepairOpts:
        """
        Create an option set with every pass except the two that repair edge topology. Use it only for input known to
        have each edge shared by at most two faces and each face wound consistently with its neighbors.

        `PointCloud3.reconstruct_surface` uses this preset when no repair options are given. A mesh extracted from a
        scalar field satisfies the condition by construction, so `resolve_nonmanifold_edges` and
        `orient_consistently` search for defects that cannot occur. On a reconstruction of 100,000 points, these two
        passes account for 83 percent of a full repair, while the full repair accounts for 80 percent of the total
        reconstruction cost.

        The preset still removes degenerate and duplicate faces, splits bowtie vertices, and removes isolated points
        because the condition does not prevent these defects. A field value of exactly zero at a grid corner places
        two vertices at the same position; a reconstructed box contained 2,518 resulting zero-area faces. Marching
        cubes also does not guarantee vertex topology, and a reconstructed cylinder contained 123 bowtie vertices.

        The preset does not verify the condition. A mesh with a folded or non-orientable region retains the fold. Use
        the default constructor when the input's provenance is unknown.

        :return: the new option set.
        """
        ...

    @staticmethod
    def none() -> RepairOpts:
        """
        Create an option set with every pass disabled, as a base for turning on only what you want.

        :return: the new option set.
        """
        ...

    @property
    def drop_degenerate(self) -> bool: ...

    @property
    def drop_duplicate_faces(self) -> bool: ...

    @property
    def resolve_nonmanifold_edges(self) -> bool: ...

    @property
    def split_bowtie_vertices(self) -> bool: ...

    @property
    def orient_consistently(self) -> bool: ...

    @property
    def drop_isolated_vertices(self) -> bool: ...

    def __repr__(self) -> str:
        ...


class RepairReport:
    """
    An account of everything a repair changed.

    Every field counts measured data that was altered or discarded, so a caller can decide whether the result is still
    worth trusting. `is_clean` is the quick check that nothing happened at all.
    """

    @property
    def degenerate_removed(self) -> int: ...

    @property
    def duplicate_faces_removed(self) -> int: ...

    @property
    def nonmanifold_edges(self) -> int: ...

    @property
    def faces_dropped_at_nonmanifold(self) -> int: ...

    @property
    def faces_dropped_for_orientation(self) -> int: ...

    @property
    def bowtie_vertices_split(self) -> int: ...

    @property
    def points_added_by_splitting(self) -> int: ...

    @property
    def faces_reoriented(self) -> int: ...

    @property
    def nonorientable_components(self) -> int: ...

    @property
    def faces_rejected_by_ingest(self) -> int: ...

    @property
    def is_clean(self) -> bool:
        """
        Whether the repair had to change anything at all.

        :return: True if every counter is zero.
        """
        ...

    def __repr__(self) -> str:
        ...


class DecimateOpts:
    """
    How guaranteed decimation should behave.

    The tolerance is a genuine two-sided bound over the surfaces, not just at sampled points or at the original
    vertices: no part of the result strays further than `tol` from the original, and no part of the original is left
    further than `tol` from the result. The bound holds across repeated runs on the same `HalfEdgeMesh3` rather than
    per call.
    """

    def __init__(
            self,
            tol: float,
            *,
            face_count: int | None = None,
            ratio: float | None = None,
            max_normal_deviation: float | None = None,
            min_aspect: float | None = None,
            lock_boundary: bool | None = None,
            boundary_tol: float | None = None,
            placement: Literal["optimal", "midpoint", "endpoint"] | None = None,
            quadric: Literal["triangle", "probabilistic"] | None = None,
            error_method: Literal["contraction", "affine_face_map", "projected_overlay"] | None = None,
    ):
        """
        Create a decimation option set. Everything but the tolerance is keyword-only and optional.

        :param tol: the farthest the surface may move from the original, in the mesh's own units.
        :param face_count: stop once the mesh is down to this many faces, or sooner if the tolerance refuses
            everything. Mutually exclusive with `ratio`; supplying neither runs to the tolerance.
        :param ratio: stop at this fraction of the starting face count, in (0, 1]. Mutually exclusive with
            `face_count`.
        :param max_normal_deviation: the most a face normal may rotate in a collapse, in radians.
        :param min_aspect: the worst triangle aspect ratio a collapse may produce, where 0 is degenerate and 1 is
            equilateral.
        :param lock_boundary: whether the mesh outline is held fixed. Defaults to True, which preserves the outline of
            an open mesh at the cost of some reduction near it.
        :param boundary_tol: a separate, usually tighter tolerance budget for boundary vertices.
        :param placement: where the surviving vertex of a collapse goes. `"optimal"` minimizes the quadric and gives
            the most reduction; `"endpoint"` keeps every surviving point one that was actually measured.
        :param quadric: which quadric orders the queue. `"probabilistic"` is more stable on noisy input.
        :param error_method: how the error volume's growth is worked out. `"projected_overlay"` is the default and the
            only one usable at a metrologist's tolerance; the other two are kept for cross-checking.
        """
        ...

    @property
    def tol(self) -> float: ...

    @property
    def face_count(self) -> int | None: ...

    @property
    def ratio(self) -> float | None: ...

    @property
    def max_normal_deviation(self) -> float: ...

    @property
    def min_aspect(self) -> float: ...

    @property
    def lock_boundary(self) -> bool: ...

    @property
    def boundary_tol(self) -> float | None: ...

    @property
    def placement(self) -> Literal["optimal", "midpoint", "endpoint"]: ...

    @property
    def quadric(self) -> Literal["triangle", "probabilistic"]: ...

    @property
    def error_method(self) -> Literal["contraction", "affine_face_map", "projected_overlay"]: ...

    def __repr__(self) -> str:
        ...


class BestEffortOpts:
    """
    How best-effort decimation should behave.

    Faster and considerably more aggressive than the guaranteed path, and `tol` is an estimate which the result
    routinely exceeds rather than a bound. It holds every *original vertex* inside the tolerance and says nothing about
    the surface between them. Use it for display meshes and for geometry which scaffolds a measurement rather than
    carrying one.
    """

    def __init__(
            self,
            tol: float,
            *,
            face_count: int | None = None,
            ratio: float | None = None,
            max_normal_deviation: float | None = None,
            min_aspect: float | None = None,
            lock_boundary: bool | None = None,
            placement: Literal["optimal", "midpoint", "endpoint"] | None = None,
            quadric: Literal["triangle", "probabilistic"] | None = None,
    ):
        """
        Create a best-effort decimation option set. Everything but the tolerance is keyword-only and optional.

        :param tol: how far an original vertex may end up from the result, in the mesh's own units. Set this loose,
            around half the mesh's edge length or more; set tight it stops meaning much.
        :param face_count: stop once the mesh is down to this many faces. Mutually exclusive with `ratio`.
        :param ratio: stop at this fraction of the starting face count, in (0, 1]. Mutually exclusive with
            `face_count`.
        :param max_normal_deviation: the most a face normal may rotate in a collapse, in radians.
        :param min_aspect: the worst triangle aspect ratio a collapse may produce.
        :param lock_boundary: whether the mesh outline is held fixed. Defaults to True.
        :param placement: where the surviving vertex of a collapse goes.
        :param quadric: which quadric orders the queue and decides the collapse.
        """
        ...

    @property
    def tol(self) -> float: ...

    @property
    def face_count(self) -> int | None: ...

    @property
    def ratio(self) -> float | None: ...

    @property
    def max_normal_deviation(self) -> float: ...

    @property
    def min_aspect(self) -> float: ...

    @property
    def lock_boundary(self) -> bool: ...

    @property
    def placement(self) -> Literal["optimal", "midpoint", "endpoint"]: ...

    @property
    def quadric(self) -> Literal["triangle", "probabilistic"]: ...

    def __repr__(self) -> str:
        ...


class DecimateStats:
    """
    Counts of the work a decimation run did and why it refused what it refused.

    These exist to make optimization decisions from measurement rather than from argument. The veto counters say which
    test is actually binding. A veto is counted at the point it fires and testing stops there, so these are counts of
    decisions rather than of how many tests each candidate would have failed.
    """

    @property
    def evaluations(self) -> int: ...

    @property
    def acceptance_tests(self) -> int: ...

    @property
    def veto_normal(self) -> int: ...

    @property
    def veto_aspect(self) -> int: ...

    @property
    def veto_degenerate(self) -> int: ...

    @property
    def veto_error(self) -> int: ...

    @property
    def method_not_applicable(self) -> int: ...

    @property
    def vetoes(self) -> int:
        """
        Every veto, however it fired.

        :return: the summed veto counters.
        """
        ...

    def __repr__(self) -> str:
        ...


class DecimateReport:
    """
    What a decimation run did.
    """

    @property
    def collapses(self) -> int: ...

    @property
    def faces_before(self) -> int: ...

    @property
    def faces_after(self) -> int: ...

    @property
    def stats(self) -> DecimateStats: ...

    @property
    def ratio(self) -> float:
        """
        The fraction of the starting face count which survived.

        :return: `faces_after / faces_before`.
        """
        ...

    def __repr__(self) -> str:
        ...


class HalfEdgeMesh3:
    """
    A half-edge representation of a triangle mesh, which is what topology edits are driven through.

    Reach for this when an operation needs to navigate topology, such as decimation or smoothing. `Mesh3` remains the
    right type for geometric queries, since it carries a BVH and this does not. Neither direction carries attributes
    or `is_solid`, because this structure has nowhere to put them.

    This object is pinned to the thread which created it, because the underlying structure cannot be shared between
    threads. Touching it from another thread raises. Convert with `to_mesh` first if the result is needed elsewhere.
    """

    def __init__(self, mesh: Mesh3, *, repair: RepairOpts | None = None):
        """
        Build a half-edge structure from a mesh.

        :param mesh: the mesh to build from.
        :param repair: if given, repair whatever topology the structure will not accept, recording what had to change
            in `repair_report`. If omitted, the build is strict and fails on the first element it will not accept, which
            is appropriate only when the mesh is known to be clean. Measured data is routinely non-manifold and should
            supply this.
        """
        ...

    @property
    def repair_report(self) -> RepairReport:
        """
        What the repairing constructor had to change, or an empty report if none was requested.
        """
        ...

    @property
    def vertex_count(self) -> int:
        """
        The number of vertices, including any which are deleted but not yet collected.
        """
        ...

    @property
    def face_count(self) -> int:
        """
        The number of faces, including any which are deleted but not yet collected.
        """
        ...

    @property
    def edge_count(self) -> int:
        """
        The number of edges, including any which are deleted but not yet collected.
        """
        ...

    @property
    def error_volume_is_current(self) -> bool:
        """
        Whether the decimation error volume still accounts for everything done to this mesh.

        False once `decimate_best_effort` has run, after which `decimate_guaranteed` refuses.
        """
        ...

    def decimate_guaranteed(self, opts: DecimateOpts) -> DecimateReport:
        """
        Decimate the mesh, keeping both surfaces within the tolerance of each other.

        The bound holds across repeated calls rather than per call: the error volume accumulates on this object, so
        several runs at a given tolerance land inside that tolerance rather than inside the sum of them.

        :param opts: how decimation should behave.
        :return: what the run did.
        :raises ValueError: if the options are invalid, or if `decimate_best_effort` has already run on this mesh. That
            path leaves the error volume describing less than what has happened to the surface, so a bound computed
            from it afterwards would not be one.
        """
        ...

    def decimate_best_effort(self, opts: BestEffortOpts) -> DecimateReport:
        """
        Decimate the mesh by estimated deviation rather than by a guaranteed bound.

        This invalidates the error volume, so `decimate_guaranteed` refuses afterwards on this object.

        :param opts: how decimation should behave.
        :return: what the run did.
        :raises ValueError: if the options are invalid.
        """
        ...

    def smooth(self, iterations: int = 1) -> None:
        """
        Smooth the mesh, fitting a plane to each vertex's one-ring and moving the vertex onto the average height of
        that ring.

        This moves measured points and is not bounded by any tolerance, so it changes the geometry rather than only the
        topology.

        :param iterations: how many passes to apply. Zero is a no-op.
        """
        ...

    def garbage_collect(self) -> None:
        """
        Discard elements marked deleted, compacting the structure.
        """
        ...

    def to_mesh(self, is_solid: bool = False) -> Mesh3:
        """
        Build a `Mesh3` from the current state.

        This compacts the structure first, so any index taken from it beforehand is invalid afterwards. Nothing is
        carried but geometry.

        :param is_solid: whether the result should answer distance queries as a solid.
        :return: the new mesh.
        :raises ValueError: if the structure has no faces left.
        """
        ...

    def __repr__(self) -> str:
        ...
