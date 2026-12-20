pub mod aabb2;
pub mod align2;
mod angles2;
mod arc2;
mod circle2;
mod composite_curve2;
mod cubic_spline2;
mod curve2;
mod curve_group2;
pub mod hull;
mod iso2;
mod line2;
mod polyline2;
mod segment2;

use crate::AngleDir;
use crate::AngleDir::Cw;
use crate::common::surface_point::SurfacePoint;
use crate::common::svd_basis::SvdBasis;
use crate::common::{PCoords, SPCoords, SurfacePointCollection};
use crate::na::SVector;
use nalgebra::UnitComplex;
use serde::{Deserialize, Serialize};
use std::ops;

pub type Point2 = nalgebra::Point2<f64>;
pub type Vector2 = nalgebra::Vector2<f64>;
pub type UnitVec2 = nalgebra::Unit<Vector2>;
pub type Iso2 = nalgebra::Isometry2<f64>;
pub type SvdBasis2 = SvdBasis<2>;
/// A half-infinite line in 2D space, starting at an origin and extending in a direction.
///
/// This is one of `engeom`'s 2D geometric primitives.
pub type Ray2 = crate::common::ray::Ray<2>;
pub type Align2 = crate::common::align::Alignment<UnitComplex<f64>, 2>;
pub type AlignOutcome2 = crate::common::align::AlignOutcome<UnitComplex<f64>, 2>;
pub type MultiOutcome2 = crate::common::align::MultiOutcome<UnitComplex<f64>, 2>;
pub type KdTree2 = crate::common::kd_tree::KdTree<2>;

/// A point in 2D space paired with a unit normal direction, representing a position on a
/// 1-manifold (line, curve, etc...) embedded in 2D space. Mathematically this is identical to a
/// parameterized line or ray with unit speed, but represents a different conceptual entity and so
/// has different semantics.
///
/// This is one of `engeom`'s 2D geometric primitives.
pub type SurfacePoint2 = SurfacePoint<2>;

pub use self::aabb2::Aabb2;
pub use self::angles2::{directed_angle, rot90, rot270, signed_angle};
pub use self::arc2::Arc2;
pub use self::circle2::{Circle2, CircleTangency};
pub use self::composite_curve2::*;
pub use self::cubic_spline2::CubicSpline2;
pub use self::curve_group2::CurveGroup2;
pub use self::curve2::Curve2;
pub use self::iso2::IsoExtensions2;
pub use self::line2::{Line2, LineOps2, intersect_lines, intersection_param};
pub use self::polyline2::{CurvePartitioner2, CurveStation2, Polyline2};
pub use self::segment2::Segment2;

/// This struct represents a position along a 1-manifold embedded in 2D space. Examples of such
/// manifolds are lines, line segments, circles, arcs, splines, etc...anything consisting of a
/// contiguous set of 2D points along a single linear dimension.
///
/// In 2D space, a 1-manifold that is infinitely long (such as a line) or is closed (such as a
/// circle) can divide space into two separate regions, and a single position on a 1-manifold
/// divides the local space in half. As a result, there is an additional feature of the
/// `Manifold1Pos2` to have a surface normal direction, indicating the direction of this
/// separation.  In conformance with the counterclockwise winding convention, the surface normal
/// direction of a manifold is to the right of its direction.
#[derive(Clone, Debug, Serialize, Deserialize)]
pub struct Manifold1Pos2 {
    /// The position of the point along the manifold length
    pub l: f64,

    /// The position of the point in full 2D cartesian space
    pub point: Point2,

    /// The direction of the positive manifold length in full 2D cartesian space at the current
    /// position. You can think of this vector as pointing in the direction of the point at
    /// `self.l + epsilon`
    pub direction: UnitVec2,

    /// The direction of the manifold surface normal in full 2D cartesian space at the current
    /// position. This should follow the counter-clockwise winding order convention, so for most
    /// manifolds this will be equivalent to `self.direction` rotated clockwise by 90 degrees.
    pub normal: UnitVec2,
}

impl Manifold1Pos2 {
    pub fn new(l: f64, point: Point2, direction: UnitVec2, normal: UnitVec2) -> Self {
        Self {
            l,
            point,
            direction,
            normal,
        }
    }

    /// Returns a surface point representing the position and surface normal of the manifold at
    /// this position. The surface point normal will be pointing to the right (clockwise) of the
    /// manifold direction.
    pub fn surface_point(&self) -> SurfacePoint2 {
        SurfacePoint2::new(self.point, self.normal)
    }

    /// Returns a line representing the tangent direction of the manifold at this position. The
    /// line direction has been normalized to unit length.
    pub fn direction_line(&self) -> Line2 {
        Line2::new(self.point, self.direction.into_inner())
    }

    /// Get the scalar projection of a position in 2D space onto the surface normal of the manifold
    /// at this position. A positive value means that the projection is to the outside of the
    /// manifold, a negative value means that it is to the inside. The surface normal is of unit
    /// length, so the scalar projection corresponds to a physical distance.
    ///
    /// # Arguments
    ///
    /// * `other`: A position to take the scalar projection of
    ///
    /// returns: f64
    pub fn normal_scalar_projection(&self, other: &impl PCoords<2>) -> f64 {
        self.normal.dot(&(other.coords() - self.point.coords))
    }

    /// Get the scalar projection of a position in 2D space onto the direction vector of the
    /// manifold at this position. A positive value means that the projection is in front of the
    /// position, a negative value means that it is behind. The direction vector is of unit length
    /// so the scalar projection corresponds to a physical distance.
    ///
    /// # Arguments
    ///
    /// * `other`: A position to take the scalar projection of
    ///
    /// returns: f64
    pub fn direction_scalar_project(&self, other: &impl PCoords<2>) -> f64 {
        self.direction.dot(&(other.coords() - self.point.coords))
    }
}

impl PCoords<2> for Manifold1Pos2 {
    fn coords(&self) -> SVector<f64, 2> {
        self.point.coords
    }
}

impl SPCoords<2> for Manifold1Pos2 {
    fn normal(&self) -> UnitVec2 {
        self.normal
    }
}

impl ops::Mul<SurfacePoint2> for Iso2 {
    type Output = SurfacePoint2;

    fn mul(self, rhs: SurfacePoint2) -> Self::Output {
        rhs.transformed_by(&self)
    }
}

impl ops::Mul<SurfacePoint2> for &Iso2 {
    type Output = SurfacePoint2;

    fn mul(self, rhs: SurfacePoint2) -> Self::Output {
        rhs.transformed_by(self)
    }
}

impl ops::Mul<&SurfacePoint2> for &Iso2 {
    type Output = SurfacePoint2;

    fn mul(self, rhs: &SurfacePoint2) -> Self::Output {
        rhs.transformed_by(self)
    }
}

impl ops::Mul<&SurfacePoint2> for Iso2 {
    type Output = SurfacePoint2;

    fn mul(self, rhs: &SurfacePoint2) -> Self::Output {
        rhs.transformed_by(&self)
    }
}

impl SurfacePointCollection<2> for &[SurfacePoint2] {
    fn clone_points(&self) -> Vec<Point2> {
        self.iter().map(|sp| sp.point).collect()
    }

    fn clone_normals(&self) -> Vec<UnitVec2> {
        self.iter().map(|sp| sp.normal).collect()
    }
}

impl SurfacePointCollection<2> for &Vec<SurfacePoint2> {
    fn clone_points(&self) -> Vec<Point2> {
        self.iter().map(|sp| sp.point).collect()
    }

    fn clone_normals(&self) -> Vec<UnitVec2> {
        self.iter().map(|sp| sp.normal).collect()
    }
}

impl LineOps2 for SurfacePoint2 {
    fn origin(&self) -> Point2 {
        self.point
    }

    fn dir(&self) -> Vector2 {
        self.normal.into_inner()
    }

    fn at(&self, t: f64) -> Point2 {
        self.at_distance(t)
    }

    fn orthogonal(&self) -> Vector2 {
        rot90(Cw) * self.normal.into_inner()
    }
}

impl SurfacePoint2 {
    /// Returns a new surface point shifted in the direction orthogonal to its normal (sideways) by
    /// the given distance. The direction of travel is the surface point's normal vector rotated by
    /// 90 degrees in the *clockwise* direction. If the normal is pointing up, a positive distance
    /// will move the point to the right, and a negative distance will move the point to the left.
    ///
    /// # Arguments
    ///
    /// * `distance`: the distance to shift the point
    ///
    /// returns: SurfacePoint<2>
    ///
    /// # Examples
    ///
    /// ```
    /// use approx::assert_relative_eq;
    /// use engeom::SurfacePoint2;
    ///
    /// let sp = SurfacePoint2::new_normalize([0.0, 0.0].into(), [0.0, 1.0].into());
    /// let shifted = sp.shifted_orthogonal(1.0);
    /// assert_relative_eq!(shifted.point, [1.0, 0.0].into(), epsilon = 1e-6);
    /// ```
    pub fn shifted_orthogonal(&self, distance: f64) -> Self {
        let shift = rot90(Cw) * self.normal.into_inner() * distance;
        Self::new(self.point + shift, self.normal)
    }

    /// Returns a new surface point with its normal vector rotated by the given angle. The angle is
    /// in radians and is measured counterclockwise from the positive x-axis. If the normal is
    /// pointing up, a positive angle will rotate it to the left, and a negative angle will rotate
    /// it to the right.
    ///
    /// # Arguments
    ///
    /// * `angle`: the angle to rotate the normal vector by
    ///
    /// returns: SurfacePoint<2>
    ///
    /// # Examples
    ///
    /// ```
    /// use approx::assert_relative_eq;
    /// use engeom::{SurfacePoint2, Vector2, UnitVec2};
    ///
    /// let sp = SurfacePoint2::new_normalize([0.0, 0.0].into(), [0.0, 1.0].into());
    /// let rotated = sp.normal_rotated(std::f64::consts::PI / 2.0);
    /// let expected = UnitVec2::new_normalize(Vector2::new(-1.0, 0.0));
    /// assert_relative_eq!(rotated.normal, expected, epsilon = 1e-6);
    /// ```
    pub fn normal_rotated(&self, angle: f64) -> Self {
        let n = Iso2::rotation(angle) * self.normal.into_inner();
        Self::new_normalize(self.point, n)
    }

    /// Returns a new surface point with its normal vector rotated by 90 degrees in the given
    /// direction. If the normal is pointing up, rotating it clockwise will make it point to the
    /// right, and rotating it counterclockwise will make it point to the left.
    ///
    /// # Arguments
    ///
    /// * `dir`: the direction to rotate the normal vector
    ///
    /// returns: SurfacePoint<2>
    ///
    /// # Examples
    ///
    /// ```
    /// use approx::assert_relative_eq;
    /// use engeom::{SurfacePoint2, AngleDir, Vector2, UnitVec2};
    ///
    /// let sp = SurfacePoint2::new_normalize([0.0, 0.0].into(), [0.0, 1.0].into());
    /// let rotated = sp.normal_rotated_90(AngleDir::Cw);
    /// let expected = UnitVec2::new_normalize(Vector2::new(1.0, 0.0));
    /// assert_relative_eq!(rotated.normal, expected, epsilon = 1e-6);
    /// ```
    pub fn normal_rotated_90(&self, dir: AngleDir) -> Self {
        Self::new_normalize(self.point, rot90(dir) * self.normal.into_inner())
    }
}

#[cfg(test)]
pub mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use std::f64::consts::PI;

    #[test]
    fn iso2_only_rotates_vector() {
        let iso = Iso2::new(Vector2::new(1.0, 2.0), -PI / 2.0);
        let v = Vector2::new(1.0, 1.0);
        let vt = iso * v;
        assert_relative_eq!(vt, Vector2::new(1.0, -1.0), epsilon = 1e-6);
    }
}
