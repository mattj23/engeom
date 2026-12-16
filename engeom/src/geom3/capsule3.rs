use crate::common::PCoords;
use crate::{Aabb3, Iso3, Point3, SurfacePoint3, UnitVec3, Vector3};
use std::ops;

/// A capsule in 3D space: the set of points within `radius` of the line segment from `a` to `b`.
/// When `a` and `b` coincide the capsule is a sphere.
///
/// This is one of `engeom`'s 3D geometric primitives.
#[derive(Debug, Clone, PartialEq)]
pub struct Capsule3 {
    /// The first endpoint of the capsule's core segment.
    pub a: Point3,

    /// The second endpoint of the capsule's core segment.
    pub b: Point3,

    /// The radius of the capsule, expected to be non-negative.
    pub radius: f64,
}

impl Capsule3 {
    /// Creates a capsule from the endpoints of its core segment and its radius.
    ///
    /// # Arguments
    ///
    /// * `a`: the first endpoint of the core segment
    /// * `b`: the second endpoint of the core segment, which may be equal to `a`
    /// * `radius`: the radius of the capsule, expected to be non-negative
    ///
    /// returns: Capsule3
    ///
    /// # Examples
    ///
    /// ```
    /// use engeom::{Point3, geom3::Capsule3};
    ///
    /// let c = Capsule3::new(&Point3::origin(), &Point3::new(0.0, 0.0, 2.0), 0.5);
    /// assert!(c.contains_point(&Point3::new(0.5, 0.0, 1.0)));
    /// assert!(c.contains_point(&Point3::new(0.0, 0.0, 2.5)));
    /// assert!(!c.contains_point(&Point3::new(0.4, 0.0, 2.4)));
    /// ```
    pub fn new(a: &impl PCoords<3>, b: &impl PCoords<3>, radius: f64) -> Self {
        Self {
            a: Point3::from(a.coords()),
            b: Point3::from(b.coords()),
            radius,
        }
    }

    /// Returns `true` if `test_point` lies inside the capsule or on its surface. Compares
    /// squared distances, so it performs no square root.
    ///
    /// # Arguments
    ///
    /// * `test_point`: a point in world space to test
    ///
    /// returns: bool
    pub fn contains_point(&self, test_point: &impl PCoords<3>) -> bool {
        let p = Point3::from(test_point.coords());
        (p - self.closest_on_segment(&p)).norm_squared() <= self.radius * self.radius
    }

    /// Returns the closest point on the capsule's surface to `test_point`, along with the outward
    /// surface normal at that point, or `None` if `test_point` lies on the capsule's core
    /// segment, where the direction to the surface is undefined.
    ///
    /// As with `Sphere3::closest_point`, the result is on the surface whether `test_point` is
    /// inside or outside.
    ///
    /// # Arguments
    ///
    /// * `test_point`: a point in world space to test
    ///
    /// returns: Option<SurfacePoint3>
    pub fn closest_point(&self, test_point: &impl PCoords<3>) -> Option<SurfacePoint3> {
        let p = Point3::from(test_point.coords());
        let core = self.closest_on_segment(&p);
        let v = p - core;
        if v.norm() < 1e-10 {
            return None;
        }
        let normal = UnitVec3::new_normalize(v);
        Some(SurfacePoint3::new(
            core + normal.into_inner() * self.radius,
            normal,
        ))
    }

    /// Returns the signed distance from `test_point` to the capsule's surface. The value is
    /// negative inside the capsule, zero on the surface, and positive outside.
    ///
    /// # Arguments
    ///
    /// * `test_point`: a point in world space to test
    ///
    /// returns: f64
    pub fn signed_distance(&self, test_point: &impl PCoords<3>) -> f64 {
        let p = Point3::from(test_point.coords());
        (p - self.closest_on_segment(&p)).norm() - self.radius
    }

    /// Returns the axis-aligned bounding box of the capsule.
    pub fn aabb(&self) -> Aabb3 {
        let r = Vector3::repeat(self.radius);
        Aabb3::new(self.a.inf(&self.b) - r, self.a.sup(&self.b) + r)
    }

    /// Returns a new capsule transformed by the given isometry, without modifying the original.
    ///
    /// # Arguments
    ///
    /// * `iso`: an isometry that will be applied to both endpoints
    ///
    /// returns: Capsule3
    pub fn transformed_by(&self, iso: &Iso3) -> Self {
        Self {
            a: iso * self.a,
            b: iso * self.b,
            radius: self.radius,
        }
    }

    /// The closest point on the core segment to `p`.
    fn closest_on_segment(&self, p: &Point3) -> Point3 {
        let ab = self.b - self.a;
        let len2 = ab.norm_squared();
        if len2 == 0.0 {
            return self.a;
        }
        let t = ((p - self.a).dot(&ab) / len2).clamp(0.0, 1.0);
        self.a + ab * t
    }
}

impl ops::Mul<Capsule3> for Iso3 {
    type Output = Capsule3;
    fn mul(self, rhs: Capsule3) -> Capsule3 {
        rhs.transformed_by(&self)
    }
}

impl ops::Mul<&Capsule3> for Iso3 {
    type Output = Capsule3;
    fn mul(self, rhs: &Capsule3) -> Capsule3 {
        rhs.transformed_by(&self)
    }
}

impl ops::Mul<Capsule3> for &Iso3 {
    type Output = Capsule3;
    fn mul(self, rhs: Capsule3) -> Capsule3 {
        rhs.transformed_by(self)
    }
}

impl ops::Mul<&Capsule3> for &Iso3 {
    type Output = Capsule3;
    fn mul(self, rhs: &Capsule3) -> Capsule3 {
        rhs.transformed_by(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn z_capsule() -> Capsule3 {
        Capsule3::new(
            &Point3::new(0.0, 0.0, 0.0),
            &Point3::new(0.0, 0.0, 4.0),
            1.0,
        )
    }

    #[test]
    fn contains_body_and_caps() {
        let c = z_capsule();
        assert!(c.contains_point(&Point3::new(1.0, 0.0, 2.0)));
        assert!(!c.contains_point(&Point3::new(1.0 + 1e-9, 0.0, 2.0)));
        assert!(c.contains_point(&Point3::new(0.0, 0.0, -1.0)));
        assert!(!c.contains_point(&Point3::new(0.0, 0.0, -1.0 - 1e-9)));
        assert!(c.contains_point(&Point3::new(0.0, 0.0, 5.0)));
        assert!(!c.contains_point(&Point3::new(0.0, 0.0, 5.0 + 1e-9)));
        // Outside the cap's sphere but within the infinite cylinder.
        assert!(!c.contains_point(&Point3::new(0.9, 0.0, 4.9)));
    }

    #[test]
    fn signed_distance_values() {
        let c = z_capsule();
        assert_relative_eq!(c.signed_distance(&Point3::new(0.0, 0.0, 2.0)), -1.0);
        assert_relative_eq!(c.signed_distance(&Point3::new(0.0, 1.0, 3.0)), 0.0);
        assert_relative_eq!(c.signed_distance(&Point3::new(0.0, 0.0, 7.0)), 2.0);
        assert_relative_eq!(
            c.signed_distance(&Point3::new(3.0, 4.0, -1.0)),
            26.0_f64.sqrt() - 1.0,
            epsilon = 1e-12
        );
    }

    #[test]
    fn closest_point_body_and_cap() {
        let c = z_capsule();
        let sp = c.closest_point(&Point3::new(3.0, 0.0, 1.5)).unwrap();
        assert_relative_eq!(sp.point, Point3::new(1.0, 0.0, 1.5), epsilon = 1e-12);
        assert_relative_eq!(sp.normal.into_inner(), Vector3::x(), epsilon = 1e-12);

        let sp = c.closest_point(&Point3::new(0.0, 0.0, 4.5)).unwrap();
        assert_relative_eq!(sp.point, Point3::new(0.0, 0.0, 5.0), epsilon = 1e-12);
        assert_relative_eq!(sp.normal.into_inner(), Vector3::z(), epsilon = 1e-12);

        assert!(c.closest_point(&Point3::new(0.0, 0.0, 2.0)).is_none());
    }

    #[test]
    fn degenerate_is_sphere() {
        let c = Capsule3::new(
            &Point3::new(1.0, 1.0, 1.0),
            &Point3::new(1.0, 1.0, 1.0),
            2.0,
        );
        assert_relative_eq!(c.signed_distance(&Point3::new(1.0, 1.0, 1.0)), -2.0);
        assert_relative_eq!(c.signed_distance(&Point3::new(4.0, 1.0, 1.0)), 1.0);
        assert!(c.contains_point(&Point3::new(1.0, 3.0, 1.0)));
        let sp = c.closest_point(&Point3::new(1.0, -5.0, 1.0)).unwrap();
        assert_relative_eq!(sp.point, Point3::new(1.0, -1.0, 1.0), epsilon = 1e-12);
    }

    #[test]
    fn aabb_covers_caps() {
        let c = Capsule3::new(
            &Point3::new(1.0, -1.0, 0.0),
            &Point3::new(-2.0, 3.0, 1.0),
            0.5,
        );
        let aabb = c.aabb();
        assert_relative_eq!(aabb.mins, Point3::new(-2.5, -1.5, -0.5), epsilon = 1e-12);
        assert_relative_eq!(aabb.maxs, Point3::new(1.5, 3.5, 1.5), epsilon = 1e-12);
    }

    #[test]
    fn transformed_by_moves_endpoints() {
        let c = z_capsule();
        let iso = Iso3::translation(1.0, 2.0, 3.0);
        let moved = iso * &c;
        assert_relative_eq!(moved.a, Point3::new(1.0, 2.0, 3.0), epsilon = 1e-12);
        assert_relative_eq!(moved.b, Point3::new(1.0, 2.0, 7.0), epsilon = 1e-12);
        assert_relative_eq!(moved.radius, 1.0);
    }
}
