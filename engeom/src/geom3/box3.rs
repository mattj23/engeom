use crate::common::PCoords;
use crate::{Aabb3, Iso3, Point3, SurfacePoint3, UnitVec3, Vector3};
use std::ops;

/// An oriented box in 3D space, defined by a pose and half-extents along the pose's local `x`,
/// `y`, and `z` axes. The box is centered at the pose's origin.
///
/// This is one of `engeom`'s 3D geometric primitives.
#[derive(Debug, Clone, PartialEq)]
pub struct Box3 {
    /// The pose of the box. The box's center is at the pose's origin and its edges are aligned
    /// with the pose's local axes.
    pub pose: Iso3,

    /// Half of the box's size along each of the pose's local axes. Expected to be non-negative.
    pub half_extents: Vector3,
}

impl Box3 {
    /// Create a new oriented box from a pose and its half extents.
    ///
    /// # Arguments
    ///
    /// * `pose`: the pose of the box, whose origin is the center of the box
    /// * `half_extents`: half of the box's size along each local axis, expected to be
    ///   non-negative
    ///
    /// returns: Box3
    ///
    /// # Examples
    ///
    /// ```
    /// use engeom::{Iso3, Point3, Vector3, geom3::Box3};
    ///
    /// let b = Box3::new(Iso3::translation(1.0, 0.0, 0.0), Vector3::new(1.0, 2.0, 3.0));
    /// assert!(b.contains_point(&Point3::new(2.0, 2.0, -3.0)));
    /// assert!(!b.contains_point(&Point3::new(2.1, 0.0, 0.0)));
    /// ```
    pub fn new(pose: Iso3, half_extents: Vector3) -> Self {
        Self { pose, half_extents }
    }

    /// Creates an oriented box that covers the same volume as an axis-aligned bounding box. The
    /// pose has no rotation, and its origin is at the center of the AABB.
    ///
    /// # Arguments
    ///
    /// * `aabb`: the axis-aligned bounding box to convert
    ///
    /// returns: Box3
    pub fn from_aabb(aabb: &Aabb3) -> Self {
        Self {
            pose: Iso3::translation(aabb.center().x, aabb.center().y, aabb.center().z),
            half_extents: aabb.half_extents(),
        }
    }

    /// The pose of the box, whose origin is the box's center.
    pub fn pose(&self) -> &Iso3 {
        &self.pose
    }

    /// Half of the box's size along each of the pose's local axes.
    pub fn half_extents(&self) -> &Vector3 {
        &self.half_extents
    }

    /// Returns `true` if `test_point` lies inside the box or on its surface. Performs no
    /// allocation and no square root.
    ///
    /// # Arguments
    ///
    /// * `test_point`: a point in world space to test
    ///
    /// returns: bool
    pub fn contains_point(&self, test_point: &impl PCoords<3>) -> bool {
        let c = self.to_local(test_point);
        c.x.abs() <= self.half_extents.x
            && c.y.abs() <= self.half_extents.y
            && c.z.abs() <= self.half_extents.z
    }

    /// Returns the closest point on the box's surface to `test_point`, along with the outward
    /// surface normal at that point.
    ///
    /// The result is always on the surface, including when `test_point` is inside the box, in
    /// which case the nearest face is used. This matches `Sphere3::closest_point`. Use
    /// `contains_point` or `signed_distance` to find out which side of the surface the test
    /// point is on.
    ///
    /// When the closest point is on an edge or a corner of the box and `test_point` is outside,
    /// the normal points from the closest point toward `test_point`.
    ///
    /// # Arguments
    ///
    /// * `test_point`: a point in world space to test
    ///
    /// returns: SurfacePoint3
    pub fn closest_point(&self, test_point: &impl PCoords<3>) -> SurfacePoint3 {
        let c = self.to_local(test_point);
        let h = &self.half_extents;
        let clamped = Vector3::new(
            c.x.clamp(-h.x, h.x),
            c.y.clamp(-h.y, h.y),
            c.z.clamp(-h.z, h.z),
        );

        let offset = c - clamped;
        let (local_point, local_normal) = if offset.norm_squared() > 0.0 {
            (clamped, UnitVec3::new_normalize(offset))
        } else {
            // The point is inside or on the surface, so project it to the face with the least
            // slack.
            let slack = h - c.abs();
            let axis = slack.imin();
            let sign = if c[axis] < 0.0 { -1.0 } else { 1.0 };
            let mut p = c;
            p[axis] = sign * h[axis];
            let mut n = Vector3::zeros();
            n[axis] = sign;
            (p, UnitVec3::new_unchecked(n))
        };

        SurfacePoint3::new(
            self.pose * Point3::from(local_point),
            self.pose * local_normal,
        )
    }

    /// Returns the signed distance from `test_point` to the box's surface. The value is negative
    /// inside the box, zero on the surface, and positive outside.
    ///
    /// # Arguments
    ///
    /// * `test_point`: a point in world space to test
    ///
    /// returns: f64
    pub fn signed_distance(&self, test_point: &impl PCoords<3>) -> f64 {
        let q = self.to_local(test_point).abs() - self.half_extents;
        let outside = q.sup(&Vector3::zeros()).norm();
        let inside = q.max().min(0.0);
        outside + inside
    }

    /// Returns the eight corners of the box in world space.
    ///
    /// The order is fixed. Writing each corner as the sign of its local `(x, y, z)` coordinate,
    /// the corners are ordered with `z` changing fastest and `x` slowest:
    ///
    /// ```text
    /// 0: (-,-,-)  1: (-,-,+)  2: (-,+,-)  3: (-,+,+)
    /// 4: (+,-,-)  5: (+,-,+)  6: (+,+,-)  7: (+,+,+)
    /// ```
    pub fn corners(&self) -> [Point3; 8] {
        let h = &self.half_extents;
        std::array::from_fn(|i| {
            let sx = if i & 4 == 0 { -1.0 } else { 1.0 };
            let sy = if i & 2 == 0 { -1.0 } else { 1.0 };
            let sz = if i & 1 == 0 { -1.0 } else { 1.0 };
            self.pose * Point3::new(sx * h.x, sy * h.y, sz * h.z)
        })
    }

    /// Returns the world-space axis-aligned bounding box of the box.
    pub fn aabb(&self) -> Aabb3 {
        Aabb3::from_points(self.corners())
    }

    /// Returns a new box transformed by the given isometry, without modifying the original.
    ///
    /// # Arguments
    ///
    /// * `iso`: an isometry that will be applied to the box's pose
    ///
    /// returns: Box3
    pub fn transformed_by(&self, iso: &Iso3) -> Self {
        Self::new(iso * self.pose, self.half_extents)
    }

    fn to_local(&self, test_point: &impl PCoords<3>) -> Vector3 {
        self.pose
            .inverse_transform_point(&Point3::from(test_point.coords()))
            .coords
    }
}

impl ops::Mul<Box3> for Iso3 {
    type Output = Box3;
    fn mul(self, rhs: Box3) -> Box3 {
        rhs.transformed_by(&self)
    }
}

impl ops::Mul<&Box3> for Iso3 {
    type Output = Box3;
    fn mul(self, rhs: &Box3) -> Box3 {
        rhs.transformed_by(&self)
    }
}

impl ops::Mul<Box3> for &Iso3 {
    type Output = Box3;
    fn mul(self, rhs: Box3) -> Box3 {
        rhs.transformed_by(self)
    }
}

impl ops::Mul<&Box3> for &Iso3 {
    type Output = Box3;
    fn mul(self, rhs: &Box3) -> Box3 {
        rhs.transformed_by(self)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Mesh3;
    use crate::common::random_geometry::RandomGeometry3;
    use approx::assert_relative_eq;
    use std::f64::consts::FRAC_PI_4;

    fn sample_box() -> Box3 {
        Box3::new(
            Iso3::translation(1.0, 2.0, 3.0),
            Vector3::new(1.0, 2.0, 3.0),
        )
    }

    #[test]
    fn contains_faces_edges_corners() {
        let b = sample_box();
        // Center, face, edge, and corner are all inclusive.
        assert!(b.contains_point(&Point3::new(1.0, 2.0, 3.0)));
        assert!(b.contains_point(&Point3::new(2.0, 2.0, 3.0)));
        assert!(b.contains_point(&Point3::new(2.0, 4.0, 3.0)));
        assert!(b.contains_point(&Point3::new(0.0, 0.0, 0.0)));
        assert!(b.contains_point(&Point3::new(2.0, 4.0, 6.0)));

        assert!(!b.contains_point(&Point3::new(2.0 + 1e-9, 2.0, 3.0)));
        assert!(!b.contains_point(&Point3::new(1.0, -1e-9, 3.0)));
        assert!(!b.contains_point(&Point3::new(1.0, 2.0, 6.0 + 1e-9)));
    }

    #[test]
    fn contains_rotated_box() {
        let pose = Iso3::rotation(Vector3::z() * FRAC_PI_4);
        let b = Box3::new(pose, Vector3::new(1.0, 1.0, 1.0));
        let r2 = 2.0_f64.sqrt();
        // The corner of the rotated box lies on the world x-axis.
        assert!(b.contains_point(&Point3::new(r2 - 1e-9, 0.0, 0.0)));
        assert!(!b.contains_point(&Point3::new(r2 + 1e-9, 0.0, 0.0)));
        // A point inside the unrotated box's corner is now outside.
        assert!(!b.contains_point(&Point3::new(0.9, 0.9, 0.0)));
    }

    #[test]
    fn aabb_of_rotated_box() {
        let pose = Iso3::rotation(Vector3::z() * FRAC_PI_4);
        let b = Box3::new(pose, Vector3::new(1.0, 1.0, 0.5));
        let aabb = b.aabb();
        let r2 = 2.0_f64.sqrt();
        assert_relative_eq!(aabb.mins, Point3::new(-r2, -r2, -0.5), epsilon = 1e-12);
        assert_relative_eq!(aabb.maxs, Point3::new(r2, r2, 0.5), epsilon = 1e-12);
    }

    #[test]
    fn from_aabb_round_trip() {
        let aabb = Aabb3::new(Point3::new(-1.0, 0.0, 2.0), Point3::new(3.0, 1.0, 5.0));
        let b = Box3::from_aabb(&aabb);
        let back = b.aabb();
        assert_relative_eq!(back.mins, aabb.mins, epsilon = 1e-12);
        assert_relative_eq!(back.maxs, aabb.maxs, epsilon = 1e-12);
    }

    #[test]
    fn corners_follow_documented_order() {
        let b = sample_box();
        let c = b.corners();
        assert_relative_eq!(c[0], Point3::new(0.0, 0.0, 0.0), epsilon = 1e-12);
        assert_relative_eq!(c[1], Point3::new(0.0, 0.0, 6.0), epsilon = 1e-12);
        assert_relative_eq!(c[2], Point3::new(0.0, 4.0, 0.0), epsilon = 1e-12);
        assert_relative_eq!(c[4], Point3::new(2.0, 0.0, 0.0), epsilon = 1e-12);
        assert_relative_eq!(c[7], Point3::new(2.0, 4.0, 6.0), epsilon = 1e-12);
    }

    #[test]
    fn signed_distance_on_axes() {
        let b = sample_box();
        assert_relative_eq!(b.signed_distance(&Point3::new(1.0, 2.0, 3.0)), -1.0);
        assert_relative_eq!(b.signed_distance(&Point3::new(1.0, 2.0, 5.5)), -0.5);
        assert_relative_eq!(b.signed_distance(&Point3::new(2.0, 2.0, 3.0)), 0.0);
        assert_relative_eq!(b.signed_distance(&Point3::new(4.0, 2.0, 3.0)), 2.0);
        // Outside past a corner.
        assert_relative_eq!(
            b.signed_distance(&Point3::new(3.0, 5.0, 3.0)),
            2.0_f64.sqrt(),
            epsilon = 1e-12
        );
    }

    #[test]
    fn closest_point_inside_goes_to_nearest_face() {
        let b = sample_box();
        let sp = b.closest_point(&Point3::new(1.0, 2.0, 5.5));
        assert_relative_eq!(sp.point, Point3::new(1.0, 2.0, 6.0), epsilon = 1e-12);
        assert_relative_eq!(sp.normal.into_inner(), Vector3::z(), epsilon = 1e-12);
    }

    #[test]
    fn closest_point_matches_mesh() {
        let mut rg = RandomGeometry3::from_seed(17);
        for _ in 0..20 {
            let half = Vector3::new(rg.f64(0.2, 3.0), rg.f64(0.2, 3.0), rg.f64(0.2, 3.0));
            let pose = rg.iso3(5.0);
            let b = Box3::new(pose, half);
            let mesh = Mesh3::create_box(2.0 * half.x, 2.0 * half.y, 2.0 * half.z, false)
                .transform_copy(&pose);

            for _ in 0..50 {
                let p = pose * Point3::from(rg.vector::<3>(6.0));
                let sp = b.closest_point(&p);
                let expected = mesh.point_closest_to(&p);
                assert_relative_eq!(sp.point, expected, epsilon = 1e-9);
                assert_relative_eq!(
                    (sp.point - p).norm(),
                    b.signed_distance(&p).abs(),
                    epsilon = 1e-9
                );
            }
        }
    }

    #[test]
    fn transformed_by_moves_pose() {
        let b = sample_box();
        let iso = Iso3::rotation(Vector3::z() * FRAC_PI_4);
        let moved = iso * &b;
        let p = Point3::new(1.9, 3.9, 5.9);
        assert!(moved.contains_point(&(iso * p)));
        assert!(!moved.contains_point(&(iso * Point3::new(2.1, 2.0, 3.0))));
        assert_relative_eq!(moved.half_extents, b.half_extents);
    }
}
