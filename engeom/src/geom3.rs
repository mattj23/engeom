pub mod align3;
pub mod attributes3;
mod box3;
mod capsule3;
mod circle3;
mod cone3;
mod cubic_spline3;
mod curve3;
mod curve_group3;
mod cylinder3;
pub mod half_edge3;
mod iso3;
mod line3;
mod manifold;
pub mod mesh;
mod planar_map;
mod plane3;
pub mod point_cloud;
mod segment3;
mod sphere3;
mod swept_boundary3;
mod unroll_transform;
mod xyz_quat;
mod xyzwpr;

use parry3d_f64::na::UnitQuaternion;

use crate::common::surface_point::{SurfacePoint, SurfacePointCollection};
use crate::common::svd_basis::SvdBasis;
pub use attributes3::{Attr3, FaceAttrSet3, PointAttrSet3};
pub use box3::Box3;
pub use capsule3::Capsule3;
pub use circle3::Circle3;
pub use cone3::Cone3;
pub use cubic_spline3::CubicSpline3;
pub use curve_group3::CurveGroup3;
pub use curve3::{Curve3, CurveStation3};
pub use cylinder3::Cylinder3;
pub use half_edge3::HalfEdgeMesh3;
pub use iso3::IsoExtensions3;
pub use line3::Line3;
pub use manifold::Manifold1Pos3;
pub use mesh::{FlatDomain, Mesh3, MeshCollisionSet, MeshData3, MeshView3, PlanarSection};
pub use planar_map::{PlanarMap, PlaneFrame};
pub use plane3::Plane3;
pub use point_cloud::{
    CloudIndex3, FieldKind3, NormalEstimates, NormalOrientation3, NormalSource3,
    OrientationReport3, PointCloud3, PointCloudOverlap, ReconstructOpts3, ReconstructReport3,
    VOXEL_COHERENCE_ATTR, VOXEL_COUNT_ATTR,
};
pub use segment3::Segment3;
pub use sphere3::Sphere3;
use std::ops;
pub use swept_boundary3::*;
pub use unroll_transform::UnrollTransform;
pub use xyz_quat::XyzQuat;
pub use xyzwpr::XyzWpr;

pub type Point3 = parry3d_f64::na::Point3<f64>;
pub type Vector3 = parry3d_f64::na::Vector3<f64>;
pub type UnitVec3 = parry3d_f64::na::Unit<Vector3>;
pub type Iso3 = parry3d_f64::na::Isometry3<f64>;

/// A half-infinite line in 3D space, starting at an origin and extending in a direction.
///
/// This is one of `engeom`'s 3D geometric primitives.
pub type Ray3 = crate::common::ray::Ray<3>;
pub type KdTree3 = crate::common::kd_tree::KdTree<3>;

/// A point in 3D space paired with a unit normal direction, representing a position on a
/// 2-manifold (surface, mesh face, etc...) embedded in 3D space. Mathematically this is identical
/// to a parameterized line or ray, but represents a different conceptual entity and so has
/// different semantics.
///
/// This is one of `engeom`'s 3D geometric primitives.
pub type SurfacePoint3 = SurfacePoint<3>;

pub type SvdBasis3 = SvdBasis<3>;
pub type Align3 = crate::common::align::Alignment<UnitQuaternion<f64>, 3>;
pub type AlignOutcome3 = crate::common::align::AlignOutcome<UnitQuaternion<f64>, 3>;
pub type MultiOutcome3 = crate::common::align::MultiOutcome<UnitQuaternion<f64>, 3>;

/// An axis-aligned bounding box in 3D space.
///
/// This is one of `engeom`'s 3D geometric primitives.
pub type Aabb3 = crate::common::aabb::Aabb<3>;

impl ops::Mul<SurfacePoint3> for &Iso3 {
    type Output = SurfacePoint3;

    fn mul(self, rhs: SurfacePoint3) -> Self::Output {
        rhs.transformed_by(self)
    }
}

impl ops::Mul<&SurfacePoint3> for &Iso3 {
    type Output = SurfacePoint3;

    fn mul(self, rhs: &SurfacePoint3) -> Self::Output {
        rhs.transformed_by(self)
    }
}

impl SurfacePointCollection<3> for &Vec<SurfacePoint3> {
    fn clone_points(&self) -> Vec<Point3> {
        self.iter().map(|sp| sp.point).collect()
    }

    fn clone_normals(&self) -> Vec<UnitVec3> {
        self.iter().map(|sp| sp.normal).collect()
    }
}

impl SurfacePointCollection<3> for Vec<SurfacePoint3> {
    fn clone_points(&self) -> Vec<Point3> {
        self.iter().map(|sp| sp.point).collect()
    }

    fn clone_normals(&self) -> Vec<UnitVec3> {
        self.iter().map(|sp| sp.normal).collect()
    }
}

impl SurfacePointCollection<3> for &[SurfacePoint3] {
    fn clone_points(&self) -> Vec<Point3> {
        self.iter().map(|sp| sp.point).collect()
    }

    fn clone_normals(&self) -> Vec<UnitVec3> {
        self.iter().map(|sp| sp.normal).collect()
    }
}

impl From<&SurfacePoint3> for Ray3 {
    fn from(value: &SurfacePoint3) -> Self {
        Ray3::new(value.point, value.normal.into_inner())
    }
}

impl Default for SurfacePoint3 {
    fn default() -> Self {
        SurfacePoint3::new(Point3::origin(), Vector3::x_axis())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    // --- What engeom reads off an Aabb3 -------------------------------------------------------
    //
    // `Aabb3` is engeom's name for the geometry library's own box type, so its accessors are part
    // of engeom's public surface without engeom defining any of them. `half_extents` against
    // `extents` is the pair worth stating: they differ by a factor of two, both are read in
    // production code, and a swap would compile.

    #[test]
    fn an_aabb3_reports_its_center_and_its_extents() {
        let aabb = Aabb3::new(Point3::new(-1.0, 2.0, 0.0), Point3::new(3.0, 8.0, 1.0));

        assert_relative_eq!(aabb.center(), Point3::new(1.0, 5.0, 0.5), epsilon = 1e-12);

        // The full span across each axis
        assert_relative_eq!(aabb.extents(), Vector3::new(4.0, 6.0, 1.0), epsilon = 1e-12);

        // And half of it, which is what an oriented box is built from
        assert_relative_eq!(
            aabb.half_extents(),
            Vector3::new(2.0, 3.0, 0.5),
            epsilon = 1e-12
        );
    }

    #[test]
    fn an_aabb3_contains_the_points_on_its_own_boundary() {
        // Point-in-box filtering reads this, so whether the boundary counts as inside decides
        // whether a point sitting on a grid plane is kept or dropped
        let aabb = Aabb3::new(Point3::new(-1.0, 2.0, 0.0), Point3::new(3.0, 8.0, 1.0));

        assert!(aabb.contains_local_point(&aabb.center()));
        assert!(aabb.contains_local_point(&aabb.mins));
        assert!(aabb.contains_local_point(&aabb.maxs));
        assert!(aabb.contains_local_point(&Point3::new(1.0, 5.0, 0.0)));

        assert!(!aabb.contains_local_point(&Point3::new(1.0, 5.0, -0.001)));
        assert!(!aabb.contains_local_point(&Point3::new(3.001, 5.0, 0.5)));
    }

    // --- A surface point as a ray -------------------------------------------------------------

    #[test]
    fn a_surface_point_becomes_a_ray_at_its_point_along_its_normal() {
        // Used by the laser profile sensor and the lptf3 reader to cast along a normal. The
        // direction is the normal itself rather than its reverse, and the origin is the point
        // rather than anything offset from it, so a ray cast starts on the surface.
        let sp =
            SurfacePoint3::new_normalize(Point3::new(1.0, -2.0, 3.0), Vector3::new(0.0, 0.0, -2.0));

        let ray = Ray3::from(&sp);
        assert_relative_eq!(ray.origin, Point3::new(1.0, -2.0, 3.0), epsilon = 1e-12);
        assert_relative_eq!(ray.dir, Vector3::new(0.0, 0.0, -1.0), epsilon = 1e-12);

        // The direction is a unit vector, so a ray parameter is a distance
        assert_relative_eq!(ray.dir.norm(), 1.0, epsilon = 1e-12);
        assert_relative_eq!(
            ray.point_at(2.0),
            Point3::new(1.0, -2.0, 1.0),
            epsilon = 1e-12
        );
    }
}
