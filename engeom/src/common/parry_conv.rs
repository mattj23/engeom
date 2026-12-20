//! The single place where `engeom`'s own geometric types meet `parry`'s.
//!
//! `engeom` keeps `nalgebra` as the type system of its public API and converts to whatever
//! `parry` is built on only at the call into `parry`. Both sides of every conversion are foreign
//! types, so the orphan rule forbids `From` impls and these local traits stand in for them.
//!
//! Keeping the conversions in one module means that a change in what `parry` is built on is a
//! change to this file rather than to every call site in the crate.
//!
//! The two directions are not symmetric. Going into `parry` the destination is implied by the
//! source, so `ToParry` is a method. Coming back, `parry`'s vector type stands for a point, a free
//! vector and a unit direction all at once, so `FromParry` is named by its destination and the
//! call site has to say which it means.

use crate::common::aabb::Aabb;
use crate::common::ray::Ray;
use crate::{Iso2, Iso3, Point2, Point3, UnitVec2, UnitVec3, Vector2, Vector3};
use nalgebra::{Quaternion, Translation2, Translation3, Unit, UnitComplex, UnitQuaternion};

/// What `parry` calls a point, a free vector or a unit direction in 2D: one type for all three.
pub type ParryVec2 = parry2d_f64::math::Vector;

/// What `parry` calls a 2D rotation
pub type ParryRot2 = parry2d_f64::math::Rotation;

/// What `parry` calls a rigid transform in 2D
pub type ParryPose2 = parry2d_f64::math::Pose;

/// What `parry` calls an axis-aligned bounding box in 2D
pub type ParryAabb2 = parry2d_f64::bounding_volume::Aabb;

/// What `parry` calls a ray in 2D
pub type ParryRay2 = parry2d_f64::query::Ray;

/// What `parry` calls a point, a free vector or a unit direction in 3D: one type for all three.
pub type ParryVec3 = parry3d_f64::math::Vector;

/// What `parry` calls a 3D rotation
pub type ParryRot3 = parry3d_f64::math::Rotation;

/// What `parry` calls a rigid transform in 3D
pub type ParryPose3 = parry3d_f64::math::Pose;

/// What `parry` calls an axis-aligned bounding box in 3D
pub type ParryAabb3 = parry3d_f64::bounding_volume::Aabb;

/// What `parry` calls a ray in 3D
pub type ParryRay3 = parry3d_f64::query::Ray;

/// Converts one of `engeom`'s types into the `parry` type it corresponds to.
pub trait ToParry {
    /// The `parry` type this converts into
    type Out;

    /// Converts this value into its `parry` equivalent.
    fn to_parry(self) -> Self::Out;
}

/// Builds one of `engeom`'s types from the `parry` value it corresponds to.
///
/// The destination is part of the call rather than implied by the source, because `parry`'s vector
/// type is a point, a free vector and a unit direction all at once.
pub trait FromParry<T> {
    /// Builds this type from its `parry` equivalent.
    fn from_parry(value: T) -> Self;
}

// ================================================================================================
// 2D
// ================================================================================================

impl ToParry for Point2 {
    type Out = ParryVec2;

    #[inline]
    fn to_parry(self) -> Self::Out {
        ParryVec2::new(self.x, self.y)
    }
}

impl FromParry<ParryVec2> for Point2 {
    #[inline]
    fn from_parry(value: ParryVec2) -> Self {
        Self::new(value.x, value.y)
    }
}

impl ToParry for Vector2 {
    type Out = ParryVec2;

    #[inline]
    fn to_parry(self) -> Self::Out {
        ParryVec2::new(self.x, self.y)
    }
}

impl FromParry<ParryVec2> for Vector2 {
    #[inline]
    fn from_parry(value: ParryVec2) -> Self {
        Self::new(value.x, value.y)
    }
}

impl ToParry for UnitVec2 {
    type Out = ParryVec2;

    #[inline]
    fn to_parry(self) -> Self::Out {
        self.into_inner().to_parry()
    }
}

impl FromParry<ParryVec2> for UnitVec2 {
    /// Trusts `parry` to have returned a normalized direction, which is what every `parry` API
    /// returning one promises. Renormalizing here would hide a defect rather than fix it.
    #[inline]
    fn from_parry(value: ParryVec2) -> Self {
        Unit::new_unchecked(Vector2::from_parry(value))
    }
}

impl ToParry for Iso2 {
    type Out = ParryPose2;

    #[inline]
    fn to_parry(self) -> Self::Out {
        ParryPose2 {
            rotation: ParryRot2 {
                re: self.rotation.re,
                im: self.rotation.im,
            },
            translation: self.translation.vector.to_parry(),
        }
    }
}

impl FromParry<ParryPose2> for Iso2 {
    #[inline]
    fn from_parry(value: ParryPose2) -> Self {
        Self::from_parts(
            Translation2::from(Vector2::from_parry(value.translation)),
            UnitComplex::new_unchecked(nalgebra::Complex::new(
                value.rotation.re,
                value.rotation.im,
            )),
        )
    }
}

impl ToParry for Aabb<2> {
    type Out = ParryAabb2;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.mins.to_parry(), self.maxs.to_parry())
    }
}

impl FromParry<ParryAabb2> for Aabb<2> {
    fn from_parry(value: ParryAabb2) -> Self {
        Self::new(
            Point2::from_parry(value.mins),
            Point2::from_parry(value.maxs),
        )
    }
}

impl ToParry for Ray<2> {
    type Out = ParryRay2;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.origin.to_parry(), self.dir.to_parry())
    }
}

impl FromParry<ParryRay2> for Ray<2> {
    fn from_parry(value: ParryRay2) -> Self {
        Self::new(
            Point2::from_parry(value.origin),
            Vector2::from_parry(value.dir),
        )
    }
}

// ================================================================================================
// 3D
// ================================================================================================

impl ToParry for Point3 {
    type Out = ParryVec3;

    #[inline]
    fn to_parry(self) -> Self::Out {
        ParryVec3::new(self.x, self.y, self.z)
    }
}

impl FromParry<ParryVec3> for Point3 {
    #[inline]
    fn from_parry(value: ParryVec3) -> Self {
        Self::new(value.x, value.y, value.z)
    }
}

impl ToParry for Vector3 {
    type Out = ParryVec3;

    #[inline]
    fn to_parry(self) -> Self::Out {
        ParryVec3::new(self.x, self.y, self.z)
    }
}

impl FromParry<ParryVec3> for Vector3 {
    #[inline]
    fn from_parry(value: ParryVec3) -> Self {
        Self::new(value.x, value.y, value.z)
    }
}

impl ToParry for UnitVec3 {
    type Out = ParryVec3;

    #[inline]
    fn to_parry(self) -> Self::Out {
        self.into_inner().to_parry()
    }
}

impl FromParry<ParryVec3> for UnitVec3 {
    /// Trusts `parry` to have returned a normalized direction, which is what every `parry` API
    /// returning one promises. Renormalizing here would hide a defect rather than fix it.
    #[inline]
    fn from_parry(value: ParryVec3) -> Self {
        Unit::new_unchecked(Vector3::from_parry(value))
    }
}

impl ToParry for Iso3 {
    type Out = ParryPose3;

    #[inline]
    fn to_parry(self) -> Self::Out {
        let q = self.rotation.as_ref().coords;
        ParryPose3 {
            rotation: ParryRot3::from_xyzw(q.x, q.y, q.z, q.w),
            translation: self.translation.vector.to_parry(),
        }
    }
}

impl FromParry<ParryPose3> for Iso3 {
    #[inline]
    fn from_parry(value: ParryPose3) -> Self {
        let q = value.rotation;
        Self::from_parts(
            Translation3::from(Vector3::from_parry(value.translation)),
            UnitQuaternion::new_unchecked(Quaternion::new(q.w, q.x, q.y, q.z)),
        )
    }
}

impl ToParry for Aabb<3> {
    type Out = ParryAabb3;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.mins.to_parry(), self.maxs.to_parry())
    }
}

impl FromParry<ParryAabb3> for Aabb<3> {
    fn from_parry(value: ParryAabb3) -> Self {
        Self::new(
            Point3::from_parry(value.mins),
            Point3::from_parry(value.maxs),
        )
    }
}

impl ToParry for Ray<3> {
    type Out = ParryRay3;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.origin.to_parry(), self.dir.to_parry())
    }
}

impl FromParry<ParryRay3> for Ray<3> {
    fn from_parry(value: ParryRay3) -> Self {
        Self::new(
            Point3::from_parry(value.origin),
            Vector3::from_parry(value.dir),
        )
    }
}

// ================================================================================================
// Buffers of points
//
// `Mesh3::points`, `Polyline2::points` and `Polyline3::vertices` hand out a borrowed slice of the
// shape's own vertex storage, and there are hundreds of call sites which depend on that
// signature. Copying would turn every one of them into an allocation, so the borrow is
// reinterpreted instead.
//
// This is sound, and safe, because both sides declare it so. `nalgebra`'s `OPoint` is `repr(C)`
// over a `repr(C)` `Matrix` over a `repr(transparent)` `ArrayStorage<f64, D, 1>`, and glam's
// `DVec2`/`DVec3` are `repr(C)` over their components. Both ship `unsafe impl Pod` behind the
// features this crate turns on, which is what makes `bytemuck::cast_slice` a safe call: the layout
// obligation sits in those crates' own impls rather than in an `unsafe` block here. `engeom`
// contains no `unsafe` of its own and this did not change that.
//
// `cast_slice` panics if the sizes do not divide evenly, which the assertions below rule out at
// compile time.
// ================================================================================================

const _: () = {
    assert!(size_of::<Point2>() == size_of::<ParryVec2>());
    assert!(align_of::<Point2>() == align_of::<ParryVec2>());
    assert!(size_of::<Point3>() == size_of::<ParryVec3>());
    assert!(align_of::<Point3>() == align_of::<ParryVec3>());
};

/// Reinterprets a borrowed slice of 2D points as `parry`'s vector type, without copying.
#[inline]
pub fn points2_to_parry(points: &[Point2]) -> &[ParryVec2] {
    bytemuck::cast_slice(points)
}

/// Reinterprets a borrowed slice of `parry`'s 2D vector type as points, without copying.
#[inline]
pub fn points2_from_parry(points: &[ParryVec2]) -> &[Point2] {
    bytemuck::cast_slice(points)
}

/// Reinterprets a borrowed slice of 3D points as `parry`'s vector type, without copying.
#[inline]
pub fn points3_to_parry(points: &[Point3]) -> &[ParryVec3] {
    bytemuck::cast_slice(points)
}

/// Reinterprets a borrowed slice of `parry`'s 3D vector type as points, without copying.
#[inline]
pub fn points3_from_parry(points: &[ParryVec3]) -> &[Point3] {
    bytemuck::cast_slice(points)
}

/// Converts an owned buffer of 2D points into `parry`'s vector type, reusing the allocation.
#[inline]
pub fn point_vec2_to_parry(points: Vec<Point2>) -> Vec<ParryVec2> {
    bytemuck::allocation::cast_vec(points)
}

/// Converts an owned buffer of `parry`'s 2D vector type into points, reusing the allocation.
#[inline]
pub fn point_vec2_from_parry(points: Vec<ParryVec2>) -> Vec<Point2> {
    bytemuck::allocation::cast_vec(points)
}

/// Converts an owned buffer of 3D points into `parry`'s vector type, reusing the allocation.
#[inline]
pub fn point_vec3_to_parry(points: Vec<Point3>) -> Vec<ParryVec3> {
    bytemuck::allocation::cast_vec(points)
}

/// Converts an owned buffer of `parry`'s 3D vector type into points, reusing the allocation.
#[inline]
pub fn point_vec3_from_parry(points: Vec<ParryVec3>) -> Vec<Point3> {
    bytemuck::allocation::cast_vec(points)
}
