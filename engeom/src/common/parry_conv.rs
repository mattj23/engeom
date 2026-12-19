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
//! source, so `ToParry` is a method. Coming back, one `parry` type can stand for a point, a free
//! vector or a unit direction, so `FromParry` is named by its destination and the call site has
//! to say which it means.

use crate::common::aabb::Aabb;
use crate::common::ray::Ray;
use crate::{Iso2, Iso3, Point2, Point3, UnitVec2, UnitVec3, Vector2, Vector3};

/// What `parry` calls a point in 2D
pub type ParryPoint2 = parry2d_f64::na::Point2<f64>;

/// What `parry` calls a free vector in 2D
pub type ParryVector2 = parry2d_f64::na::Vector2<f64>;

/// What `parry` calls a unit direction in 2D
pub type ParryUnitVec2 = parry2d_f64::na::Unit<ParryVector2>;

/// What `parry` calls a rigid transform in 2D
pub type ParryIso2 = parry2d_f64::na::Isometry2<f64>;

/// What `parry` calls an axis-aligned bounding box in 2D
pub type ParryAabb2 = parry2d_f64::bounding_volume::Aabb;

/// What `parry` calls a ray in 2D
pub type ParryRay2 = parry2d_f64::query::Ray;

/// What `parry` calls a point in 3D
pub type ParryPoint3 = parry3d_f64::na::Point3<f64>;

/// What `parry` calls a free vector in 3D
pub type ParryVector3 = parry3d_f64::na::Vector3<f64>;

/// What `parry` calls a unit direction in 3D
pub type ParryUnitVec3 = parry3d_f64::na::Unit<ParryVector3>;

/// What `parry` calls a rigid transform in 3D
pub type ParryIso3 = parry3d_f64::na::Isometry3<f64>;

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
/// The destination is part of the call rather than implied by the source, because a single
/// `parry` type can stand for a point, a free vector or a unit direction.
pub trait FromParry<T> {
    /// Builds this type from its `parry` equivalent.
    fn from_parry(value: T) -> Self;
}

macro_rules! identity_conv {
    ($engeom:ty, $parry:ty) => {
        impl ToParry for $engeom {
            type Out = $parry;

            #[inline]
            fn to_parry(self) -> Self::Out {
                self
            }
        }

        impl FromParry<$parry> for $engeom {
            #[inline]
            fn from_parry(value: $parry) -> Self {
                value
            }
        }
    };
}

// On parry 0.25.1 every one of these is the same type on both sides, so the conversions are
// identities. They stop being identities when parry moves off nalgebra, and that is the whole
// reason for routing call sites through them now.
identity_conv!(Point2, ParryPoint2);
identity_conv!(Vector2, ParryVector2);
identity_conv!(UnitVec2, ParryUnitVec2);
identity_conv!(Iso2, ParryIso2);
identity_conv!(Point3, ParryPoint3);
identity_conv!(Vector3, ParryVector3);
identity_conv!(UnitVec3, ParryUnitVec3);
identity_conv!(Iso3, ParryIso3);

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
// `Mesh3::points`, `Curve2::points` and `Curve3::points` hand out a borrowed slice of the shape's
// own vertex storage, and there are hundreds of call sites which depend on that signature. These
// helpers are the only place that borrow is reinterpreted, so they are where the zero-copy bridge
// lands when parry's vertex type changes.
// ================================================================================================

/// Reinterprets a borrowed slice of 2D points as `parry`'s point type.
#[inline]
pub fn points2_to_parry(points: &[Point2]) -> &[ParryPoint2] {
    points
}

/// Reinterprets a borrowed slice of `parry`'s 2D point type as `engeom`'s.
#[inline]
pub fn points2_from_parry(points: &[ParryPoint2]) -> &[Point2] {
    points
}

/// Reinterprets a borrowed slice of 3D points as `parry`'s point type.
#[inline]
pub fn points3_to_parry(points: &[Point3]) -> &[ParryPoint3] {
    points
}

/// Reinterprets a borrowed slice of `parry`'s 3D point type as `engeom`'s.
#[inline]
pub fn points3_from_parry(points: &[ParryPoint3]) -> &[Point3] {
    points
}

/// Converts an owned buffer of 2D points into `parry`'s point type.
#[inline]
pub fn point_vec2_to_parry(points: Vec<Point2>) -> Vec<ParryPoint2> {
    points
}

/// Converts an owned buffer of `parry`'s 2D point type into `engeom`'s.
#[inline]
pub fn point_vec2_from_parry(points: Vec<ParryPoint2>) -> Vec<Point2> {
    points
}

/// Converts an owned buffer of 3D points into `parry`'s point type.
#[inline]
pub fn point_vec3_to_parry(points: Vec<Point3>) -> Vec<ParryPoint3> {
    points
}

/// Converts an owned buffer of `parry`'s 3D point type into `engeom`'s.
#[inline]
pub fn point_vec3_from_parry(points: Vec<ParryPoint3>) -> Vec<Point3> {
    points
}
