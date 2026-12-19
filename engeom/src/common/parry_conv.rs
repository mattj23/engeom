//! The single place where `engeom`'s own geometric types meet `parry`'s.
//!
//! `engeom` keeps `nalgebra` as the type system of its public API and converts to whatever
//! `parry` uses only at the call into `parry`. Both sides of every conversion here are foreign
//! types, so the orphan rule forbids `From` impls and these local traits stand in for them.
//!
//! Keeping the conversions in one module means that a change in what `parry` is built on is a
//! change to this file rather than to every call site in the crate.

use crate::common::aabb::Aabb;
use crate::common::ray::Ray;

/// Converts one of `engeom`'s types into the `parry` type it corresponds to.
pub trait ToParry {
    /// The `parry` type this converts into
    type Out;

    /// Converts this value into its `parry` equivalent.
    fn to_parry(self) -> Self::Out;
}

/// Converts one of `parry`'s types into the `engeom` type it corresponds to.
pub trait ToEngeom {
    /// The `engeom` type this converts into
    type Out;

    /// Converts this value into its `engeom` equivalent.
    fn to_engeom(self) -> Self::Out;
}

impl ToParry for Aabb<2> {
    type Out = parry2d_f64::bounding_volume::Aabb;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.mins, self.maxs)
    }
}

impl ToEngeom for parry2d_f64::bounding_volume::Aabb {
    type Out = Aabb<2>;

    fn to_engeom(self) -> Self::Out {
        Aabb::new(self.mins, self.maxs)
    }
}

impl ToParry for Aabb<3> {
    type Out = parry3d_f64::bounding_volume::Aabb;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.mins, self.maxs)
    }
}

impl ToEngeom for parry3d_f64::bounding_volume::Aabb {
    type Out = Aabb<3>;

    fn to_engeom(self) -> Self::Out {
        Aabb::new(self.mins, self.maxs)
    }
}

impl ToParry for Ray<2> {
    type Out = parry2d_f64::query::Ray;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.origin, self.dir)
    }
}

impl ToEngeom for parry2d_f64::query::Ray {
    type Out = Ray<2>;

    fn to_engeom(self) -> Self::Out {
        Ray::new(self.origin, self.dir)
    }
}

impl ToParry for Ray<3> {
    type Out = parry3d_f64::query::Ray;

    fn to_parry(self) -> Self::Out {
        Self::Out::new(self.origin, self.dir)
    }
}

impl ToEngeom for parry3d_f64::query::Ray {
    type Out = Ray<3>;

    fn to_engeom(self) -> Self::Out {
        Ray::new(self.origin, self.dir)
    }
}
