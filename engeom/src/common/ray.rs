//! Rays, the dimension-generic base for `Ray2` and `Ray3`.

use crate::na::{Point, SVector};
use serde::{Deserialize, Serialize};

/// A half-infinite line in `D`-dimensional space, starting at an origin point and extending in a
/// direction.
///
/// `Ray<D>` is the base for `Ray2` and `Ray3`, which are two of `engeom`'s geometric primitives.
///
/// The direction is not required to be normalized. When it is, the parameter `t` of a position
/// along the ray is a physical distance from the origin; when it is not, `t` is scaled by the
/// length of the direction vector. Ray casting queries report their results in terms of `t`, so
/// this distinction carries into what a reported time of impact means.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Ray<const D: usize> {
    /// The point the ray starts from, which is the position at `t = 0`
    pub origin: Point<f64, D>,

    /// The direction the ray travels in, which is not necessarily of unit length
    pub dir: SVector<f64, D>,
}

impl<const D: usize> Ray<D> {
    /// Creates a new ray from an origin and a direction.
    ///
    /// # Arguments
    ///
    /// * `origin`: the point the ray starts from
    /// * `dir`: the direction the ray travels in, which does not need to be normalized
    ///
    /// returns: `Ray<D>`
    #[inline]
    pub fn new(origin: Point<f64, D>, dir: SVector<f64, D>) -> Self {
        Self { origin, dir }
    }

    /// Returns the position along the ray at the parameter `t`, which is
    /// `origin + dir * t`.
    ///
    /// # Arguments
    ///
    /// * `t`: the parameter to evaluate the ray at
    ///
    /// returns: `Point<f64, D>`
    #[inline]
    pub fn point_at(&self, t: f64) -> Point<f64, D> {
        self.origin + self.dir * t
    }
}
