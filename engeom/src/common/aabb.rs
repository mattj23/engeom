//! Axis-aligned bounding boxes, the dimension-generic base for `Aabb2` and `Aabb3`.

use crate::na::{Point, SVector};
use serde::{Deserialize, Serialize};

/// An axis-aligned bounding box in `D`-dimensional space, defined by the corner with the smallest
/// coordinate on every axis and the corner with the largest.
///
/// `Aabb<D>` is the base for `Aabb2` and `Aabb3`, which are two of `engeom`'s geometric
/// primitives.
///
/// The two corners are public because reading them is by far the most common thing done with a
/// box, and nothing in this type enforces that `mins` is actually componentwise less than `maxs`.
/// A box whose bounds are inverted (see `new_invalid`) is a valid starting value for a merge.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct Aabb<const D: usize> {
    /// The corner of the box with the smallest coordinate on each axis
    pub mins: Point<f64, D>,

    /// The corner of the box with the largest coordinate on each axis
    pub maxs: Point<f64, D>,
}

impl<const D: usize> Aabb<D> {
    /// Creates a new bounding box from its two corners.
    ///
    /// # Arguments
    ///
    /// * `mins`: the corner with the smallest coordinate on each axis
    /// * `maxs`: the corner with the largest coordinate on each axis
    ///
    /// returns: `Aabb<D>`
    #[inline]
    pub fn new(mins: Point<f64, D>, maxs: Point<f64, D>) -> Self {
        Self { mins, maxs }
    }

    /// Creates a box with inverted bounds, `mins` at positive infinity and `maxs` at negative
    /// infinity. This contains no points at all, which makes it the identity value for `merge`
    /// and `take_point`.
    #[inline]
    pub fn new_invalid() -> Self {
        Self::new(
            Point::from(SVector::repeat(f64::MAX)),
            Point::from(SVector::repeat(-f64::MAX)),
        )
    }

    /// Creates a box from a center point and the half-extents of the box on each axis.
    ///
    /// # Arguments
    ///
    /// * `center`: the center of the box
    /// * `half_extents`: half of the box's full span on each axis
    ///
    /// returns: `Aabb<D>`
    #[inline]
    pub fn from_half_extents(center: Point<f64, D>, half_extents: SVector<f64, D>) -> Self {
        Self::new(center - half_extents, center + half_extents)
    }

    /// Creates the smallest box which contains all of the given points.
    ///
    /// # Arguments
    ///
    /// * `points`: an iterator of points, which must yield at least one point
    ///
    /// returns: `Aabb<D>`
    ///
    /// # Panics
    ///
    /// Panics if the iterator is empty, because the bounding box of nothing is not a box.
    pub fn from_points<I>(points: I) -> Self
    where
        I: IntoIterator<Item = Point<f64, D>>,
    {
        let mut it = points.into_iter();
        let p0 = it
            .next()
            .expect("An Aabb cannot be built from an empty set of points");

        let mut result = Self::new(p0, p0);
        for p in it {
            result.take_point(p);
        }

        result
    }

    /// Creates the smallest box which contains all of the given points, taking the points by
    /// reference.
    ///
    /// # Arguments
    ///
    /// * `points`: an iterator of point references, which must yield at least one point
    ///
    /// returns: `Aabb<D>`
    ///
    /// # Panics
    ///
    /// Panics if the iterator is empty, because the bounding box of nothing is not a box.
    pub fn from_points_ref<'a, I>(points: I) -> Self
    where
        I: IntoIterator<Item = &'a Point<f64, D>>,
    {
        Self::from_points(points.into_iter().copied())
    }

    /// Returns the center of the box, the midpoint between its two corners.
    #[inline]
    pub fn center(&self) -> Point<f64, D> {
        crate::na::center(&self.mins, &self.maxs)
    }

    /// Returns the full span of the box on each axis, which is `maxs - mins`.
    #[inline]
    pub fn extents(&self) -> SVector<f64, D> {
        self.maxs - self.mins
    }

    /// Returns half of the full span of the box on each axis. This is the form an oriented box is
    /// built from, and differs from `extents` by a factor of two.
    #[inline]
    pub fn half_extents(&self) -> SVector<f64, D> {
        self.extents() * 0.5
    }

    /// Returns the volume of the box, which is the product of its extents. In 2D this is the area.
    #[inline]
    pub fn volume(&self) -> f64 {
        self.extents().product()
    }

    /// Enlarges this box in place so that it also contains the given point.
    ///
    /// # Arguments
    ///
    /// * `point`: the point to include in the box
    pub fn take_point(&mut self, point: Point<f64, D>) {
        self.mins = self.mins.inf(&point);
        self.maxs = self.maxs.sup(&point);
    }

    /// Returns true if the point lies inside the box or on its boundary. The boundary counts as
    /// inside, so a point sitting on a face is contained.
    ///
    /// # Arguments
    ///
    /// * `point`: the point to test
    ///
    /// returns: bool
    #[inline]
    pub fn contains_local_point(&self, point: &Point<f64, D>) -> bool {
        for i in 0..D {
            if point[i] < self.mins[i] || point[i] > self.maxs[i] {
                return false;
            }
        }

        true
    }

    /// Returns true if any part of the other box lies inside this one or touches it.
    ///
    /// # Arguments
    ///
    /// * `other`: the box to test against
    ///
    /// returns: bool
    #[inline]
    pub fn intersects(&self, other: &Self) -> bool {
        crate::na::partial_le(&self.mins, &other.maxs)
            && crate::na::partial_ge(&self.maxs, &other.mins)
    }

    /// Returns true if the other box lies entirely inside this one, touching allowed.
    ///
    /// # Arguments
    ///
    /// * `other`: the box to test against
    ///
    /// returns: bool
    #[inline]
    pub fn contains(&self, other: &Self) -> bool {
        crate::na::partial_le(&self.mins, &other.mins)
            && crate::na::partial_ge(&self.maxs, &other.maxs)
    }

    /// Enlarges this box in place so that it also contains the other box.
    ///
    /// # Arguments
    ///
    /// * `other`: the box to absorb
    #[inline]
    pub fn merge(&mut self, other: &Self) {
        self.mins = self.mins.inf(&other.mins);
        self.maxs = self.maxs.sup(&other.maxs);
    }

    /// Returns the smallest box containing both this box and the other one.
    ///
    /// # Arguments
    ///
    /// * `other`: the box to merge with
    ///
    /// returns: `Aabb<D>`
    #[inline]
    pub fn merged(&self, other: &Self) -> Self {
        Self {
            mins: self.mins.inf(&other.mins),
            maxs: self.maxs.sup(&other.maxs),
        }
    }

    /// Grows the box in place by the given margin on every side.
    ///
    /// # Arguments
    ///
    /// * `amount`: the distance to move each face outwards, which must not be negative
    ///
    /// # Panics
    ///
    /// Panics if `amount` is negative.
    #[inline]
    pub fn loosen(&mut self, amount: f64) {
        assert!(amount >= 0.0, "The loosening margin must be positive.");
        self.mins += SVector::repeat(-amount);
        self.maxs += SVector::repeat(amount);
    }

    /// Returns a copy of the box grown by the given margin on every side.
    ///
    /// # Arguments
    ///
    /// * `amount`: the distance to move each face outwards, which must not be negative
    ///
    /// returns: `Aabb<D>`
    ///
    /// # Panics
    ///
    /// Panics if `amount` is negative.
    #[inline]
    pub fn loosened(&self, amount: f64) -> Self {
        let mut result = *self;
        result.loosen(amount);
        result
    }

    /// Shrinks the box in place by the given margin on every side.
    ///
    /// # Arguments
    ///
    /// * `amount`: the distance to move each face inwards, which must not be negative
    ///
    /// # Panics
    ///
    /// Panics if `amount` is negative, or if it is large enough to turn the box inside out.
    #[inline]
    pub fn tighten(&mut self, amount: f64) {
        assert!(amount >= 0.0, "The tightening margin must be positive.");
        self.mins += SVector::repeat(amount);
        self.maxs += SVector::repeat(-amount);
        assert!(
            crate::na::partial_le(&self.mins, &self.maxs),
            "The tightening margin is to large."
        );
    }

    /// Returns a copy of the box shrunk by the given margin on every side.
    ///
    /// # Arguments
    ///
    /// * `amount`: the distance to move each face inwards, which must not be negative
    ///
    /// returns: `Aabb<D>`
    ///
    /// # Panics
    ///
    /// Panics if `amount` is negative, or if it is large enough to turn the box inside out.
    #[inline]
    pub fn tightened(&self, amount: f64) -> Self {
        let mut result = *self;
        result.tighten(amount);
        result
    }
}

impl Aabb<2> {
    /// Returns the four corners of the box, counterclockwise from `mins`:
    /// ```text
    ///    y          3 - 2
    ///    |          |   |
    ///    ___ x      0 - 1
    /// ```
    #[inline]
    pub fn vertices(&self) -> [Point<f64, 2>; 4] {
        [
            Point::<f64, 2>::new(self.mins.x, self.mins.y),
            Point::<f64, 2>::new(self.maxs.x, self.mins.y),
            Point::<f64, 2>::new(self.maxs.x, self.maxs.y),
            Point::<f64, 2>::new(self.mins.x, self.maxs.y),
        ]
    }
}

impl Aabb<3> {
    /// Returns the eight corners of the box, in a right-handed coordinate system:
    /// ```text
    ///    y             3 - 2
    ///    |           7 - 6 |
    ///    ___ x       |   | 1  (the zero is below 3 and on the left of 1,
    ///   /            4 - 5     hidden by the 4-5-6-7 face.)
    ///  z
    /// ```
    #[inline]
    pub fn vertices(&self) -> [Point<f64, 3>; 8] {
        [
            Point::<f64, 3>::new(self.mins.x, self.mins.y, self.mins.z),
            Point::<f64, 3>::new(self.maxs.x, self.mins.y, self.mins.z),
            Point::<f64, 3>::new(self.maxs.x, self.maxs.y, self.mins.z),
            Point::<f64, 3>::new(self.mins.x, self.maxs.y, self.mins.z),
            Point::<f64, 3>::new(self.mins.x, self.mins.y, self.maxs.z),
            Point::<f64, 3>::new(self.maxs.x, self.mins.y, self.maxs.z),
            Point::<f64, 3>::new(self.maxs.x, self.maxs.y, self.maxs.z),
            Point::<f64, 3>::new(self.mins.x, self.maxs.y, self.maxs.z),
        ]
    }
}
