//! In `engeom`, a composite curve is a continuous 1-manifold in 2D space, with a positive and a
//! negative side. A composite curve may be open or closed, which indicates whether the manifold is
//! a closed loop that wraps back onto itself.
//!
//! A composite curve is very similar to a [`Polyline2`], except that while a `Polyline2` is
//! composed entirely of line segments, a composite curve may consist of different types of
//! elements, all of which must implement the [`Curve2`] trait. In ISO 10303-42 these two are
//! siblings, `polyline` and `composite_curve`, which is where the name comes from, and a
//! `composite_curve` is itself a `curve`, which is why the elements and the sequence answer the
//! same trait here.
//!
//! In comparison to a `Polyline2`, a composite curve can represent curved geometry with
//! near-theoretical precision, and without the use of approximation through large amounts of
//! points.  When representing geometry with curved regions, a composite curve will generally be
//! more efficient and capable.
//!
//! Composite curves are defined through the [`BoundaryData2`] struct and its companion editing
//! handle, the [`BCursor`], which is an efficient way to define geometry while ensuring that the
//! continuity constraint isn't violated.  There are helper methods on `BCursor` which allow for
//! constructing complicated geometry, alongside simple methods for full control over segments and
//! arcs.
//!
//! Actual queryable geometry is represented by the [`CompositeCurve2`] struct, which contains a
//! vector of boxed dynamic `Curve2` instances. [`Segment2`] and [`Arc2`] are what the editing
//! types build, but any curve will serve as an element, a [`Circle2`](crate::Circle2), a
//! `Polyline2` or another composite included. The `CompositeCurve2` is most easily built from the
//! [`BoundaryData2::try_to_boundary`] method.  Once created, spatial queries and measurements can
//! be performed.
//!
//! Another important and useful feature is the ability to perform fitting of composite-curve
//! geometry to measured/observed geometry, like points. A common use for this ability is to try to
//! extract semantic or design meaning from observed data. For example, fitting a slot or square
//! hole to a cross-section in order to determine which points should be used to measure width. A
//! generalized implementation of fitting to points is provided in [`fit_boundary_to_points`].
//!
//! The editing and fitting types here still carry `Boundary` in their names (`BoundaryData2`,
//! `BoundaryEditor`, `BoundaryFit`, `fit_boundary_to_points` and their peers). That is deliberate
//! for now: they are a family and will move together rather than piecemeal. `CURVE_TAXONOMY.md`
//! records why the word is being freed, which is that a boundary is the edge of a region with an
//! area, not a shape in its own right.

mod construction;
mod data;
mod fitting;

use crate::common::PCoords;
use crate::common::points::dist;
use crate::geom2::{Aabb2, Curve2, Manifold1Pos2};
use crate::{Point2, Result};
use std::ops::Deref;

pub use construction::*;
pub use data::*;
pub use fitting::*;

/// Contains the geometry of a composite curve, which is a sequence of curves joined end to end,
/// and which is itself a curve that can be queried for distances, intersections, and so on.
pub struct CompositeCurve2 {
    elements: Vec<Box<dyn Curve2>>,
    ids: Vec<u32>,
    lengths: Vec<f64>,
    is_closed: bool,
}

impl CompositeCurve2 {
    pub fn try_new(elements: Vec<(u32, Box<dyn Curve2>)>, is_closed: bool) -> Result<Self> {
        if elements.is_empty() {
            return Err("A composite curve must have at least one element".into());
        }

        let mut items = Vec::new();
        let mut ids = Vec::new();

        let mut lengths = vec![0.0];
        let mut total_length = 0.0;
        for (id, element) in elements {
            total_length += element.length();
            lengths.push(total_length);
            items.push(element);
            ids.push(id);
        }

        Ok(Self {
            elements: items,
            ids,
            lengths,
            is_closed,
        })
    }

    pub fn get_element(&self, id: u32) -> Option<&dyn Curve2> {
        self.ids
            .iter()
            .position(|&x| x == id)
            .map(|index| self.elements[index].deref())
    }

    pub fn len(&self) -> usize {
        self.elements.len()
    }

    pub fn is_empty(&self) -> bool {
        self.elements.is_empty()
    }

    /// The position on the curve closest to a test position in 2D space, together with the id of
    /// the element that position falls on.
    ///
    /// [`Curve2::at_closest_to_point`] answers the same position without the id, which is what
    /// code that does not care about the element structure wants.
    ///
    /// # Arguments
    ///
    /// * `point`: the test point to find the closest position to
    ///
    /// returns: (u32, Manifold1Pos2)
    pub fn at_closest_to_point_with_id(&self, point: &dyn PCoords<2>) -> (u32, Manifold1Pos2) {
        let point = Point2::from(point.coords());
        let (k, _, m) = (0..self.elements.len())
            .map(|i| {
                let m = self.elements[i].at_closest_to_point(&point);
                let d = dist(&point, &m);

                (i, d, m)
            })
            .min_by(|a, b| a.1.partial_cmp(&b.1).unwrap())
            .unwrap();

        let length = self.lengths[k] + m.l;
        let id = self.ids[k];
        (
            id,
            Manifold1Pos2::new(length, m.point, m.direction, m.normal),
        )
    }
}

/// A composite curve is a sequence of curves joined end to end, so it answers the same trait its
/// own elements do and can serve as an element of another composite.
impl Curve2 for CompositeCurve2 {
    fn length(&self) -> f64 {
        *self.lengths.last().unwrap()
    }

    fn at_length(&self, length: f64) -> Option<Manifold1Pos2> {
        let pre_mod = if length < 0.0 || length > self.length() {
            None
        } else {
            let search = self
                .lengths
                .binary_search_by(|a| a.partial_cmp(&length).unwrap());
            match search {
                Ok(i) => {
                    if i == 0 {
                        Some(self.elements[0].at_start())
                    } else {
                        Some(self.elements[i - 1].at_end())
                    }
                }
                Err(next_i) => {
                    let i = next_i - 1;
                    let rem_l = length - self.lengths[i];
                    self.elements[i].at_length(rem_l)
                }
            }
        };

        pre_mod.map(|pr| Manifold1Pos2 { l: length, ..pr })
    }

    fn at_closest_to_point(&self, point: &dyn PCoords<2>) -> Manifold1Pos2 {
        self.at_closest_to_point_with_id(point).1
    }

    fn aabb(&self) -> Aabb2 {
        let mut aabb = self.elements[0].aabb();
        for element in self.elements.iter().skip(1) {
            aabb.merge(&element.aabb())
        }
        aabb
    }

    fn to_points(&self, tol: f64) -> Vec<Point2> {
        let mut points = vec![self.elements[0].at_start().point];
        for e in self.elements.iter() {
            let e_points = e.to_points(tol);
            points.extend(e_points.into_iter().skip(1));
        }

        points
    }

    fn is_closed(&self) -> bool {
        self.is_closed
    }

    fn at_start(&self) -> Manifold1Pos2 {
        self.elements[0].at_start()
    }

    fn at_end(&self) -> Manifold1Pos2 {
        let mut result = self.elements[self.elements.len() - 1].at_end();
        result.l = self.length();
        result
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Vector2;
    use crate::common::random_geometry::RandomGeometry2;
    use approx::assert_relative_eq;
    use std::f64::consts::PI;

    fn simple_data() -> BoundaryData2 {
        let mut data = BoundaryData2::new_open_xy(0.0, 0.0);
        data.add_seg_xy(1.0, 0.0);
        data.add_arc_xy(1.0, 0.5, 1.0, 1.0, false);
        data.add_seg_xy(0.0, 1.0);
        data
    }

    #[test]
    fn at_closest_has_correct_id() {
        let mut data = BoundaryData2::new_open(Point2::new(0.0, 0.0));
        let e0 = data.add_seg_xy(1.0, 0.0);
        let e1 = data.add_arc_xy(1.0, 0.5, 1.0, 1.0, false);
        let e2 = data.add_seg_xy(0.0, 1.0);
        let composite = data.try_to_boundary().unwrap();

        assert_eq!(
            e0,
            composite
                .at_closest_to_point_with_id(&Point2::new(0.5, 0.0))
                .0
        );
        assert_eq!(
            e1,
            composite
                .at_closest_to_point_with_id(&Point2::new(1.5, 0.5))
                .0
        );
        assert_eq!(
            e2,
            composite
                .at_closest_to_point_with_id(&Point2::new(0.5, 1.0))
                .0
        );
    }

    #[test]
    fn simple_composite_builds() {
        let data = simple_data();
        let composite = data.try_to_boundary().unwrap();
        let aabb = composite.aabb();
        assert_eq!(composite.elements.len(), 3);

        assert_relative_eq!(aabb.mins.x, 0.0);
        assert_relative_eq!(aabb.mins.y, 0.0);
        assert_relative_eq!(aabb.maxs.x, 1.5);
        assert_relative_eq!(aabb.maxs.y, 1.0);
    }

    #[test]
    fn simple_composite_length() {
        let data = simple_data();
        let composite = data.try_to_boundary().unwrap();
        let expected = 2.0 + PI / 2.0;

        assert_relative_eq!(composite.length(), expected, epsilon = 1e-12);
    }

    #[test]
    fn simple_composite_at_length_start() {
        let data = simple_data();
        let composite = data.try_to_boundary().unwrap();
        let m = composite.at_length(0.0).unwrap();
        assert_relative_eq!(Point2::origin(), m.point, epsilon = 1e-12);
        assert_relative_eq!(Vector2::x(), m.direction, epsilon = 1e-12)
    }

    #[test]
    fn simple_composite_at_length_middle() {
        let data = simple_data();
        let composite = data.try_to_boundary().unwrap();
        let m = composite.at_length(composite.length() / 2.0).unwrap();
        assert_relative_eq!(Point2::new(1.5, 0.5), m.point, epsilon = 1e-12);
        assert_relative_eq!(Vector2::y(), m.direction, epsilon = 1e-12)
    }

    #[test]
    fn simple_composite_at_length_end() {
        let data = simple_data();
        let composite = data.try_to_boundary().unwrap();
        let m = composite.at_length(composite.length()).unwrap();
        assert_relative_eq!(Point2::new(0.0, 1.0), m.point, epsilon = 1e-12);
        assert_relative_eq!(-Vector2::x(), m.direction, epsilon = 1e-12)
    }

    #[test]
    fn simple_composite_at_segment_end() {
        let data = simple_data();
        let composite = data.try_to_boundary().unwrap();
        let m = composite.at_length(1.0).unwrap();
        assert_relative_eq!(Point2::new(1.0, 0.0), m.point, epsilon = 1e-12);
        assert_relative_eq!(Vector2::x(), m.direction, epsilon = 1e-12)
    }

    #[test]
    fn stress_composite_length_closest_round_trip() {
        let data = simple_data();
        let composite = data.try_to_boundary().unwrap();
        let mut rng = RandomGeometry2::new();
        for _ in 0..1000 {
            let l = rng.positive(composite.length());
            let m = composite.at_length(l).unwrap();
            let l2 = composite.at_closest_to_point(&m.point).l;
            assert_relative_eq!(l, l2, epsilon = 1e-6);
        }
    }
}
