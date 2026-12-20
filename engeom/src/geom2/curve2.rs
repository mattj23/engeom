//! This module holds the [`Curve2`] trait, which is the category that the concrete 2D curve types
//! of this crate belong to.
//!
//! A curve, in the sense of ISO 10303-42, is a continuous 1-manifold embedded in space. In 2D that
//! manifold has a length along which it can be parameterized, a position in the plane at every
//! length, a tangent direction, and, because a 1-manifold in 2D divides the local space in half, a
//! surface normal. The trait is the set of operations which every such entity can answer, and
//! which code that does not care which kind of curve it holds can be written against.
//!
//! `engeom` has five implementors today. [`Segment2`](crate::Segment2) and
//! [`Arc2`](crate::Arc2) are the analytic pieces a composite curve is built from,
//! [`Circle2`](crate::Circle2) is the one closed analytic curve, [`Polyline2`](crate::Polyline2) is
//! the sampled form, and [`CompositeCurve2`](crate::geom2::CompositeCurve2) is a sequence of
//! others joined end to end. The last of these holds its elements as `Box<dyn Curve2>`, so any of
//! the others, a polyline and another composite included, can serve as one of its elements.
//!
//! # Positions, not cursors
//!
//! Every query here answers a [`Manifold1Pos2`], which is a plain value describing a position on
//! the manifold. `Polyline2` also has a [`CurveStation2`](crate::CurveStation2), which is a cursor
//! borrowing the curve and able to walk along it by index, and its inherent methods of the same
//! names answer that instead. The two are deliberately kept apart: a position is what a curve of
//! unknown kind can promise, while a cursor needs the vertex structure that only a polyline has.
//!
//! The consequence is that `polyline.at_length(l)` and `Curve2::at_length(&polyline, l)` are both
//! valid and return different types, the inherent method winning when the receiver's type is
//! known. Generic code gets the position, code written against the polyline keeps the cursor.
//!
//! # The length domain
//!
//! A curve's domain is `[0, length()]`. [`Curve2::at_length`] answers `None` outside it rather
//! than extrapolating, which is what both of the sequence types did before this trait existed.
//! Where extrapolation off the end of an analytic piece is wanted, the piece's own parameterized
//! accessors provide it: [`Segment2::at_t`](crate::Segment2::at_t) and
//! [`Arc2::point_at_fraction`](crate::Arc2::point_at_fraction) are both defined outside `[0, 1]`.

use crate::Point2;
use crate::common::PCoords;
use crate::geom2::{Aabb2, Manifold1Pos2};

/// A continuous 1-manifold embedded in 2D space, parameterized by its length.
///
/// This is the category that [`Segment2`](crate::geom2::Segment2), [`Arc2`](crate::Arc2),
/// [`Circle2`](crate::Circle2), [`Polyline2`](crate::Polyline2) and
/// [`CompositeCurve2`](crate::geom2::CompositeCurve2) all belong to, named after the `curve`
/// supertype of ISO 10303-42. Every query answers a [`Manifold1Pos2`], a plain value, rather than
/// a cursor: a position is what a curve of unknown kind can promise, while the
/// [`CurveStation2`](crate::CurveStation2) a polyline also offers needs the vertex structure that
/// only a polyline has. The consequence is that `polyline.at_length(l)` and
/// `Curve2::at_length(&polyline, l)` are both valid and answer different types, the inherent
/// method winning wherever the receiver's type is known.
///
/// A curve's domain is `[0, length()]`, and [`Curve2::at_length`] answers `None` outside it rather
/// than extrapolating. Where extrapolation off the end of an analytic piece is wanted, the piece's
/// own parameterized accessors provide it: [`Segment2::at_t`](crate::geom2::Segment2::at_t) and
/// [`Arc2::pos_at_length`](crate::Arc2::pos_at_length) are both defined outside the domain.
pub trait Curve2: Send + Sync {
    /// The total length of the curve's manifold domain. For a line segment this is the distance
    /// between its end points, for an arc its arc length, and for a sequence the sum of its
    /// elements' lengths.
    fn length(&self) -> f64;

    /// The position at a given length along the curve, or `None` if `length` falls outside the
    /// domain `[0, self.length()]`.
    ///
    /// # Arguments
    ///
    /// * `length`: the length along the curve, measured from its start
    ///
    /// returns: Option<Manifold1Pos2>
    fn at_length(&self, length: f64) -> Option<Manifold1Pos2>;

    /// The position on the curve closest to a test position in 2D space. A projection which falls
    /// past either end of an open curve clamps to that end, landing at a length of exactly `0.0`
    /// or exactly `self.length()`.
    ///
    /// # Arguments
    ///
    /// * `point`: the test point to find the closest position to
    ///
    /// returns: Manifold1Pos2
    fn at_closest_to_point(&self, point: &dyn PCoords<2>) -> Manifold1Pos2;

    /// The axis-aligned bounding box of the curve.
    fn aabb(&self) -> Aabb2;

    /// Points representing the geometry of the curve, with `tol` the maximum deviation between
    /// the theoretical geometry and the linear interpolation between the points returned. On an
    /// entity which is already linear, such as a segment or a polyline, `tol` has no effect
    /// because the points reproduce the geometry outright. On curved geometry there is a chordal
    /// error which depends on the radius and the spacing, and the points will be placed densely
    /// enough to hold that error below `tol`.
    ///
    /// # Arguments
    ///
    /// * `tol`: the maximum deviation between the theoretical geometry and the polyline through
    ///   the returned points. Lowering this value produces more points.
    ///
    /// returns: Vec<Point2>
    fn to_points(&self, tol: f64) -> Vec<Point2>;

    /// Whether the curve is a closed loop which wraps back onto itself. A closed curve has no
    /// ends, so a projection onto it never clamps, and in 2D it divides the plane into an inside
    /// and an outside.
    fn is_closed(&self) -> bool {
        false
    }

    /// The position at the start of the curve.
    fn at_start(&self) -> Manifold1Pos2 {
        self.at_length(0.0)
            .expect("a curve must have a position at the start of its own domain")
    }

    /// The position at the end of the curve.
    fn at_end(&self) -> Manifold1Pos2 {
        self.at_length(self.length())
            .expect("a curve must have a position at the end of its own domain")
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::random_geometry::RandomGeometry2;
    use crate::geom2::align2::is_curve_endpoint;
    use crate::geom2::{CompositeCurve2, Segment2};
    use crate::{Arc2, Circle2, Polyline2};
    use approx::assert_relative_eq;
    use std::f64::consts::{PI, TAU};

    fn polyline(pts: &[(f64, f64)], closed: bool) -> Polyline2 {
        let pts = pts
            .iter()
            .map(|(x, y)| Point2::new(*x, *y))
            .collect::<Vec<_>>();
        Polyline2::from_points(&pts, 1e-8, closed).unwrap()
    }

    #[test]
    fn a_composite_takes_a_polyline_as_an_element() {
        // Two sides of a unit square as a polyline, the third as a segment that continues it.
        let strand = polyline(&[(0.0, 0.0), (1.0, 0.0), (1.0, 1.0)], false);
        let lid = Segment2::new(&Point2::new(1.0, 1.0), &Point2::new(0.0, 1.0)).unwrap();

        let elements: Vec<(u32, Box<dyn Curve2>)> = vec![(0, Box::new(strand)), (1, Box::new(lid))];
        let composite = CompositeCurve2::try_new(elements, false).unwrap();

        assert_relative_eq!(composite.length(), 3.0, epsilon = 1e-12);
        assert_relative_eq!(
            composite.at_length(0.5).unwrap().point,
            Point2::new(0.5, 0.0),
            epsilon = 1e-12
        );
        assert_relative_eq!(
            composite.at_length(2.5).unwrap().point,
            Point2::new(0.5, 1.0),
            epsilon = 1e-12
        );
    }

    #[test]
    fn a_circle_is_a_closed_curve_of_its_own_circumference() {
        let c = Circle2::new(1.0, 2.0, 3.0);
        assert!(c.is_closed());
        assert_relative_eq!(Curve2::length(&c), TAU * 3.0, epsilon = 1e-12);

        // The domain wraps: its end is its start.
        let start = c.at_start();
        let end = c.at_end();
        assert_relative_eq!(start.point, end.point, epsilon = 1e-12);
    }

    #[test]
    fn a_circle_reports_a_closest_position_inside_its_own_domain() {
        let c = Circle2::new(0.0, 0.0, 2.0);

        // Directly below the center, which `angle_of_point` calls -pi/2 and the manifold domain
        // calls three quarters of the way around.
        let m = Curve2::at_closest_to_point(&c, &Point2::new(0.0, -5.0));
        assert_relative_eq!(m.point, Point2::new(0.0, -2.0), epsilon = 1e-12);
        assert_relative_eq!(m.l, 0.75 * TAU * 2.0, epsilon = 1e-12);
        assert!(m.l >= 0.0 && m.l < Curve2::length(&c));
    }

    #[test]
    fn an_arc_answers_none_outside_its_domain_but_still_extrapolates_on_request() {
        let arc = Arc2::from_circle(Circle2::new(0.0, 0.0, 1.0), 0.0, PI);
        assert_relative_eq!(Curve2::length(&arc), PI, epsilon = 1e-12);

        assert!(arc.at_length(-0.1).is_none());
        assert!(arc.at_length(PI + 0.1).is_none());
        assert!(arc.at_length(PI / 2.0).is_some());

        // The extrapolating form is still reachable under its own name, and continues around the
        // supporting circle.
        let past = arc.pos_at_length(PI + PI / 2.0);
        assert_relative_eq!(past.point, Point2::new(0.0, -1.0), epsilon = 1e-12);
    }

    /// The rule which decides whether an alignment match clamped to an open end used to read the
    /// station's edge index and fraction, and now reads the reported length against `0.0` and
    /// `length()` as exact values. This asserts that the two agree on randomly shaped curves, and
    /// so that the exact comparison is sound: each cumulative length is built as the one before it
    /// plus an edge length, and for `b = fl(a + e)` the difference `b - a` is exactly
    /// representable, which is what makes the interpolation at a fraction of `1.0` land back on
    /// `b` rather than beside it.
    #[test]
    fn stress_the_length_rule_agrees_with_the_index_rule_on_an_open_end() {
        let mut rng = RandomGeometry2::from_seed(0x0c0ffee);
        for _ in 0..500 {
            let n = 2 + (rng.positive(8.0) as usize);
            let mut pts = vec![Point2::new(0.0, 0.0)];
            for _ in 0..n {
                let last = *pts.last().unwrap();
                pts.push(last + rng.vector::<2>(10.0));
            }
            let curve = Polyline2::from_points(&pts, 1e-8, false).unwrap();

            for _ in 0..8 {
                let probe = Point2::from(rng.vector::<2>(40.0));
                let station = Polyline2::at_closest_to_point(&curve, &probe);
                let pos = Curve2::at_closest_to_point(&curve, &probe);

                let by_index = is_curve_endpoint(&station, &curve);
                let by_length = pos.l == 0.0 || pos.l == Curve2::length(&curve);
                assert_eq!(by_index, by_length);
            }
        }
    }

    #[test]
    fn the_trait_and_the_cursor_agree_on_a_polyline() {
        let curve = polyline(&[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (0.0, 2.0)], true);

        for k in 0..32 {
            let l = Curve2::length(&curve) * (k as f64) / 32.0;
            let station = Polyline2::at_length(&curve, l).unwrap();
            let pos = Curve2::at_length(&curve, l).unwrap();

            assert_relative_eq!(station.point(), pos.point, epsilon = 1e-12);
            assert_relative_eq!(station.normal(), pos.normal, epsilon = 1e-12);
            assert_relative_eq!(station.length_along(), pos.l, epsilon = 1e-12);
        }
    }
}
