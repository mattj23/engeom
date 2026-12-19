use crate::common::points::{dist, max_point_in_direction};
use crate::common::{Intersection, PCoords};
use crate::geom2::line2::slab_method2;
use crate::geom2::{LineOps2, intersection_param};
use crate::{Curve2, CurveStation2, Iso2, Point2, Result, SurfacePoint2, Vector2};
use parry2d_f64::partitioning::TraversalAction;
use parry2d_f64::query::{ClosestPoints, PointQueryWithLocation, closest_points};

impl Curve2 {
    /// Returns the `CurveStation2` whose point is closest to `test_point`.
    ///
    /// # Arguments
    ///
    /// * `test_point`: The reference point to project onto the curve.
    ///
    /// returns: CurveStation2
    pub fn at_closest_to_point(&self, test_point: &impl PCoords<2>) -> CurveStation2<'_> {
        let p = Point2::from(test_point.coords());
        let (prj, loc) = self.shape.project_local_point_and_get_location(&p, false);
        let (edge_index, sp) = loc;
        let dir = self.dir_of_edge(edge_index as usize);

        CurveStation2::new(
            prj.point,
            dir,
            edge_index as usize,
            sp.barycentric_coordinates()[1],
            self,
        )
    }

    /// Returns the minimum distance from any point on the curve to `test_point`.
    ///
    /// # Arguments
    ///
    /// * `test_point`: The point to measure the distance to.
    ///
    /// returns: f64
    pub fn dist_to_point(&self, test_point: &Point2) -> f64 {
        let (prj, _) = self
            .shape
            .project_local_point_and_get_location(test_point, false);
        dist(&prj.point, test_point)
    }

    /// Find the point on the curve which is the maximum in the direction of the given vector.
    ///
    /// # Arguments
    ///
    /// * `vector`: The direction vector to search for the maximum point in
    ///
    /// returns: Option<(usize, OPoint<f64, Const<{ D }>>)>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn max_point_in_direction(&self, vector: &Vector2) -> Option<(usize, Point2)> {
        // TODO: there is probably a much more efficient way to do this using the bvh
        max_point_in_direction(self.points(), vector)
    }

    /// Find the maximum distance of any point on the curve in the direction of the given surface
    /// point normal, and return that distance. The maximum point is found identically to
    /// `max_point_in_direction()`, and then the distance is computed as the scalar projection of
    /// that maximum point onto the surface point. The result is the component of distance only in
    /// the direction of the normal.
    ///
    /// # Arguments
    ///
    /// * `surf_point`: the point and normal to use for the measurement
    ///
    /// returns: f64
    ///
    /// # Examples
    ///
    /// ```
    /// use approx::assert_relative_eq;
    /// use engeom::geom2::{Curve2, Point2, SurfacePoint2, Vector2};
    /// let p = vec![Point2::new(-10.0, 0.0), Point2::new(-5.0, 11.0), Point2::new(-10.0, 12.0)];
    /// let curve = Curve2::from_points(&p, 1e-6, false).unwrap();
    ///
    /// let test = SurfacePoint2::new_normalize(Point2::new(0.0, 0.0), Vector2::new(1.0, 0.0));
    ///
    /// let d = curve.max_dist_in_direction(&test);
    /// assert_relative_eq!(d, -5.0, epsilon = 1e-6);
    /// ```
    pub fn max_dist_in_direction(&self, surf_point: &SurfacePoint2) -> f64 {
        if let Some((_, p)) = self.max_point_in_direction(&surf_point.normal) {
            surf_point.scalar_projection(&p)
        } else {
            f64::NEG_INFINITY
        }
    }

    /// Performs an intersection between the curve and any entity implementing `LineOps2`. Returns
    /// a sorted, deduplicated list of intersections, each as a pair of values representing the
    /// distance along the line and the index of the edge where the intersection occurs.
    ///
    /// # Arguments
    ///
    /// * `line`: The line to intersect with the curve.
    ///
    /// returns: Vec<(f64, usize), Global>
    pub fn intersections_with_line(&self, line: &impl LineOps2) -> Vec<(f64, usize)> {
        let mut candidates = Vec::new();
        let r_inv = Vector2::new(1.0 / line.dir().x, 1.0 / line.dir().y);

        self.shape.bvh().traverse(|node| {
            if let Some(data) = node.leaf_data() {
                candidates.push(data)
            };

            if !slab_method2(&node.aabb(), &line.origin(), &r_inv) {
                TraversalAction::Prune
            } else {
                TraversalAction::Continue
            }
        });

        let mut results = Vec::new();
        for i in candidates.iter() {
            if let Some(t) = intersect_with_edge(self, line, *i as usize) {
                results.push((t, *i as usize));
            }
        }

        results.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        results.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-8 && a.1 == b.1);

        results
    }

    pub fn distance_to_other(&self, other: &Curve2) -> Result<f64> {
        let identity = Iso2::identity();
        let pair = closest_points(&identity, &self.shape, &identity, &other.shape, f64::MAX)?;
        match pair {
            ClosestPoints::Disjoint => Ok(f64::MAX),
            ClosestPoints::Intersecting => Ok(0.0),
            ClosestPoints::WithinMargin(a, b) => Ok(dist(&a, &b)),
        }
    }
}

impl<T: LineOps2> Intersection<T, Vec<(f64, usize)>> for Curve2 {
    fn intersection(&self, other: T) -> Vec<(f64, usize)> {
        self.intersections_with_line(&other)
    }
}

fn intersect_with_edge(curve: &Curve2, line: &impl LineOps2, edge_index: usize) -> Option<f64> {
    let v0 = curve.points()[edge_index];
    let v1 = curve.points()[edge_index + 1];
    let dir = v1 - v0;
    if let Some((t0, t1)) = intersection_param(&line.origin(), &line.dir(), &v0, &dir) {
        if (0.0..=1.0).contains(&t1) {
            Some(t0)
        } else {
            None
        }
    } else {
        None
    }
}

#[cfg(test)]
mod tests {
    use super::super::tests::*;
    use super::*;
    use crate::Line2;
    use crate::geom2::Ray2;
    use approx::assert_relative_eq;

    #[test]
    fn intersection_simple() {
        let curve = Curve2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();

        let line = Line2::new([0.5, 0.0].into(), [0.0, 1.0].into());
        let intersections = curve
            .intersections_with_line(&line)
            .iter()
            .map(|i| i.0)
            .collect::<Vec<_>>();
        assert_eq!(intersections.len(), 2);

        assert_relative_eq!(intersections[0], 0.0, epsilon = 1e-6);
        assert_relative_eq!(intersections[1], 1.0, epsilon = 1e-6);
    }

    #[test]
    fn intersection_edge() {
        // Verifies that the edge of the curve still intersects the line. If this fails, it may
        // indicate an issue with the slab method of the AABB when taking an intersection with
        // a line coincident with the bounding volume's edge.
        let curve = Curve2::from_points(&sample_points(&sample1()), 1e-6, false).unwrap();

        let line = Line2::new([0.0, 0.0].into(), [0.0, 1.0].into());
        let intersections = curve
            .intersections_with_line(&line)
            .iter()
            .map(|i| i.0)
            .collect::<Vec<_>>();
        assert_eq!(intersections.len(), 2);

        assert_relative_eq!(intersections[0], 0.0, epsilon = 1e-6);
        assert_relative_eq!(intersections[1], 1.0, epsilon = 1e-6);
    }

    // --- The bounding volume traversal behind the intersection ------------------------------
    //
    // `intersections_with_line` walks the underlying library's bounding volume hierarchy and
    // prunes whole subtrees whose box the line misses. A pruning mistake does not fail loudly,
    // it just drops an intersection, so the traversal is checked against testing every edge.

    /// A closed, non-convex ring of 24 edges, with enough of them, pointing in enough
    /// directions, that the traversal has subtrees to prune rather than descending into all of
    /// them. Carried over from the `polyline2` module whose intersection routine this one
    /// replaced.
    fn wavy_ring() -> Curve2 {
        let points = [
            Point2::new(5.0, 0.0),
            Point2::new(3.5, 0.9),
            Point2::new(4.0, 2.3),
            Point2::new(3.3, 3.3),
            Point2::new(2.7, 4.7),
            Point2::new(1.7, 6.4),
            Point2::new(0.0, 5.9),
            Point2::new(-1.5, 5.7),
            Point2::new(-3.7, 6.4),
            Point2::new(-5.3, 5.3),
            Point2::new(-6.4, 3.7),
            Point2::new(-7.1, 1.9),
            Point2::new(-7.3, 0.0),
            Point2::new(-7.8, -2.1),
            Point2::new(-6.3, -3.7),
            Point2::new(-5.7, -5.7),
            Point2::new(-3.7, -6.3),
            Point2::new(-1.7, -6.2),
            Point2::new(-0.0, -7.2),
            Point2::new(1.5, -5.6),
            Point2::new(2.4, -4.2),
            Point2::new(3.9, -3.9),
            Point2::new(4.9, -2.9),
            Point2::new(4.9, -1.3),
        ];
        Curve2::from_points(&points, 1e-6, true).unwrap()
    }

    /// Intersects every edge of the curve in turn, with no bounding volume hierarchy involved,
    /// using the same engeom primitive that `intersections_with_line` uses on the candidates
    /// the traversal hands it. The results are sorted and deduplicated the same way, so the
    /// only difference between this and the real implementation is the pruning.
    fn every_edge_intersection(curve: &Curve2, line: &impl LineOps2) -> Vec<(f64, usize)> {
        let mut results = Vec::new();
        for i in 0..curve.points().len() - 1 {
            if let Some(t) = intersect_with_edge(curve, line, i) {
                results.push((t, i));
            }
        }
        results.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap());
        results.dedup_by(|a, b| (a.0 - b.0).abs() < 1e-8 && a.1 == b.1);
        results
    }

    #[test]
    fn intersections_with_line_finds_everything_testing_every_edge_finds() {
        use std::f64::consts::PI;

        let curve = wavy_ring();

        let mut total_hits = 0;
        for i in 1..360 {
            let origin = Iso2::rotation(i as f64 / 180.0 * PI) * Point2::new(10.0, 0.0);
            for j in 1..360 {
                let dir = Iso2::rotation(j as f64 / 180.0 * PI) * Vector2::new(1.0, 0.0);
                let line = Ray2::new(origin, dir);

                let mut expected = every_edge_intersection(&curve, &line);
                let mut actual = curve.intersections_with_line(&line);

                // A ray that lands on a vertex hits the two edges that meet there at the same
                // distance, and which of the pair comes first is whatever order the traversal
                // handed them over in. Both entries are correct, so the tie is broken here
                // rather than asserted on.
                let by_t_then_edge = |a: &(f64, usize), b: &(f64, usize)| a.partial_cmp(b).unwrap();
                expected.sort_by(by_t_then_edge);
                actual.sort_by(by_t_then_edge);

                assert_eq!(
                    actual.len(),
                    expected.len(),
                    "ray {i}, {j} found {} intersections instead of {}",
                    actual.len(),
                    expected.len()
                );
                for (a, e) in actual.iter().zip(expected.iter()) {
                    assert_relative_eq!(a.0, e.0, epsilon = 1e-9);
                    assert_eq!(a.1, e.1, "ray {i}, {j} named the wrong edge");
                }
                total_hits += actual.len();
            }
        }

        // A guard on the fixture rather than on the code: if the rays stopped reaching the
        // curve, every comparison above would hold trivially.
        assert!(total_hits > 100_000, "only {total_hits} intersections");
    }

    #[test]
    fn intersections_with_line_reports_the_edge_the_crossing_is_on() {
        let curve = wavy_ring();
        let line = Ray2::new(Point2::new(-20.0, 0.35), Vector2::new(1.0, 0.0));

        let results = curve.intersections_with_line(&line);
        assert!(results.len() >= 2, "expected the ray to cross the ring");

        for (t, index) in results {
            let point = line.at(t);
            let a = curve.points()[index];
            let b = curve.points()[index + 1];

            // The crossing has to lie on the segment the index names, which both bounds the
            // index to the curve's own edge list and pins which vertex an edge starts at
            let v = b - a;
            let f = (point - a).dot(&v) / v.norm_squared();
            assert!(
                (-1e-9..=1.0 + 1e-9).contains(&f),
                "fraction {f} off edge {index}"
            );
            assert_relative_eq!(point, a + v * f, epsilon = 1e-9);
        }
    }

    // --- Where a projection lands on the curve ---------------------------------------------
    //
    // `at_closest_to_point` reads a station's edge index and its fraction along that edge
    // positionally out of what the underlying library returns, and the fraction decides
    // `length_along` and everything built on it. These tests state the convention in engeom's
    // own terms: the index is the vertex the station follows, and the fraction is measured
    // forward from that vertex.

    /// An open curve whose two edges have different lengths, so that an index, a fraction, and a
    /// length along the curve cannot be mistaken for one another.
    fn uneven_corner() -> Curve2 {
        let points = [
            Point2::new(0.0, 0.0),
            Point2::new(4.0, 0.0),
            Point2::new(4.0, 1.0),
        ];
        Curve2::from_points(&points, 1e-8, false).unwrap()
    }

    #[test]
    fn at_closest_to_point_measures_its_fraction_from_the_preceding_vertex() {
        let curve = uneven_corner();

        // A quarter of the way along the long edge. Measured from the far end instead, the
        // fraction would be 0.75 and the length along the curve 3.0.
        let station = curve.at_closest_to_point(&Point2::new(1.0, 0.5));
        assert_eq!(station.index(), 0);
        assert_relative_eq!(station.fraction(), 0.25, epsilon = 1e-12);
        assert_relative_eq!(station.length_along(), 1.0, epsilon = 1e-12);
        assert_relative_eq!(station.point(), Point2::new(1.0, 0.0), epsilon = 1e-12);

        // Three quarters along the short edge, which starts 4.0 into the curve
        let station = curve.at_closest_to_point(&Point2::new(4.5, 0.75));
        assert_eq!(station.index(), 1);
        assert_relative_eq!(station.fraction(), 0.75, epsilon = 1e-12);
        assert_relative_eq!(station.length_along(), 4.75, epsilon = 1e-12);
        assert_relative_eq!(station.point(), Point2::new(4.0, 0.75), epsilon = 1e-12);
    }

    #[test]
    fn at_closest_to_point_agrees_with_at_length_around_a_closed_curve() {
        let curve = Curve2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();

        // Offset by half a step to stay off the vertices, where a station can be reported either
        // at the end of one edge or the start of the next and both are correct
        for i in 0..40 {
            let length = curve.length() * (i as f64 + 0.5) / 40.0;
            let expected = curve.at_length(length).unwrap();

            let station = curve.at_closest_to_point(&expected.point());
            assert_relative_eq!(station.length_along(), length, epsilon = 1e-9);
            assert_relative_eq!(station.point(), expected.point(), epsilon = 1e-9);
            assert_eq!(station.index(), expected.index());
            assert_relative_eq!(station.fraction(), expected.fraction(), epsilon = 1e-9);
        }
    }
}
