use crate::common::points::{dist, finite_query_point, max_point_in_direction};
use crate::common::{FromParry, ToParry};
use crate::common::{Intersection, PCoords};
use crate::geom2::Aabb2;
use crate::geom2::line2::slab_method2;
use crate::geom2::{LineOps2, intersection_param};
use crate::{CurveStation2, Iso2, Point2, Polyline2, Result, SurfacePoint2, Vector2};
use parry2d_f64::partitioning::TraversalAction;
use parry2d_f64::query::{PointQueryWithLocation, distance};

impl Polyline2 {
    /// Returns the `CurveStation2` whose point is closest to `test_point`.
    ///
    /// # Arguments
    ///
    /// * `test_point`: The reference point to project onto the curve.
    ///
    /// returns: CurveStation2
    pub fn at_closest_to_point(&self, test_point: &impl PCoords<2>) -> CurveStation2<'_> {
        let p = finite_query_point(test_point);
        let (prj, loc) = self
            .shape
            .project_local_point_and_get_location(p.to_parry(), false);
        let (edge_index, sp) = loc;
        let dir = self.dir_of_edge(edge_index as usize);

        CurveStation2::new(
            Point2::from_parry(prj.point),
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
        let test_point = &finite_query_point(test_point);
        let (prj, _) = self
            .shape
            .project_local_point_and_get_location(test_point.to_parry(), false);
        dist(&Point2::from_parry(prj.point), test_point)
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
    /// use engeom::geom2::{Polyline2, Point2, SurfacePoint2, Vector2};
    /// let p = vec![Point2::new(-10.0, 0.0), Point2::new(-5.0, 11.0), Point2::new(-10.0, 12.0)];
    /// let curve = Polyline2::from_points(&p, 1e-6, false).unwrap();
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

            if !slab_method2(&Aabb2::from_parry(node.aabb()), &line.origin(), &r_inv) {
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

    /// The shortest distance between this curve and another.
    ///
    /// The result is never negative, and is zero when the two curves touch or cross. Two curves
    /// which cross come back at zero only within rounding, so a caller must not test the result
    /// against zero for equality.
    ///
    /// A curve is a curve and not the region it may enclose, so a closed curve lying wholly inside
    /// another is at the distance to the nearest wall rather than at zero.
    ///
    /// # Arguments
    ///
    /// * `other`: the curve to measure to
    ///
    /// returns: `Result<f64>`, failing only if the underlying geometry library cannot measure this
    /// pair of shapes
    pub fn distance_to_other(&self, other: &Polyline2) -> Result<f64> {
        let identity = Iso2::identity().to_parry();
        Ok(distance(&identity, &self.shape, &identity, &other.shape)?.distance)
    }
}

impl<T: LineOps2> Intersection<T, Vec<(f64, usize)>> for Polyline2 {
    fn intersection(&self, other: T) -> Vec<(f64, usize)> {
        self.intersections_with_line(&other)
    }
}

fn intersect_with_edge(curve: &Polyline2, line: &impl LineOps2, edge_index: usize) -> Option<f64> {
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
    use crate::common::random_geometry::RandomGeometry2;
    use crate::geom2::Ray2;
    use crate::polyline2;
    use approx::assert_relative_eq;

    #[test]
    fn intersection_simple() {
        let curve = Polyline2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();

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
        let curve = Polyline2::from_points(&sample_points(&sample1()), 1e-6, false).unwrap();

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

    // --- Distance from a point to the curve ---------------------------------------------------

    /// The closest point on the segment `a` to `b`, clamped to its ends, computed directly so
    /// that it owes nothing to the projection being tested.
    fn manual_closest_point_on_segment(a: Point2, b: Point2, p: Point2) -> Point2 {
        let v = b - a;
        let f = ((p - a).dot(&v) / v.norm_squared()).clamp(0.0, 1.0);
        a + v * f
    }

    /// The distance from `p` to the nearest point on any edge of the curve, found by testing
    /// every edge.
    fn manual_dist_to_curve(curve: &Polyline2, p: Point2) -> f64 {
        let mut best = f64::MAX;
        for i in 0..curve.points().len() - 1 {
            let c = manual_closest_point_on_segment(curve.points()[i], curve.points()[i + 1], p);
            best = best.min(dist(&c, &p));
        }
        best
    }

    #[test]
    fn dist_to_point_is_the_distance_to_the_nearest_edge() {
        let curve = uneven_corner();

        // Off the middle of the long edge, where the answer is the perpendicular distance and
        // not the distance to either of its vertices
        assert_relative_eq!(
            curve.dist_to_point(&Point2::new(2.0, 1.5)),
            1.5,
            epsilon = 1e-12
        );

        // Past the far end, where the nearest thing on the curve is the last vertex rather than
        // anywhere in an edge's interior
        assert_relative_eq!(
            curve.dist_to_point(&Point2::new(4.0, 3.0)),
            2.0,
            epsilon = 1e-12
        );

        // A vertex of the curve is at zero distance from it
        assert_relative_eq!(
            curve.dist_to_point(&Point2::new(4.0, 0.0)),
            0.0,
            epsilon = 1e-12
        );

        // Then a sweep over a closed curve against testing every edge, which catches a
        // projection landing on the wrong edge as well as one landing in the wrong place on the
        // right edge. A closed curve has an inside, so this covers both sides of the wall.
        let ring = Polyline2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();
        let mut rg = RandomGeometry2::from_seed(7);
        let aabb = ring.aabb();
        let center = aabb.center();
        let reach = aabb.half_extents().max() * 2.0;
        for _ in 0..2000 {
            let p = center + rg.vector::<2>(reach);
            assert_relative_eq!(
                ring.dist_to_point(&p),
                manual_dist_to_curve(&ring, p),
                epsilon = 1e-9
            );

            // The station's own point has to be the thing that distance was measured to
            let station = ring.at_closest_to_point(&p);
            assert_relative_eq!(
                dist(&station.point(), &p),
                ring.dist_to_point(&p),
                epsilon = 1e-9
            );
        }
    }

    /// A `NaN` coordinate reaches the same unwrap in the geometry library that the mesh
    /// projections do, so a curve panics on one too. Contract 6 in PARRY_MIGRATION.md: parry
    /// 0.31.1 replaces that unwrap with a fallback, and `Polyline` got it along with `TriMesh`.
    #[test]
    #[should_panic]
    fn dist_to_point_panics_on_a_nan_point() {
        uneven_corner().dist_to_point(&Point2::new(f64::NAN, 0.0));
    }

    #[test]
    #[should_panic]
    fn at_closest_to_point_panics_on_an_infinite_point() {
        uneven_corner().at_closest_to_point(&Point2::new(f64::INFINITY, 0.0));
    }

    // --- Distance between two curves -----------------------------------------------------------
    //
    // `distance_to_other` asks the geometry library for the distance between the two underlying
    // shapes and reports it. The answer is documented as non-negative, and zero when the shapes
    // touch or penetrate.
    //
    // These tests were written against the older formulation, which asked instead for the closest
    // pair of points with a margin of `f64::MAX` and matched on a three variant answer: a disjoint
    // pair became `f64::MAX`, an intersecting pair became zero, and anything else was the measured
    // gap. Measured on parry 0.25.1, every pair of curves tried came back through the third arm,
    // so the first two were unreachable and the second test below exists to say that the
    // `f64::MAX` sentinel never escaped into a caller's hands. parry 0.31 answers a plain distance
    // with no sentinel to escape, so that arm is gone rather than merely unreachable; the test is
    // kept because its other three assertions, finiteness, symmetry, and the closest vertex pair
    // as an upper bound, say what the query means and are not otherwise covered.
    //
    // Note that crossing curves come back near zero rather than at zero (1.1e-16 for the case
    // below), so a caller must not test the result against zero for equality.

    #[test]
    fn distance_to_other_measures_the_gap_between_two_curves() {
        let unit_square = Polyline2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();

        // Clear of the square, where the gap runs between a vertex of each
        let away = polyline2!((10, 0), (11, 0)).unwrap();
        assert_relative_eq!(
            unit_square.distance_to_other(&away).unwrap(),
            9.0,
            epsilon = 1e-12
        );

        // Wholly inside it. The curves do not touch, so the answer is the gap to the nearest
        // wall and not zero, which is what tells an enclosed curve apart from an intersecting one
        let inside =
            polyline2!(tol: 1e-6, closed: true; (0.4, 0.4), (0.6, 0.4), (0.6, 0.6), (0.4, 0.6))
                .unwrap();
        assert_relative_eq!(
            unit_square.distance_to_other(&inside).unwrap(),
            0.4,
            epsilon = 1e-12
        );

        // Starting on the square's own edge
        let touching = polyline2!((1, 0.5), (2, 0.5)).unwrap();
        assert_relative_eq!(
            unit_square.distance_to_other(&touching).unwrap(),
            0.0,
            epsilon = 1e-12
        );

        // The same curve twice, and a curve crossing clean through. Both are at zero within
        // rounding, but the crossing case is not bit for bit zero, so neither is asserted to be
        assert!(unit_square.distance_to_other(&unit_square).unwrap() < 1e-12);
        let crossing = polyline2!((0.5, -1), (0.5, 2)).unwrap();
        assert!(unit_square.distance_to_other(&crossing).unwrap() < 1e-12);
    }

    #[test]
    fn distance_to_other_always_measures_and_never_reports_a_disjoint_pair() {
        // A sentinel distance would be silent: a caller would see an absurd number rather than an
        // error. There is no longer an arm that could produce one, and this states that.
        let unit_square = Polyline2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();

        let mut rg = RandomGeometry2::from_seed(31);
        for _ in 0..200 {
            let other = unit_square.new_transformed_by(&rg.iso2(1000.0));

            let d = unit_square.distance_to_other(&other).unwrap();
            assert!(d.is_finite(), "distance was not finite");
            assert!(d < f64::MAX, "distance came back as a sentinel");

            // Measuring the other way round has to give the same answer
            let back = other.distance_to_other(&unit_square).unwrap();
            assert_relative_eq!(d, back, epsilon = 1e-9);

            // The closest pair of their vertices is an upper bound on the gap: the true
            // closest points can lie inside an edge, but never further apart than two vertices
            let mut closest_vertex_pair = f64::MAX;
            for a in unit_square.points() {
                for b in other.points() {
                    closest_vertex_pair = closest_vertex_pair.min(dist(a, b));
                }
            }
            assert!(
                d <= closest_vertex_pair + 1e-9,
                "{d} exceeds the closest vertex pair at {closest_vertex_pair}"
            );
        }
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
    fn wavy_ring() -> Polyline2 {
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
        Polyline2::from_points(&points, 1e-6, true).unwrap()
    }

    /// Intersects every edge of the curve in turn, with no bounding volume hierarchy involved,
    /// using the same engeom primitive that `intersections_with_line` uses on the candidates
    /// the traversal hands it. The results are sorted and deduplicated the same way, so the
    /// only difference between this and the real implementation is the pruning.
    fn every_edge_intersection(curve: &Polyline2, line: &impl LineOps2) -> Vec<(f64, usize)> {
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
    fn uneven_corner() -> Polyline2 {
        let points = [
            Point2::new(0.0, 0.0),
            Point2::new(4.0, 0.0),
            Point2::new(4.0, 1.0),
        ];
        Polyline2::from_points(&points, 1e-8, false).unwrap()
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
        let curve = Polyline2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();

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
