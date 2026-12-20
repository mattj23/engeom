use crate::common::domain_window::DomainWindowIter;
use crate::common::parry_conv::{point_vec3_to_parry, points3_from_parry};
use crate::common::points::{dist, finite_query_point, ramer_douglas_peucker};
use crate::common::{FromParry, ToParry};
use crate::errors::InvalidGeometry;
use crate::geom3::{Aabb3, Iso3, Plane3, Point3, UnitVec3};
use crate::io::{read_tc_curve3_file, write_tc_curve3_file};
use crate::{Func1, Polynomial, Resample, Result, Smoothing, SurfacePoint3, SvdBasis3};
use nalgebra::Unit;
use parry3d_f64::query::PointQueryWithLocation;
use parry3d_f64::shape::Polyline;
use std::path::Path;

#[derive(Copy, Clone)]
pub struct CurveStation3<'a> {
    point: Point3,

    direction: UnitVec3,

    index: usize,

    fraction: f64,

    curve: &'a Polyline3,
}

impl<'a> CurveStation3<'a> {
    fn new(
        point: Point3,
        direction: UnitVec3,
        index: usize,
        fraction: f64,
        curve: &'a Polyline3,
    ) -> Self {
        Self {
            point,
            direction,
            index,
            fraction,
            curve,
        }
    }

    pub fn point(&self) -> Point3 {
        self.point
    }

    pub fn direction(&self) -> UnitVec3 {
        self.direction
    }

    /// Returns a SurfacePoint3 at the same position in 3d space as the station, but with a normal
    /// pointing in the direction of the next vertex on the curve.
    pub fn direction_point(&self) -> SurfacePoint3 {
        SurfacePoint3::new(self.point, self.direction)
    }

    pub fn index(&self) -> usize {
        self.index
    }

    pub fn fraction(&self) -> f64 {
        self.fraction
    }

    pub fn curve(&self) -> &'a Polyline3 {
        self.curve
    }

    pub fn at_index(&self) -> Self {
        self.curve.at_vertex(self.index)
    }

    pub fn length_along(&self) -> f64 {
        let l = self.curve.lengths();
        l[self.index] + (l[self.index + 1] - l[self.index]) * self.fraction
    }

    pub fn plane(&self) -> Plane3 {
        Plane3::from_point_normal(&self.point, &self.direction)
    }

    pub fn is_front(&self) -> bool {
        self.length_along() < self.curve.tol
    }

    pub fn is_back(&self) -> bool {
        self.length_along() > self.curve.length() - self.curve.tol
    }
}

/// A 3-dimensional polygonal chain: a sequence of vertices and the straight segments which join
/// them. Its methods allow for convenient handling of distance searches, transformations and
/// resampling.
///
/// Unlike [`Polyline2`](crate::Polyline2) it has no surface normal, and no inside or outside: a
/// 1-manifold does not divide 3D space the way it divides the plane. There is no `Curve3` category
/// trait for it to belong to either, which waits on a second kind of 3D curve to make one worth
/// having; see `CURVE_TAXONOMY.md` in the repository root.
#[derive(Clone)]
pub struct Polyline3 {
    line: Polyline,
    lengths: Vec<f64>,
    tol: f64,
}

impl Polyline3 {
    pub fn vtx(&self, i: usize) -> Point3 {
        self.vertices()[i]
    }

    /// Returns the axis-aligned bounding box enclosing all curve vertices.
    pub fn aabb(&self) -> Aabb3 {
        Aabb3::from_parry(self.line.local_aabb())
    }

    pub fn new_transformed_by(&self, iso: &Iso3) -> Self {
        let points = self.vertices().iter().map(|p| iso * p).collect::<Vec<_>>();
        Self::from_points(&points, self.tol).unwrap()
    }

    pub fn from_points(points: &[Point3], tol: f64) -> Result<Self> {
        let mut points = points.to_vec();
        points.dedup_by(|a, b| dist(a, b) <= tol);
        if points.len() < 2 {
            return Err(Box::from(InvalidGeometry::NotEnoughPoints));
        }

        let line = Polyline::new(point_vec3_to_parry(points), None);
        let v = points3_from_parry(line.vertices());

        let mut lengths = vec![0.0];
        for i in 0..v.len() - 1 {
            let d = dist(&v[i + 1], &v[i]);
            lengths.push(lengths[i] + d);
        }

        Ok(Self { line, lengths, tol })
    }

    /// Read a curve from a tolerance-compressed `.tccurve3` file.
    ///
    /// The vertex positions are recovered within the tolerance the file was written at, and the
    /// curve's own chord tolerance is restored from it.
    ///
    /// # Failure
    ///
    /// A file holding more than one curve is refused rather than yielding its first, since
    /// returning part of a collection would silently discard the rest. Use
    /// [`crate::geom3::CurveGroup3::load_tccurve3`] for those.
    ///
    /// A `Polyline3` has no notion of being closed, so a file marked closed is refused rather than
    /// quietly flattened into an open curve.
    pub fn load_tccurve3(path: &Path) -> Result<Self> {
        read_tc_curve3_file(path)
    }

    /// Write this curve to a tolerance-compressed `.tccurve3` file.
    ///
    /// Vertex positions are quantized to the narrowest bit width per axis which keeps every one of
    /// them within `tol` of where it started. A smaller tolerance costs more bytes per vertex. The
    /// curve's chord tolerance travels alongside the points and is unaffected by this one, which is
    /// purely about storage.
    ///
    /// # Arguments
    ///
    /// * `path`: the path to write to, which is overwritten if it already exists
    /// * `tol`: the largest acceptable round-trip position error for any vertex, in the same units
    ///   as the coordinates
    ///
    /// returns: `Result<()>`
    pub fn save_tccurve3(&self, path: &Path, tol: f64) -> Result<()> {
        write_tc_curve3_file(path, self, tol)
    }

    pub fn count(&self) -> usize {
        self.vertices().len()
    }

    pub fn lengths(&self) -> &[f64] {
        &self.lengths
    }

    pub fn length(&self) -> f64 {
        *self.lengths.last().unwrap()
    }

    fn dir_of_edge(&self, edge_index: usize) -> UnitVec3 {
        Unit::new_normalize(self.vtx(edge_index + 1) - self.vtx(edge_index))
    }

    fn dir_of_vertex(&self, index: usize) -> UnitVec3 {
        if index == self.count() - 1 {
            self.dir_of_edge(index - 1)
        } else {
            self.dir_of_edge(index)
        }
    }

    fn at_vertex(&self, index: usize) -> CurveStation3<'_> {
        let (i, f) = if index == self.count() - 1 {
            (index - 1, 1.0)
        } else {
            (index, 0.0)
        };

        CurveStation3::new(
            self.vertices()[index],
            self.dir_of_vertex(index),
            i,
            f,
            self,
        )
    }

    pub fn at_length(&self, length: f64) -> Option<CurveStation3<'_>> {
        if length < 0.0 || length > self.length() {
            None
        } else {
            let search = self
                .lengths
                .binary_search_by(|l| l.partial_cmp(&length).unwrap());
            match search {
                Ok(index) => Some(self.at_vertex(index)),
                Err(next_index) => {
                    let index = next_index - 1;
                    let dir = self.dir_of_edge(index);
                    let remaining = length - self.lengths[index];
                    let f = remaining / (self.lengths[index + 1] - self.lengths[index]);
                    let point = self.vtx(index) + dir.into_inner() * remaining;
                    Some(CurveStation3::new(point, dir, index, f, self))
                }
            }
        }
    }

    pub fn at_fraction(&self, fraction: f64) -> Option<CurveStation3<'_>> {
        self.at_length(fraction * self.length())
    }

    pub fn at_closest_to_point(&self, test_point: &Point3) -> CurveStation3<'_> {
        let test_point = &finite_query_point(test_point);
        let (prj, loc) = self
            .line
            .project_local_point_and_get_location(test_point.to_parry(), false);
        let (edge_index, sp) = loc;
        CurveStation3::new(
            Point3::from_parry(prj.point),
            self.dir_of_edge(edge_index as usize),
            edge_index as usize,
            sp.barycentric_coordinates()[1],
            self,
        )
    }

    pub fn resample(&self, mode: Resample) -> Self {
        match mode {
            Resample::ByCount(n) => resample_by_count(self, n),
            Resample::BySpacing(l) => resample_by_spacing(self, l),
            Resample::ByMaxSpacing(lm) => resample_by_max_spacing(self, lm),
        }
    }

    pub fn dist_to_point(&self, test_point: &Point3) -> f64 {
        let test_point = &finite_query_point(test_point);
        let (prj, _) = self
            .line
            .project_local_point_and_get_location(test_point.to_parry(), false);
        dist(test_point, &Point3::from_parry(prj.point))
    }

    pub fn tol(&self) -> f64 {
        self.tol
    }

    pub fn vertices(&self) -> &[Point3] {
        points3_from_parry(self.line.vertices())
    }

    pub fn clone_points(&self) -> Vec<Point3> {
        self.vertices().to_vec()
    }

    pub fn at_front(&self) -> CurveStation3<'_> {
        self.at_vertex(0)
    }

    pub fn at_back(&self) -> CurveStation3<'_> {
        self.at_vertex(self.count() - 1)
    }

    pub fn iter(&self) -> Polyline3Iterator<'_> {
        Polyline3Iterator {
            curve: self,
            index: 0,
        }
    }

    pub fn simplify(&self, tol: f64) -> Self {
        let new_points = ramer_douglas_peucker(self.vertices(), tol);
        Self::from_points(&new_points, tol).unwrap()
    }

    pub fn smoothed(&self, mode: Smoothing) -> Result<Self> {
        match mode {
            Smoothing::Gaussian(_sigma) => {
                todo!()
            }
            Smoothing::Quadratic(window) => smooth_by_polynomial::<3>(self, window),
            Smoothing::Cubic(window) => smooth_by_polynomial::<4>(self, window),
        }
    }

    pub fn window_iter(&self, window_size: f64) -> DomainWindowIter<'_> {
        DomainWindowIter::new(self.lengths(), window_size)
    }
}

fn smooth_by_polynomial<const D: usize>(curve: &Polyline3, window_size: f64) -> Result<Polyline3> {
    let mut new_points = Vec::new();
    for window in curve.window_iter(window_size) {
        let points = window
            .iter()
            .map(|i| curve.vertices()[i])
            .collect::<Vec<_>>();

        if points.len() < 3 {
            new_points.push(curve.vertices()[window.index]);
            continue;
        }

        let svd = SvdBasis3::from_points(&points, None).ok_or("Failed to compute SVD basis")?;
        let svd_t = Iso3::from(&svd);

        let mut xs = Vec::new();
        let mut ys = Vec::new();
        for p in &points {
            let pt = svd_t * p;
            xs.push(pt.x);
            ys.push(pt.y);
        }

        let Some(poly) = Polynomial::<D>::least_squares(&xs, &ys, None) else {
            return Err("Failed to fit polynomial".into());
        };

        let x = (svd_t * curve.vertices()[window.index]).x;
        let y = poly.f(x);
        new_points.push(svd_t.inverse() * Point3::new(x, y, 0.0));
    }

    Polyline3::from_points(&new_points, curve.tol())
}

fn resample_by_max_spacing(curve: &Polyline3, max_spacing: f64) -> Polyline3 {
    // Find the number of points it will take to ensure that the spacing is less than the max
    // spacing
    let n = (curve.length() / max_spacing).ceil() as usize;
    resample_by_count(curve, n)
}

fn resample_by_spacing(curve: &Polyline3, spacing: f64) -> Polyline3 {
    let mut positions = Vec::new();
    let mut length = 0.0;
    while length < curve.length() {
        positions.push(length);
        length += spacing;
    }

    // Center
    let padding = (curve.length() - positions.last().unwrap()) / 2.0;
    for p in &mut positions {
        *p += padding;
    }

    resample_at_positions(curve, &positions)
}

fn resample_by_count(curve: &Polyline3, n: usize) -> Polyline3 {
    let mut positions = Vec::new();
    for i in 0..n {
        let f = i as f64 / (n - 1) as f64;
        positions.push(f * curve.length());
    }

    resample_at_positions(curve, &positions)
}

fn resample_at_positions(curve: &Polyline3, positions: &[f64]) -> Polyline3 {
    let mut points = Vec::new();
    for p in positions {
        let station = curve.at_length(*p).unwrap();
        points.push(station.point());
    }
    Polyline3::from_points(&points, curve.tol()).unwrap()
}

pub struct Polyline3Iterator<'a> {
    curve: &'a Polyline3,
    index: usize,
}

impl<'a> Iterator for Polyline3Iterator<'a> {
    type Item = CurveStation3<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.index < self.curve.count() {
            let result = self.curve.at_vertex(self.index);
            self.index += 1;
            Some(result)
        } else {
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::random_geometry::RandomGeometry3;
    use approx::assert_relative_eq;

    /// A closed unit square in the plane `z = z0`, with its first vertex repeated as its last,
    /// which is how a section of a mesh represents a loop.
    fn square_at(z0: f64) -> Polyline3 {
        let points = [
            Point3::new(0.0, 0.0, z0),
            Point3::new(1.0, 0.0, z0),
            Point3::new(1.0, 1.0, z0),
            Point3::new(0.0, 1.0, z0),
            Point3::new(0.0, 0.0, z0),
        ];
        Polyline3::from_points(&points, 1e-8).unwrap()
    }

    /// The container methods have to be a real path to the format, not just a forwarder that
    /// compiles: the chord tolerance is carried as file metadata rather than as geometry, so it is
    /// the thing most likely to be quietly lost.
    #[test]
    fn a_curve_round_trips_through_the_container_methods() {
        let curve = square_at(2.0);
        let path = std::env::temp_dir().join("engeom_polyline3_container.tccurve3");
        let tol = 1e-6;

        curve.save_tccurve3(&path, tol).unwrap();
        let back = Polyline3::load_tccurve3(&path).unwrap();

        assert_eq!(back.count(), curve.count());
        assert_relative_eq!(back.tol(), curve.tol(), epsilon = 1e-15);
        for (a, b) in curve.vertices().iter().zip(back.vertices().iter()) {
            assert_relative_eq!(a, b, epsilon = tol);
        }

        let _ = std::fs::remove_file(&path);
    }

    // --- What the underlying polyline is built from -----------------------------------------
    //
    // A `Polyline3` is a thin shell over the geometry library's own polyline, handed the points in
    // order with no index list. Nothing in engeom states that the polyline keeps those points as
    // given, so the whole type rests on it: `vertices()`, `vtx()`, `lengths()` and every station
    // index read straight out of that storage.

    /// Three collinear-free vertices with a fourth a hair away from the third, so that the
    /// tolerance has something to act on without the rest of the curve degenerating.
    fn with_a_near_duplicate() -> [Point3; 4] {
        [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(3.0, 1.0, 2.0),
            Point3::new(3.0, 1.0 + 1.0e-9, 2.0),
        ]
    }

    #[test]
    fn from_points_keeps_its_vertices_in_the_order_they_were_given() {
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(3.0, 1.0, 0.0),
            Point3::new(3.0, 1.0, 2.0),
            Point3::new(-1.0, 4.0, 2.0),
        ];
        let curve = Polyline3::from_points(&points, 1e-8).unwrap();

        assert_eq!(curve.count(), points.len());
        for (i, p) in points.iter().enumerate() {
            assert_relative_eq!(curve.vertices()[i], p, epsilon = 1e-15);
            assert_relative_eq!(curve.vtx(i), p, epsilon = 1e-15);
        }

        // The cumulative lengths are indexed the same way as the vertices, one entry per vertex,
        // starting at zero
        assert_eq!(curve.lengths().len(), points.len());
        assert_relative_eq!(curve.lengths()[0], 0.0, epsilon = 1e-15);
        let mut running = 0.0;
        for i in 0..points.len() - 1 {
            running += dist(&points[i], &points[i + 1]);
            assert_relative_eq!(curve.lengths()[i + 1], running, epsilon = 1e-12);
        }
        assert_relative_eq!(curve.length(), running, epsilon = 1e-12);
    }

    #[test]
    fn from_points_drops_a_vertex_within_tol_of_the_one_before_it() {
        let points = with_a_near_duplicate();

        // Loose enough to swallow the 1e-9 step between the last two
        let curve = Polyline3::from_points(&points, 1e-6).unwrap();
        assert_eq!(curve.count(), 3);
        assert_relative_eq!(curve.vertices()[2], points[2], epsilon = 1e-15);

        // Tight enough to keep it, which also shows the tolerance is what decided the above
        let curve = Polyline3::from_points(&points, 1e-12).unwrap();
        assert_eq!(curve.count(), 4);
    }

    #[test]
    fn from_points_refuses_a_curve_that_has_no_second_distinct_vertex() {
        let a = Point3::new(1.0, 2.0, 3.0);

        assert!(Polyline3::from_points(&[a], 1e-8).is_err());
        assert!(Polyline3::from_points(&[], 1e-8).is_err());

        // Two points that collapse into one under the tolerance leave nothing to build an edge
        // from, so this fails for the same reason rather than producing a zero length curve
        let b = Point3::new(1.0, 2.0, 3.0 + 1.0e-9);
        assert!(Polyline3::from_points(&[a, b], 1e-6).is_err());
        assert!(Polyline3::from_points(&[a, b], 1e-12).is_ok());
    }

    #[test]
    fn aabb_encloses_the_vertices_and_nothing_more() {
        let curve = Polyline3::from_points(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(3.0, -1.0, 0.5),
                Point3::new(-2.0, 4.0, 2.0),
                Point3::new(1.0, 1.0, -3.0),
            ],
            1e-8,
        )
        .unwrap();

        let mut mins = Point3::new(f64::MAX, f64::MAX, f64::MAX);
        let mut maxs = Point3::new(f64::MIN, f64::MIN, f64::MIN);
        for p in curve.vertices() {
            for k in 0..3 {
                mins[k] = mins[k].min(p[k]);
                maxs[k] = maxs[k].max(p[k]);
            }
        }

        let aabb = curve.aabb();
        assert_relative_eq!(aabb.mins, mins, epsilon = 1e-15);
        assert_relative_eq!(aabb.maxs, maxs, epsilon = 1e-15);
    }

    #[test]
    fn new_transformed_by_moves_the_vertices_and_leaves_the_length_alone() {
        let curve = square_at(2.0);
        let iso = Iso3::new(
            crate::geom3::Vector3::new(1.0, -2.0, 0.5),
            crate::geom3::Vector3::new(0.3, 0.7, -0.2),
        );

        let moved = curve.new_transformed_by(&iso);

        assert_eq!(moved.count(), curve.count());
        assert_relative_eq!(moved.length(), curve.length(), epsilon = 1e-12);
        for (i, p) in curve.vertices().iter().enumerate() {
            assert_relative_eq!(moved.vertices()[i], iso * p, epsilon = 1e-12);
        }
    }

    // --- Where a projection lands on the curve ---------------------------------------------
    //
    // As in 2D, `at_closest_to_point` reads the edge index and the fraction along that edge
    // positionally out of what the underlying library returns, and the fraction is what
    // `length_along` is built from. The convention, stated in engeom's terms: the index is the
    // vertex the station follows, and the fraction is measured forward from that vertex.

    /// An open curve whose edges have different lengths, so that an index, a fraction, and a
    /// length along the curve cannot be mistaken for one another.
    fn uneven_corner() -> Polyline3 {
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 1.0),
        ];
        Polyline3::from_points(&points, 1e-8).unwrap()
    }

    #[test]
    fn at_closest_to_point_measures_its_fraction_from_the_preceding_vertex() {
        let curve = uneven_corner();

        // A quarter of the way along the long edge. Measured from the far end instead, the
        // fraction would be 0.75 and the length along the curve 3.0.
        let station = curve.at_closest_to_point(&Point3::new(1.0, 0.5, 0.0));
        assert_eq!(station.index(), 0);
        assert_relative_eq!(station.fraction(), 0.25, epsilon = 1e-12);
        assert_relative_eq!(station.length_along(), 1.0, epsilon = 1e-12);
        assert_relative_eq!(station.point(), Point3::new(1.0, 0.0, 0.0), epsilon = 1e-12);

        // Three quarters along the short edge, which starts 4.0 into the curve
        let station = curve.at_closest_to_point(&Point3::new(4.5, 0.0, 0.75));
        assert_eq!(station.index(), 1);
        assert_relative_eq!(station.fraction(), 0.75, epsilon = 1e-12);
        assert_relative_eq!(station.length_along(), 4.75, epsilon = 1e-12);
        assert_relative_eq!(
            station.point(),
            Point3::new(4.0, 0.0, 0.75),
            epsilon = 1e-12
        );
    }

    /// The closest point on the segment `a` to `b`, clamped to its ends, computed directly so
    /// that it owes nothing to the projection being tested.
    fn manual_closest_point_on_segment(a: Point3, b: Point3, p: Point3) -> Point3 {
        let v = b - a;
        let f = ((p - a).dot(&v) / v.norm_squared()).clamp(0.0, 1.0);
        a + v * f
    }

    /// The distance from `p` to the nearest point on any edge of the curve, found by testing
    /// every edge.
    fn manual_dist_to_curve(curve: &Polyline3, p: Point3) -> f64 {
        let mut best = f64::MAX;
        for i in 0..curve.count() - 1 {
            let c = manual_closest_point_on_segment(curve.vtx(i), curve.vtx(i + 1), p);
            best = best.min(dist(&c, &p));
        }
        best
    }

    #[test]
    fn dist_to_point_is_the_distance_to_the_nearest_edge() {
        let curve = Polyline3::from_points(
            &[
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 0.0),
                Point3::new(4.0, 0.0, 3.0),
                Point3::new(1.0, 2.0, 3.0),
            ],
            1e-8,
        )
        .unwrap();

        // A point off the middle of the first edge, where the answer is the perpendicular
        // distance and not the distance to either vertex
        assert_relative_eq!(
            curve.dist_to_point(&Point3::new(2.0, 1.5, 0.0)),
            1.5,
            epsilon = 1e-12
        );

        // A point beyond the far end of the curve, where the nearest thing on the curve is the
        // last vertex rather than anywhere on an edge's interior
        assert_relative_eq!(
            curve.dist_to_point(&Point3::new(1.0, 2.0, 5.0)),
            2.0,
            epsilon = 1e-12
        );

        // A vertex of the curve is at zero distance from it
        assert_relative_eq!(
            curve.dist_to_point(&Point3::new(4.0, 0.0, 3.0)),
            0.0,
            epsilon = 1e-12
        );

        // Then a sweep against testing every edge, which catches a projection that lands on the
        // wrong edge as well as one that lands in the wrong place on the right edge
        let mut rg = RandomGeometry3::from_seed(11);
        let aabb = curve.aabb();
        let center = aabb.center();
        let reach = aabb.half_extents().max() * 2.0;
        for _ in 0..2000 {
            let p = center + rg.vector::<3>(reach);
            assert_relative_eq!(
                curve.dist_to_point(&p),
                manual_dist_to_curve(&curve, p),
                epsilon = 1e-9
            );

            // The station's own point has to be the thing that distance was measured to
            let station = curve.at_closest_to_point(&p);
            assert_relative_eq!(
                dist(&station.point(), &p),
                curve.dist_to_point(&p),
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
        square_at(2.0).dist_to_point(&Point3::new(f64::NAN, 0.0, 0.0));
    }

    #[test]
    #[should_panic]
    fn at_closest_to_point_panics_on_an_infinite_point() {
        square_at(2.0).at_closest_to_point(&Point3::new(f64::INFINITY, 0.0, 0.0));
    }

    // --- The index and fraction at a vertex --------------------------------------------------
    //
    // A station at a vertex could name either the edge that ends there or the one that starts
    // there. `at_vertex` picks the starting edge at fraction zero, except at the last vertex,
    // where there is no edge starting and it names the preceding one at fraction one. Every
    // station from `at_length`, `iter` and `at_index` inherits that choice, and `length_along`
    // indexes `lengths` with it.

    #[test]
    fn a_station_at_a_vertex_names_the_edge_that_starts_there() {
        let curve = square_at(2.0);
        let n = curve.count();

        let front = curve.at_front();
        assert_eq!(front.index(), 0);
        assert_relative_eq!(front.fraction(), 0.0, epsilon = 1e-15);
        assert_relative_eq!(front.length_along(), 0.0, epsilon = 1e-15);

        // The last vertex is the exception: it reports the edge that ends there, at its far end
        let back = curve.at_back();
        assert_eq!(back.index(), n - 2);
        assert_relative_eq!(back.fraction(), 1.0, epsilon = 1e-15);
        assert_relative_eq!(back.length_along(), curve.length(), epsilon = 1e-12);

        // Every interior vertex, reached by walking the curve, names its own starting edge, and
        // `length_along` agrees with the cumulative length at that vertex
        for (i, station) in curve.iter().enumerate() {
            let expected_index = if i == n - 1 { n - 2 } else { i };
            assert_eq!(station.index(), expected_index, "at vertex {i}");
            assert_relative_eq!(station.point(), curve.vtx(i), epsilon = 1e-15);
            assert_relative_eq!(station.length_along(), curve.lengths()[i], epsilon = 1e-12);

            // `at_index` returns to the vertex the station's index names, which for an interior
            // station is where it started
            if i < n - 1 {
                assert_relative_eq!(station.at_index().point(), curve.vtx(i), epsilon = 1e-15);
            }
        }
    }

    #[test]
    fn at_length_refuses_a_position_off_the_ends_of_the_curve() {
        let curve = square_at(2.0);

        assert!(curve.at_length(-1.0e-6).is_none());
        assert!(curve.at_length(curve.length() + 1.0e-6).is_none());

        // The ends themselves are on the curve
        assert!(curve.at_length(0.0).is_some());
        assert!(curve.at_length(curve.length()).is_some());
        assert_relative_eq!(
            curve.at_fraction(1.0).unwrap().point(),
            curve.at_back().point(),
            epsilon = 1e-15
        );
    }

    #[test]
    fn at_closest_to_point_agrees_with_at_length_around_a_closed_curve() {
        let curve = square_at(2.0);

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
