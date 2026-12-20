use crate::common::FromParry;
use crate::common::parry_conv::{point_vec2_to_parry, points2_from_parry, points2_to_parry};
use crate::common::{Intersection, PCoords, dist, ramer_douglas_peucker, transform_points};
use crate::errors::InvalidGeometry;
use crate::geom2::Aabb2;
use crate::geom2::hull::convex_hull_2d;
use crate::geom2::{
    Curve2, Iso2, Manifold1Pos2, Point2, Segment2, SurfacePoint2, UnitVec2, Vector2,
    intersection_param, signed_angle,
};
use crate::io::{read_tc_curve2_file, write_tc_curve2_file};
use crate::na::SVector;
use crate::{Arc2, Circle2, Line2, Resample, Result, Series1};
use nalgebra::Unit;
use parry2d_f64::shape::{ConvexPolygon, Polyline};
use serde::{Deserialize, Serialize};
use std::path::Path;

mod densities;
mod partitioning;
mod queries;
mod utilities;

pub use partitioning::CurvePartitioner2;

/// Construct a `Result<Polyline2>` from any number of `(x, y)` tuples.
///
/// By default this uses `tol = 1e-6` and `force_closed = false`.
/// You can also provide explicit settings with:
/// `polyline2!(tol: <f64>, closed: <bool>; (x0, y0), (x1, y1), ...)`.
#[macro_export]
macro_rules! polyline2 {
    (tol: $tol:expr, closed: $closed:expr; $(($x:expr, $y:expr)),* $(,)?) => {{
        let points = vec![$($crate::Point2::new(($x) as f64, ($y) as f64)),*];
        $crate::Polyline2::from_points(&points, $tol, $closed)
    }};
    ($(($x:expr, $y:expr)),* $(,)?) => {{
        $crate::polyline2!(tol: 1e-6, closed: false; $(($x, $y)),*)
    }};
}

/// A `CurveStation2` is a convenience struct which represents a location on the manifold defined
/// by the curve. It has a point, a direction, and a normal. It has an index and a fraction which
/// represent where the location is in the underlying data structure, and it maintains a
/// reference back to the original curve for computing other properties efficiently.
#[derive(Copy, Clone)]
pub struct CurveStation2<'a> {
    /// The point in space where this station is located
    point: Point2,

    /// The direction of the curve at this station. If the station is on an edge of the polyline,
    /// it points in the direction of the edge. If the station is at a vertex, it points in the
    /// averaged direction of the two edges that meet at the vertex.
    direction: UnitVec2,

    /// The index of the vertex in the underlying polyline which directly precedes this station
    index: usize,

    /// The fraction of the distance between the vertex at index and the next vertex at which this
    /// station is located.  This is an alternate way of representing the location of the station
    /// in the manifold's space which is more convenient for some operations.
    fraction: f64,

    /// A reference back to the original curve for computing other properties efficiently.
    curve: &'a Polyline2,
}

impl<'a> CurveStation2<'a> {
    fn new(
        point: Point2,
        direction: UnitVec2,
        index: usize,
        fraction: f64,
        curve: &'a Polyline2,
    ) -> Self {
        Self {
            point,
            direction,
            index,
            fraction,
            curve,
        }
    }

    /// Get the curve station at the vertex which is or directly precedes this station. If this
    /// station is already at the vertex (fraction == 0.0), this will return an identical station.
    pub fn at_index(&self) -> Self {
        self.curve.at_vertex(self.index)
    }

    /// Get the curve station at the vertex which directly follows this station. If this station is
    /// at the last vertex, this will return an identical station.
    pub fn at_next_index(&self) -> Self {
        if self.index == self.curve.count() - 1 {
            self.curve.at_back()
        } else {
            self.curve.at_vertex(self.index + 1)
        }
    }

    /// Get the curve station at the vertex which directly precedes this station. If this station
    /// is beyond its vertex (fraction > 0.0), this will return the same station as `at_index()`,
    /// but if the station is directly on the vertex (fraction == 0.0), this will return the
    /// station at the vertex before this one.  If it is at the first vertex, this will return
    /// `None`.
    pub fn previous(&self) -> Option<Self> {
        // TODO: needs tests
        if self.fraction > 0.0 {
            Some(self.curve.at_vertex(self.index))
        } else if self.index > 0 {
            Some(self.curve.at_vertex(self.index - 1))
        } else {
            None
        }
    }

    /// Get the curve station at the vertex which directly follows this station. If this station is
    /// beyond its vertex (fraction < 1.0), this will return the same station as `at_next_index()`,
    /// but if the station is already at the end of the curve it will return `None`.
    pub fn next(&self) -> Option<Self> {
        if self.fraction < 1.0 {
            if self.index < self.curve.count() - 1 {
                Some(self.curve.at_vertex(self.index + 1))
            } else {
                Some(self.curve.at_back())
            }
        } else if self.index == self.curve.count() - 2 {
            Some(self.curve.at_back())
        } else {
            None
        }
    }

    /// Traverse to a new station along the curve by the specified distance.  If the distance
    /// moves the station beyond the start or end of the curve, this will return None, unless
    /// the curve is closed, in which case it will wrap around.
    ///
    /// # Arguments
    ///
    /// * `distance`: The distance to move along the curve.  Positive values move forward,
    ///   negative values move backward.
    ///
    /// returns: Option<CurveStation2>
    pub fn traverse(&self, distance: f64) -> Option<Self> {
        let target_length = self.length_along() + distance;
        if self.curve.is_closed {
            self.curve
                .at_length(target_length.rem_euclid(self.curve.length()))
        } else {
            self.curve.at_length(target_length)
        }
    }

    /// Returns the point in space where this station is located
    pub fn point(&self) -> Point2 {
        self.point
    }

    /// Returns the direction of the curve at this station. If the station is on an edge of the
    /// polyline, it points in the direction of the edge. If the station is at a vertex, it points
    /// in the averaged direction of the two edges that meet at the vertex.
    pub fn direction(&self) -> UnitVec2 {
        self.direction
    }

    /// Returns the normal of the curve at this station. This is the direction of the curve rotated
    /// -90 degrees
    pub fn normal(&self) -> UnitVec2 {
        let t = Iso2::rotation(-std::f64::consts::FRAC_PI_2);
        t * self.direction
    }

    /// Returns the index of the vertex in the underlying polyline which directly precedes this
    /// station
    pub fn index(&self) -> usize {
        self.index
    }

    /// Returns the fraction of the distance between the vertex at index and the next vertex at
    /// which this station is located.  This is an alternate way of representing the location of
    /// the station in the manifold's space which is more convenient for some operations.
    pub fn fraction(&self) -> f64 {
        self.fraction
    }

    /// Returns the total length of the curve (in world units) up to this station. This would be
    /// the length of the curve if it were cut at this station and then straightened out.
    ///
    /// A station at a vertex reports that vertex's own cumulative length to the bit, which is
    /// what lets generic code written against [`Curve2`] decide whether a projection clamped to an
    /// open end by comparing the length against `0.0` and `length()`. Each cumulative length is
    /// built as the one before it plus an edge length, and for `b = fl(a + e)` the difference
    /// `b - a` is exactly representable, so `a + (b - a) * 1.0` returns `b` rather than a
    /// neighbouring value.
    pub fn length_along(&self) -> f64 {
        let l = &self.curve.lengths;
        l[self.index] + (l[self.index + 1] - l[self.index]) * self.fraction
    }

    /// Returns this station's position as a plain [`Manifold1Pos2`], which is the form every
    /// [`Curve2`] answers with. The cursor's borrow of the curve and its vertex indices are
    /// dropped; what remains is the length, the point, the direction and the normal.
    pub fn to_manifold_pos(&self) -> Manifold1Pos2 {
        Manifold1Pos2::new(
            self.length_along(),
            self.point,
            self.direction(),
            self.normal(),
        )
    }

    /// Create a SurfacePoint2 from this station, where the point is the same as the station's
    /// point, and the normal is the same as the station's normal.
    pub fn surface_point(&self) -> SurfacePoint2 {
        SurfacePoint2::new(self.point, self.normal())
    }

    /// Create a Line2 from this station, where the point is the same as the station's
    /// point and the direction is the same as the station's direction. The line's direction vector
    /// will have a unit length.
    pub fn direction_line(&self) -> Line2 {
        Line2::new(self.point, self.direction().into_inner())
    }

    /// Creates a `SurfacePoint2` from this station similar to `surface_point()`, but where the
    /// normal is the linearly interpolated normal between the previous vertex and the next
    /// vertex based on the fraction of the distance this station is between the two vertices.
    /// This can be used to estimate smoothed curvature along the parent curve.
    pub fn interpolated_surface_point(&self) -> SurfacePoint2 {
        let n0_o = self.previous();
        let n1_o = self.next();

        if let (Some(n0), Some(n1)) = (n0_o, n1_o) {
            let n0 = n0.normal();
            let n1 = n1.normal();
            let n = n0.slerp(&n1, self.fraction);
            SurfacePoint2::new(self.point, n)
        } else {
            self.surface_point()
        }
    }

    /// Creates a `SurfacePoint2` from this station similar to `surface_point()`, but where the
    /// normal is the linearly interpolated direction between the previous vertex and the next
    /// vertex based on the fraction of the distance this station is between the two vertices.
    /// This can be used to estimate smoothed curvature along the parent curve.
    pub fn interpolated_direction_point(&self) -> SurfacePoint2 {
        let n0_o = self.previous();
        let n1_o = self.next();

        if let (Some(n0), Some(n1)) = (n0_o, n1_o) {
            let n0 = n0.direction();
            let n1 = n1.direction();
            let n = n0.slerp(&n1, self.fraction);
            SurfacePoint2::new(self.point, n)
        } else {
            self.surface_point()
        }
    }
}

impl PCoords<2> for CurveStation2<'_> {
    fn coords(&self) -> SVector<f64, 2> {
        self.point.coords()
    }
}

/// A 2-dimensional polygonal chain: a sequence of vertices and the straight segments which join
/// them. Its methods allow for convenient handling of distance searches, transformations,
/// simplification, resampling, intersection and splitting.
///
/// A `Polyline2` is the sampled kind of [`Curve2`], where a
/// [`CompositeCurve2`](crate::geom2::CompositeCurve2) is the analytic kind. It may be open or
/// closed; a closed one repeats its first vertex as its last and divides the plane into an inside
/// and an outside, which is what gives every position along it a surface normal.
#[derive(Clone, Serialize, Deserialize)]
pub struct Polyline2 {
    shape: Polyline,

    /// These will be the lengths of each vertex along the curve, where the first length is 0.0,
    /// and the last is the total length of the curve.  This is used for efficient length-based
    /// searches.
    lengths: Vec<f64>,
    is_closed: bool,
    tol: f64,
}

impl Polyline2 {
    /// Returns a slice of all vertex positions in the curve, in order.
    pub fn points(&self) -> &[Point2] {
        points2_from_parry(self.shape.vertices())
    }

    /// Clones the vertex at the given index.
    pub fn vtx(&self, i: usize) -> Point2 {
        self.points()[i]
    }

    /// Returns the axis-aligned bounding box enclosing all curve vertices.
    pub fn aabb(&self) -> Aabb2 {
        Aabb2::from_parry(self.shape.local_aabb())
    }

    /// Builds a Polyline2 from a sequence of points. The points will be de-duplicated within the
    /// tolerance.  If the first and last points are within the tolerance *or* the `force_closed`
    /// flag is set the curve will be considered closed.
    pub fn from_points(points: &[Point2], tol: f64, force_closed: bool) -> Result<Self> {
        let mut pts = points.to_vec();
        pts.dedup_by(|a, b| dist(a, b) <= tol);

        if pts.len() < 2 {
            return Err(Box::from(InvalidGeometry::NotEnoughPoints));
        }

        // Check if the curve is supposed to be closed
        if let (true, Some(start), Some(end)) = (force_closed, pts.first(), pts.last())
            && dist(start, end) > tol
        {
            pts.push(*start);
        }

        let is_closed = pts.len() >= 2 && dist(&pts[0], pts.last().unwrap()) <= tol;

        // Because we will not actually pass indices into the polyline creation method we can
        // trust that the edges will match the vertex indices.  There will be one less edge than
        // there is vertices, and each edge i will join vertex i with vertex i+1
        let line = Polyline::new(point_vec2_to_parry(pts), None);
        let v = points2_from_parry(line.vertices());

        let mut lengths: Vec<f64> = vec![0.0];
        for i in 0..v.len() - 1 {
            let d = dist(&v[i + 1], &v[i]);
            lengths.push(d + lengths.last().unwrap_or(&0.0));
        }

        Ok(Polyline2 {
            shape: line,
            lengths,
            is_closed,
            tol,
        })
    }

    /// Create a `Polyline2` from a sequence of points, but ensure that the curve is oriented such
    /// that the points are in counter-clockwise order compared to their convex hull.  This is
    /// useful for enforcing that a closed curve is oriented so that the normals are pointing
    /// outwards.
    ///
    /// Internally, this works by computing the convex hull and then checking if more points on the
    /// hull have an index greater than or less than the index of their immediate neighbor.
    /// Because the convex hull is always oriented counter-clockwise, ascending indices indicate
    /// that the curve is oriented counter-clockwise, and descending indices indicate that the
    /// curve is oriented clockwise.  If the curve is oriented clockwise, it will be reversed.
    ///
    /// # Arguments
    ///
    /// * `points`: The points to build the curve from, must be in sequence
    /// * `tol`: The general tolerance to use for the curve, used for de-duplication of points
    /// * `force_closed`: If true, the curve will be closed even if the first and last points are
    ///   not within the tolerance of each other
    ///
    /// returns: Result<Polyline2, Box<dyn Error, Global>>
    pub fn from_points_ccw(points: &[Point2], tol: f64, force_closed: bool) -> Result<Self> {
        let mut d_sum = 0;
        let hull = convex_hull_2d(points);
        for i in 0..hull.len() {
            let j = (i + 1) % hull.len();
            let d = hull[j] as i32 - hull[i] as i32;
            d_sum += d.signum();
        }

        if d_sum > 0 {
            Polyline2::from_points(points, tol, force_closed)
        } else {
            let points2 = points.iter().rev().copied().collect::<Vec<_>>();
            Polyline2::from_points(&points2, tol, force_closed)
        }
    }

    /// Builds a Polyline2 from a sequence of SurfacePoints. The points will be de-duplicated within
    /// the tolerance.  The direction of the curve will be such that the majority of the normals
    /// are pointing in the same half-space as the corresponding normals of the curve.  This is not
    /// a guarantee that the normals of the surface points will all match the normals of the curve.
    pub fn from_surf_points(
        points: &[SurfacePoint2],
        tol: f64,
        force_closed: bool,
    ) -> Result<Self> {
        let pts: Vec<Point2> = points.iter().map(|p| p.point).collect();
        let c = Self::from_points(&pts, tol, force_closed)?;

        let mut votes = 0.0;
        for p in points {
            let s = c.at_closest_to_point(&p.point);
            if s.normal().dot(&p.normal) > 0.0 {
                votes += 1.0;
            } else {
                votes -= 1.0;
            }
        }

        if votes < 0.0 { Ok(c.reversed()) } else { Ok(c) }
    }

    /// Read a curve from a tolerance-compressed `.tccurve2` file.
    ///
    /// The vertex positions are recovered within the tolerance the file was written at, and the
    /// curve's own chord tolerance and closed state are restored from it.
    ///
    /// # Failure
    ///
    /// A file holding more than one curve is refused rather than yielding its first, since
    /// returning part of a collection would silently discard the rest. Use
    /// [`crate::geom2::CurveGroup2::load_tccurve2`] for those.
    ///
    /// A file which engeom did not write has no chord tolerance recorded in it and is also
    /// refused, because guessing one would change how the curve resamples with nothing to show it
    /// happened.
    pub fn load_tccurve2(path: &Path) -> Result<Self> {
        read_tc_curve2_file(path)
    }

    /// Write this curve to a tolerance-compressed `.tccurve2` file.
    ///
    /// Vertex positions are quantized to the narrowest bit width per axis which keeps every one of
    /// them within `tol` of where it started. A smaller tolerance costs more bytes per vertex. The
    /// curve's chord tolerance and closed state travel alongside the points and are unaffected by
    /// this one, which is purely about storage.
    ///
    /// # Arguments
    ///
    /// * `path`: the path to write to, which is overwritten if it already exists
    /// * `tol`: the largest acceptable round-trip position error for any vertex, in the same units
    ///   as the coordinates
    ///
    /// returns: `Result<()>`
    pub fn save_tccurve2(&self, path: &Path, tol: f64) -> Result<()> {
        write_tc_curve2_file(path, self, tol)
    }

    /// Returns the number of vertices in the curve.
    pub fn count(&self) -> usize {
        self.points().len()
    }

    /// Returns the cumulative arc lengths at each vertex. The first value is always `0.0`
    /// and the last value equals the total arc length of the curve.
    pub fn lengths(&self) -> &Vec<f64> {
        &self.lengths
    }

    /// Returns the tolerance used by this curve, which was set at construction time.
    pub fn tol(&self) -> f64 {
        self.tol
    }

    fn dir_of_edge(&self, edge_index: usize) -> UnitVec2 {
        let v0 = self.vtx(edge_index);
        let v1 = self.vtx(edge_index + 1);
        Unit::new_normalize(v1 - v0)
    }

    fn dir_of_vertex(&self, index: usize) -> UnitVec2 {
        let v = self.points();
        let is_first = index == 0;
        let is_last = index == v.len() - 1;

        if self.is_closed && (is_first || is_last) {
            let d0 = self.dir_of_edge(0).into_inner();
            let d1 = self.dir_of_edge(v.len() - 2).into_inner();
            // TODO: this will fail on a curve that doubles back, use angles?
            Unit::new_normalize(d0 + d1)
        } else if is_first {
            self.dir_of_edge(0)
        } else if is_last {
            self.dir_of_edge(v.len() - 2)
        } else {
            let d0 = self.dir_of_edge(index - 1).into_inner();
            let d1 = self.dir_of_edge(index).into_inner();
            // TODO: this will fail on a curve that doubles back, use angles?
            Unit::new_normalize(d0 + d1)
        }
    }

    fn at_vertex(&self, index: usize) -> CurveStation2<'_> {
        let v = self.points();
        let (i, f) = if index == v.len() - 1 {
            (index - 1, 1.0)
        } else {
            (index, 0.0)
        };

        CurveStation2::new(self.vtx(index), self.dir_of_vertex(index), i, f, self)
    }

    /// Returns a `CurveStation2` positioned at the first vertex of the curve.
    pub fn at_front(&self) -> CurveStation2<'_> {
        self.at_vertex(0)
    }

    /// Returns a `CurveStation2` positioned at the last vertex of the curve.
    pub fn at_back(&self) -> CurveStation2<'_> {
        self.at_vertex(self.count() - 1)
    }

    /// Returns a `CurveStation2` at the given arc length along the curve.  Returns `None`
    /// if `length` is outside `[0, total_length]`.
    ///
    /// # Arguments
    ///
    /// * `length`: Arc length measured from the start of the curve.
    ///
    /// returns: Option<CurveStation2>
    pub fn at_length(&self, length: f64) -> Option<CurveStation2<'_>> {
        if length < 0.0 || length > self.length() {
            None
        } else {
            let search = self
                .lengths
                .binary_search_by(|a| a.partial_cmp(&length).unwrap());
            match search {
                // TODO: I think this might be a bug, the first index is 0, it should be index - 1
                Ok(index) => Some(self.at_vertex(index)),
                Err(next_index) => {
                    // next_index will be the index of the first element greater than the value we
                    // were searching for, and the first length in the lengths vector will be 0.0,
                    // so we are guaranteed that next_index is greater than 1
                    let index = next_index - 1;
                    let dir = self.dir_of_edge(index);
                    let remaining_len = length - self.lengths[index];
                    let f = remaining_len / (self.lengths[index + 1] - self.lengths[index]);
                    let point = self.vtx(index) + dir.into_inner() * remaining_len;
                    Some(CurveStation2::new(point, dir, index, f, self))
                }
            }
        }
    }

    /// Returns a `CurveStation2` at the given fraction of the total arc length.  Returns
    /// `None` if `fraction` is outside `[0.0, 1.0]`.
    ///
    /// # Arguments
    ///
    /// * `fraction`: Value in `[0.0, 1.0]` where `0.0` is the start and `1.0` is the end.
    ///
    /// returns: Option<CurveStation2>
    pub fn at_fraction(&self, fraction: f64) -> Option<CurveStation2<'_>> {
        self.at_length(fraction * self.length())
    }

    /// Returns `true` if this curve is closed, i.e. its first and last vertices coincide.
    pub fn is_closed(&self) -> bool {
        self.is_closed
    }

    /// Returns the total arc length of the curve.
    pub fn length(&self) -> f64 {
        *self.lengths.last().unwrap_or(&0.0)
    }

    /// The signed area enclosed by a closed curve, computed with the shoelace formula.
    ///
    /// The sign carries the winding: positive for a counter-clockwise loop and negative for a
    /// clockwise one, so a curve built with [`Polyline2::from_points_ccw`] always reports a value
    /// that is not negative. A self-intersecting loop is not rejected; its lobes add or cancel
    /// according to their own winding, as the formula dictates.
    ///
    /// The sum is taken relative to the first vertex, so a small loop far from the origin does
    /// not lose precision to cancellation between large coordinates.
    ///
    /// returns: `Some(area)` for a closed curve or `None` for an open curve, which encloses
    /// nothing
    pub fn signed_area(&self) -> Option<f64> {
        if !self.is_closed {
            return None;
        }
        Some(shoelace_sums(self.points()).0 / 2.0)
    }

    /// The area enclosed by a closed curve, regardless of its winding direction. This is the
    /// magnitude of [`Polyline2::signed_area`].
    ///
    /// returns: `Some(area)` for a closed curve or `None` for an open curve, which encloses
    /// nothing
    pub fn area(&self) -> Option<f64> {
        self.signed_area().map(f64::abs)
    }

    /// The area centroid of the region enclosed by a closed curve, which is the center of mass
    /// of the enclosed region taken as a uniform lamina. It is not the mean of the vertices, and
    /// it does not depend on how densely the loop is sampled.
    ///
    /// The result is the same for either winding direction. Like [`Polyline2::signed_area`], the
    /// sum is taken relative to the first vertex to keep its precision far from the origin.
    ///
    /// returns: `Some(centroid)` for a closed curve with nonzero area. An open curve encloses
    /// nothing, and a closed loop with zero area (one that doubles back over itself) has no
    /// region to take the centroid of, so both yield `None`.
    pub fn area_centroid(&self) -> Option<Point2> {
        if !self.is_closed {
            return None;
        }

        let (area2, cx, cy) = shoelace_sums(self.points());
        if area2 == 0.0 {
            return None;
        }

        // With A = area2 / 2 the usual 1 / (6 A) factor becomes 1 / (3 area2).
        let origin = self.vtx(0);
        Some(origin + Vector2::new(cx, cy) / (3.0 * area2))
    }

    /// Returns a closed copy of this curve, bridging the gap between its last and first vertices
    /// when that gap is no larger than `max_gap`.
    ///
    /// Use this to close a curve whose ends nearly meet but are farther apart than the chord
    /// tolerance that closes a curve automatically during construction, such as a section through
    /// touching but separately meshed patches. Closure is represented by repeating the first
    /// vertex at the end, so the result has one more vertex than the input. An already closed curve
    /// is returned unchanged, regardless of `max_gap`.
    ///
    /// # Arguments
    ///
    /// * `max_gap`: the largest end-to-start distance which may be bridged
    ///
    /// returns: `Result<Polyline2>`, which is an error reporting the actual gap if it exceeds
    /// `max_gap`
    pub fn closed_within(&self, max_gap: f64) -> Result<Self> {
        if self.is_closed {
            return Ok(self.clone());
        }

        let gap = dist(&self.vtx(0), &self.vtx(self.count() - 1));
        if gap > max_gap {
            return Err(format!(
                "the curve's end gap of {gap} exceeds the maximum allowed gap of {max_gap}"
            )
            .into());
        }

        Polyline2::from_points(self.points(), self.tol, true)
    }

    /// Clones and reverses the curve, such that the first point becomes the last point, and the
    /// last point becomes the first. The original curve is unmodified.
    pub fn reversed(&self) -> Self {
        let mut points = self.clone_points();
        points.reverse();
        Polyline2::from_points(&points, self.tol, false).unwrap()
    }

    /// The convex hull of the curve's vertices, as the hull's own points wound
    /// counter-clockwise, or `None` if the vertices have no hull because they are all collinear.
    ///
    /// Every point of the result is a vertex of the curve rather than an invented one. To get the
    /// indices of those vertices instead, use [`crate::geom2::hull::convex_hull_2d`].
    ///
    /// returns: `Option<Vec<Point2>>`
    pub fn make_hull(&self) -> Option<Vec<Point2>> {
        let hull = ConvexPolygon::from_convex_hull(points2_to_parry(self.points()))?;
        Some(points2_from_parry(hull.points()).to_vec())
    }

    /// Clone the points of the curve into a new vector
    pub fn clone_points(&self) -> Vec<Point2> {
        self.points().to_vec()
    }

    /// Create a new curve which is the result of extending this curve with another curve. The
    /// tolerance of this curve will be used for the new curve.  Neither curve can be
    /// closed, and the new curve will not be closed.
    ///
    /// # Arguments
    ///
    /// * `other`: the curve to extend this curve with
    ///
    /// returns: Result<Polyline2, Box<dyn Error, Global>>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn new_appended(&self, other: &Polyline2) -> Result<Self> {
        if self.is_closed || other.is_closed {
            return Err("Cannot extend a closed curve".into());
        }

        let mut points = self.clone_points();
        points.extend(other.clone_points());
        Polyline2::from_points(&points, self.tol, false)
    }

    /// Simplify a curve by removing points such that the largest difference between the new curve
    /// and the old curve is less than or equal to the tolerance specified.  This uses the
    /// Ramer-Douglas-Peucker algorithm.
    ///
    /// # Arguments
    ///
    /// * `tol`: The maximum allowable distance between any point on the old curve and its closest
    ///   projection onto the new curve
    ///
    /// returns: Polyline2
    pub fn simplify(&self, tol: f64) -> Self {
        let new_points = ramer_douglas_peucker(self.points(), tol);
        Polyline2::from_points(&new_points, self.tol, self.is_closed).unwrap()
    }

    /// Resample the curve using the specified mode. This will return a new curve.
    ///
    /// # Arguments
    ///
    /// * `mode`: the resampling mode to use, which can be by count, by spacing, or by maximum
    ///   allowable spacing.
    ///
    /// returns: Result<Polyline2, Box<dyn Error, Global>>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn resample(&self, mode: Resample) -> Result<Self> {
        match mode {
            Resample::ByCount(n) => resample_by_count(self, n),
            Resample::BySpacing(l) => resample_by_spacing(self, l),
            Resample::ByMaxSpacing(lm) => resample_by_max_spacing(self, lm),
        }
    }

    /// Returns an iterator over `CurveStation2` values at each vertex of the curve, in order.
    pub fn iter(&self) -> Polyline2Iterator<'_> {
        Polyline2Iterator {
            curve: self,
            index: 0,
        }
    }

    /// Create a new curve which is the result of transforming this curve by the given isometry.
    ///
    /// # Arguments
    ///
    /// * `transform`:
    ///
    /// returns: Polyline2
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn new_transformed_by(&self, transform: &Iso2) -> Self {
        let points = transform_points(self.points(), transform);
        Polyline2::from_points(&points, self.tol, self.is_closed).unwrap()
    }

    /// Create a new curve which is the result of offsetting the vertices of this curve by the
    /// given offset. The direction of each vertex offset will be the same as the direction of the
    /// surface normal at the curve station corresponding to that vertex, which is the angle
    /// bisecting the normals of the two edges that meet at the vertex.  Vertices at the ends of
    /// the curve (on an open curve) will have the same normal as the edge they are connected to.
    ///
    /// Compared to `offset_segments`, this method will move the vertices of the curve while
    /// allowing the distance between the bodies of the initial and resulting segments to change.
    /// Generally speaking, use this method if you primarily care about the vertices and not the
    /// segments, or if the curvature between adjacent segments is very low.
    ///
    /// # Arguments
    ///
    /// * `offset`: the offset distance to apply to the vertices of the curve
    ///
    /// returns: Result<Polyline2, Box<dyn Error, Global>>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn offset_vertices(&self, offset: f64) -> Result<Self> {
        let mut new_points = Vec::with_capacity(self.count());
        for i in 0..self.count() {
            let station = self.at_vertex(i);
            let offset_point = station.surface_point().at_distance(offset);
            new_points.push(offset_point);
        }

        Polyline2::from_points(&new_points, self.tol, self.is_closed)
    }

    /// Create a new curve which is the result of offsetting the segments of this curve by the
    /// given offset. The direction of the offset is perpendicular to the direction of the segment,
    /// and a positive offset will move the segment outward from the curve, while a negative offset
    /// will move it inward.  Outward and inward are defined based on the counter-clockwise winding
    /// convention.
    ///
    /// Vertices will be moved to the intersection of their adjacent segments.
    ///
    /// Compared to `offset_vertices`, this method will preserve the distance between the segments
    /// bodies of the initial and resulting curves, while allowing vertices on outside corners to
    /// get farther from the original as necessary for the segments to be straight lines.
    ///
    /// # Arguments
    ///
    /// * `offset`: the offset distance to apply to the segments of the curve
    ///
    /// returns: Result<Polyline2, Box<dyn Error, Global>>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn offset_segments(&self, offset: f64) -> Result<Self> {
        let mut new_segments = Vec::new();
        let mut new_points = Vec::with_capacity(self.count());

        for i in 0..self.count() - 1 {
            let seg = Segment2::new(&self.vtx(i), &self.vtx(i + 1))?;
            new_segments.push(seg.offset_by(offset));
        }

        // Special case for the first vertex if the curve is closed
        if self.is_closed {
            new_points.push(vertex_between_segs(
                new_segments.last().unwrap(),
                new_segments.first().unwrap(),
            )?);
        } else {
            new_points.push(new_segments.first().unwrap().a);
        }

        // Calculate all vertices between segments
        for i in 0..new_segments.len() - 1 {
            let seg = &new_segments[i];
            let next_seg = &new_segments[i + 1];
            let new_vtx = vertex_between_segs(seg, next_seg)?;
            new_points.push(new_vtx);
        }

        // Special case for the last vertex if the curve is closed
        if self.is_closed {
            new_points.push(*new_points.first().unwrap());
        } else {
            new_points.push(new_segments.last().unwrap().b);
        }

        Polyline2::from_points(&new_points, self.tol, self.is_closed)
    }

    /// Get the total turning angle of the curve. A closed curve will return a value of either +2π
    /// or -2π, depending on the winding direction.
    pub fn get_turning_angle(&self) -> f64 {
        let mut result = 0.0;
        let n = self.points().len();
        for i in 2..n {
            let v0 = self.points()[i - 1] - self.points()[i - 2];
            let v1 = self.points()[i] - self.points()[i - 1];
            result += signed_angle(&v0, &v1);
        }

        if self.is_closed {
            let v0 = self.points()[n - 1] - self.points()[n - 2];
            let v1 = self.points()[1] - self.points()[0];
            result += signed_angle(&v0, &v1);
        }

        result
    }

    /// Gets the curvature of three points as turning angle per unit length, found by the reciprocal
    /// of the radius of the circle.
    pub fn get_curvature(&self, i0: usize, i1: usize, i2: usize) -> f64 {
        if let Ok(circle) = Circle2::from_3_points(&self.vtx(i0), &self.vtx(i1), &self.vtx(i2)) {
            1.0 / circle.r()
        } else {
            0.0
        }
    }

    /// Get a `Series1` representing the curvature of the curve.  The x values of the series will
    /// be the length along the curve, and the y values will be the turning angle per unit length
    /// at that location. Larger values indicate higher curvature, while a 0 value indicates a
    /// straight section.
    ///
    /// This works by first attempting to calculate the radius of curvature at each vertex, by
    /// taking a three point circle of each vertex and its two neighbors.  If successful, the
    /// curvature is 1/r, otherwise it is 0 (as it would be if r was infinite)
    ///
    /// If the curve is closed, the end points will be treated as
    /// contiguous, otherwise the end points will have the same value as their neighbors.
    pub fn get_curvature_series(&self) -> Series1 {
        let xs = self.lengths.clone();
        let mut ys = vec![0.0; self.count()];

        for (i, yi) in ys.iter_mut().enumerate().take(self.count() - 1).skip(1) {
            *yi = if i == 0 && self.is_closed {
                self.get_curvature(self.count() - 2, i, i + 1)
            } else if i == self.count() - 1 && self.is_closed {
                self.get_curvature(i - 1, i, 1)
            } else {
                self.get_curvature(i - 1, i, i + 1)
            }
        }

        if !self.is_closed {
            ys[0] = ys[1];
            ys[self.count() - 1] = ys[self.count() - 2];
        }

        Series1::try_new(xs, ys).unwrap()
    }

    /// Searches the curve for regions which have equivalent arcs within the given tolerance and
    /// with at least the given number of points.  The result is a list of tuples, each containing
    /// the start and end indices of the equivalent arc and the arc itself.
    ///
    /// # Arguments
    ///
    /// * `tol`:
    ///
    /// returns: Vec<(usize, usize, Arc2), Global>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn equivalent_arcs(&self, tol: f64, min_points: usize) -> Vec<(usize, usize, Arc2)> {
        // TODO: handle the wrapping case
        let mut arcs = Vec::new();
        let mut i = 0;

        while i < self.count() {
            if let Some((i0, i1, arc)) = self.equivalent_arc_at(i, tol)
                && i1 - i0 + 1 >= min_points
            {
                arcs.push((i0, i1, arc));
                i = i1 + 1;
            }

            i += 1;
        }

        arcs
    }

    /// Attempts to find the largest arc centered around `seed_index` that fits all of its
    /// span's curve points within `tol`.  Returns `(start_index, end_index, arc)` on success.
    ///
    /// # Arguments
    ///
    /// * `seed_index`: The vertex index around which to search for a matching arc.
    /// * `tol`: The maximum allowable distance between the arc and any curve point.
    ///
    /// returns: Option<(usize, usize, Arc2)>
    pub fn equivalent_arc_at(&self, seed_index: usize, tol: f64) -> Option<(usize, usize, Arc2)> {
        // TODO: this is hacked together, fix it

        // Find the initial valid ranges
        let mut pos = 2;
        let mut neg = 0;
        let mut best_arc = None;

        while let Some(arc) = self.in_tol_arc(seed_index, pos, neg, tol) {
            pos += 1;
            best_arc = Some(arc);
        }

        while let Some(arc) = self.in_tol_arc(seed_index, pos, neg, tol) {
            neg += 1;
            best_arc = Some(arc);
        }

        best_arc.map(|arc| (seed_index - neg, seed_index + pos, arc))
    }

    fn in_tol_arc(&self, start: usize, pos: usize, neg: usize, tol: f64) -> Option<Arc2> {
        if neg > start || start + pos >= self.count() {
            return None;
        }

        let i0 = start - neg;
        let i2 = start + pos;
        let i1 = (i0 + i2) / 2;

        let c = Circle2::from_3_points(&self.vtx(i0), &self.vtx(i1), &self.vtx(i2));

        if c.is_err() {
            return None;
        }

        let c = c.unwrap();

        for i in i0..=i2 {
            if c.distance_to(&self.vtx(i)) > tol {
                return None;
            }
        }

        Some(Arc2::from_3_points(
            self.vtx(i0),
            self.vtx(i1),
            self.vtx(i2),
        ))
    }
}

/// A polyline is the sampled form of a curve: its geometry is already linear between its
/// vertices, so [`Curve2::to_points`] ignores the tolerance it is given and hands back the
/// vertices themselves.
///
/// Three of these methods shadow inherent methods of the same name which answer a
/// [`CurveStation2`] instead of a [`Manifold1Pos2`]. The inherent method wins wherever the
/// receiver is known to be a `Polyline2`, so the cursor is what ordinary code keeps getting; the
/// trait form is reached through a generic parameter or a `dyn Curve2`, or by spelling the trait
/// out as `Curve2::at_length(&curve, l)`.
impl Curve2 for Polyline2 {
    fn length(&self) -> f64 {
        Polyline2::length(self)
    }

    fn at_length(&self, length: f64) -> Option<Manifold1Pos2> {
        Polyline2::at_length(self, length).map(|s| s.to_manifold_pos())
    }

    fn at_closest_to_point(&self, point: &dyn PCoords<2>) -> Manifold1Pos2 {
        Polyline2::at_closest_to_point(self, &Point2::from(point.coords())).to_manifold_pos()
    }

    fn aabb(&self) -> Aabb2 {
        Polyline2::aabb(self)
    }

    fn to_points(&self, _tol: f64) -> Vec<Point2> {
        self.clone_points()
    }

    fn is_closed(&self) -> bool {
        Polyline2::is_closed(self)
    }

    fn at_start(&self) -> Manifold1Pos2 {
        self.at_front().to_manifold_pos()
    }

    fn at_end(&self) -> Manifold1Pos2 {
        self.at_back().to_manifold_pos()
    }
}

impl Intersection<&Circle2, Vec<Point2>> for Polyline2 {
    /// Computes a set of intersections between this curve and a circle.  The result is a list of
    /// points which are on both the curve and the circle.
    ///
    /// # Arguments
    ///
    /// * `other`:
    ///
    /// returns: Vec<OPoint<f64, Const<2>>, Global>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    fn intersection(&self, other: &Circle2) -> Vec<Point2> {
        let mut points = Vec::new();

        // TODO: We should be able to use the bvh to prune the segments we need to check
        for i in 0..self.count() - 1 {
            if let Ok(seg) = Segment2::new(&self.vtx(i), &self.vtx(i + 1)) {
                for p in other.intersection(&seg) {
                    points.push(p);
                }
            }
        }

        points
    }
}

pub struct Polyline2Iterator<'a> {
    curve: &'a Polyline2,
    index: usize,
}

impl<'a> Iterator for Polyline2Iterator<'a> {
    type Item = CurveStation2<'a>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.index < self.curve.count() {
            let r = self.curve.at_vertex(self.index);
            self.index += 1;
            Some(r)
        } else {
            None
        }
    }
}

fn resample_by_max_spacing(curve: &Polyline2, max_spacing: f64) -> Result<Polyline2> {
    let n = (curve.length() / max_spacing).ceil() as usize;
    resample_by_count(curve, n.max(2))
}

fn resample_by_spacing(curve: &Polyline2, spacing: f64) -> Result<Polyline2> {
    let mut positions = Vec::new();
    let mut length = 0.0;
    while length < curve.length() {
        positions.push(length);
        length += spacing;
    }

    let padding = (curve.length() - positions.last().unwrap()) / 2.0;
    for p in &mut positions {
        *p += padding;
    }

    resample_at_positions(curve, &positions)
}

fn resample_by_count(curve: &Polyline2, count: usize) -> Result<Polyline2> {
    if count < 2 {
        return Err("Must have a count of at least 2".into());
    }
    let mut positions = Vec::new();
    let l = curve.length();
    for i in 0..count {
        positions.push((l * i as f64 / (count - 1) as f64).clamp(0.0, l));
    }
    resample_at_positions(curve, &positions)
}

fn resample_at_positions(curve: &Polyline2, positions: &[f64]) -> Result<Polyline2> {
    let mut points = Vec::new();
    for p in positions {
        points.push(curve.at_length(*p).unwrap().point);
    }
    Polyline2::from_points(&points, curve.tol, curve.is_closed)
}

/// Generates the vertex between two offset segments, which is the point at the intersection of the
/// two segments. This assumes that (1) segment `a` and segment `b` were originally next to each
/// other, such that `a`'s endpoint was `b`'s starting point, and (2) the segments are offset by the
/// same distance.
///
/// If the two segments were parallel, the two segments will still share the same middle vertex,
/// which can be returned as is.
///
/// # Arguments
///
/// * `a`: the first segment, whose endpoint is the start of `b`
/// * `b`: the second segment, whose start is the endpoint of `a`
///
/// returns: Result<OPoint<f64, Const<2>>, Box<dyn Error, Global>>
fn vertex_between_segs(a: &Segment2, b: &Segment2) -> Result<Point2> {
    if dist(&a.b, &b.a) < 1e-10 {
        // If the segments are parallel, we can just return the endpoint of `a`
        Ok(a.b)
    } else if let Some((t0, _)) = intersection_param(&a.a, &a.dir(), &b.a, &b.dir()) {
        Ok(a.at(t0))
    } else {
        Err("Adjacent segments do not intersect".to_string().into())
    }
}

/// The shoelace sums of a closed polygon, taken relative to its first vertex.
///
/// Returns `(2A, Sx, Sy)` where `A` is the signed area and `(Sx, Sy) / (3 * 2A)` is the offset
/// of the area centroid from the first vertex. The polygon is the ring `points[0] -> ... ->
/// points[n-1] -> points[0]`, so a ring whose last vertex repeats its first is handled the same
/// as one that does not, since the repeated edge has zero length.
///
/// Measuring from the first vertex instead of the origin keeps the cross products small, which
/// preserves precision for a small loop at large coordinates.
fn shoelace_sums(points: &[Point2]) -> (f64, f64, f64) {
    let origin = points[0];
    let mut area2 = 0.0;
    let mut cx = 0.0;
    let mut cy = 0.0;

    for w in points.windows(2) {
        let a = w[0] - origin;
        let b = w[1] - origin;
        let cross = a.x * b.y - b.x * a.y;
        area2 += cross;
        cx += (a.x + b.x) * cross;
        cy += (a.y + b.y) * cross;
    }

    // The closing edge from the last vertex back to the first has b == 0 relative to the origin
    // and so contributes nothing to any of the sums.
    (area2, cx, cy)
}

#[cfg(test)]
pub mod tests {
    use super::*;
    use approx::assert_relative_eq;
    use std::f64::consts::PI;
    use test_case::test_case;

    // --- The convex hull of a curve ----------------------------------------------------------
    //
    // `make_hull` is the only place a parry type is returned from engeom's public API and read by
    // a live consumer: `py-engeom` unwraps it into a numpy array for `Polyline2.make_hull()`. The
    // winding it comes back in is parry's, documented as counter-clockwise since 0.8.0, and the
    // same contract as `convex_hull_2d`; see contract 4 in PARRY_MIGRATION.md.

    /// Twice the signed area of a closed point ring, positive when wound counter-clockwise.
    fn shoelace(points: &[Point2]) -> f64 {
        let mut total = 0.0;
        for i in 0..points.len() {
            let a = points[i];
            let b = points[(i + 1) % points.len()];
            total += a.x * b.y - b.x * a.y;
        }
        total
    }

    /// A curve that dents inward, so that some of its vertices are strictly inside the hull and
    /// the hull is not just the vertex list back again.
    fn dented_ring() -> Polyline2 {
        polyline2!(tol: 1e-9, closed: true;
            (0, 0), (4, 0), (4, 2), (2, 1), (0, 2)
        )
        .unwrap()
    }

    #[test]
    fn make_hull_returns_the_hull_wound_counter_clockwise() {
        let curve = dented_ring();
        let hull_points = curve.make_hull().unwrap();

        // The dent is excluded, so the hull is smaller than the curve
        assert!(
            hull_points.len() < curve.points().len(),
            "the hull kept every vertex, so the fixture has no interior point"
        );
        assert!(
            shoelace(&hull_points) > 0.0,
            "the hull came back wound clockwise"
        );

        // Every point of the hull is a vertex of the curve, not an invented one
        for h in &hull_points {
            assert!(
                curve.points().iter().any(|p| dist(p, h) < 1.0e-12),
                "{h:?} is not a vertex of the curve"
            );
        }

        // And every vertex of the curve is inside or on the hull. Walking the hull
        // counter-clockwise, an enclosed point is to the left of every edge.
        for p in curve.points() {
            for i in 0..hull_points.len() {
                let a = hull_points[i];
                let b = hull_points[(i + 1) % hull_points.len()];
                let cross = (b - a).x * (p - a).y - (b - a).y * (p - a).x;
                assert!(cross > -1.0e-9, "{p:?} is outside hull edge {i}");
            }
        }
    }

    #[test]
    fn make_hull_agrees_with_convex_hull_2d_on_the_same_points() {
        // Two routes to the same answer, one returning indices and one returning a polygon. They
        // are separate parry entry points, so they can drift apart.
        let curve = dented_ring();

        let by_index = convex_hull_2d(curve.points());
        let hull_points = curve.make_hull().unwrap();
        assert_eq!(by_index.len(), hull_points.len());

        // The same ring, but either may start at a different vertex of it
        let start = hull_points
            .iter()
            .position(|h| dist(&curve.points()[by_index[0]], h) < 1.0e-12)
            .expect("the index hull's first point is not on the polygon hull");
        for (k, i) in by_index.iter().enumerate() {
            let h = hull_points[(start + k) % hull_points.len()];
            assert_relative_eq!(curve.points()[*i], h, epsilon = 1.0e-12);
        }
    }

    pub fn sample1() -> Vec<(f64, f64)> {
        vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0)]
    }

    pub fn sample2() -> Vec<(f64, f64)> {
        vec![(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]
    }

    pub fn sample_points(p: &[(f64, f64)]) -> Vec<Point2> {
        p.iter().map(|(a, b)| Point2::new(*a, *b)).collect()
    }

    pub fn sample_points_scaled(p: &[(f64, f64)], f: f64) -> Vec<Point2> {
        p.iter().map(|(a, b)| Point2::new(*a * f, *b * f)).collect()
    }

    #[test]
    fn closed_within_bridges_a_gap_inside_the_limit() {
        // An open square missing its last side has ends one unit apart.
        let c = polyline2!((0, 0), (1, 0), (1, 1), (0, 1)).unwrap();
        assert!(!c.is_closed());

        let closed = c.closed_within(1.0).unwrap();
        assert!(closed.is_closed());
        assert_eq!(closed.count(), c.count() + 1);
        assert_relative_eq!(closed.vtx(closed.count() - 1), closed.vtx(0));
        assert_relative_eq!(closed.area().unwrap(), 1.0, epsilon = 1e-12);
        assert_relative_eq!(closed.tol(), c.tol());
    }

    #[test]
    fn closed_within_refuses_a_gap_beyond_the_limit() {
        let c = polyline2!((0, 0), (1, 0), (1, 1), (0, 1)).unwrap();
        let err = match c.closed_within(0.5) {
            Ok(_) => panic!("a gap of 1 must not close within 0.5"),
            Err(e) => e.to_string(),
        };
        assert!(
            err.contains("gap of 1"),
            "message should report the gap: {err}"
        );
        assert!(
            err.contains("0.5"),
            "message should report the limit: {err}"
        );
    }

    #[test]
    fn closed_within_leaves_a_closed_curve_alone() {
        let c = polyline2!(tol: 1e-6, closed: true; (0, 0), (1, 0), (1, 1), (0, 1)).unwrap();
        let again = c.closed_within(0.0).unwrap();
        assert!(again.is_closed());
        assert_eq!(again.count(), c.count());
        assert_eq!(again.points(), c.points());
    }

    /// `from_points_ccw` decides which way a sequence runs from the winding of its convex hull,
    /// so a hull returned the other way round reverses every curve built through it. The signed
    /// area is what that would show up in.
    #[test]
    fn from_points_ccw_orients_either_input_order_counter_clockwise() {
        // Not convex, so the hull leaves a vertex out and the direction has to be recovered from
        // the indices of the ones it keeps
        let ccw = sample_points(&[(0.0, 0.0), (2.0, 0.0), (2.0, 2.0), (1.0, 0.75), (0.0, 2.0)]);
        let cw: Vec<Point2> = ccw.iter().rev().copied().collect();

        let from_ccw = Polyline2::from_points_ccw(&ccw, 1e-8, true).unwrap();
        let from_cw = Polyline2::from_points_ccw(&cw, 1e-8, true).unwrap();

        assert!(from_ccw.signed_area().unwrap() > 0.0);
        assert!(from_cw.signed_area().unwrap() > 0.0);
        assert_relative_eq!(
            from_ccw.signed_area().unwrap(),
            from_cw.signed_area().unwrap(),
            epsilon = 1e-12
        );

        // The one already counter-clockwise is left in the order it came in
        assert_relative_eq!(from_ccw.vtx(1), ccw[1], epsilon = 1e-12);
    }

    #[test]
    fn area_of_ccw_square_is_positive() {
        let c = polyline2!(tol: 1e-6, closed: true; (0, 0), (1, 0), (1, 1), (0, 1)).unwrap();
        assert_relative_eq!(c.signed_area().unwrap(), 1.0, epsilon = 1e-12);
        assert_relative_eq!(c.area().unwrap(), 1.0, epsilon = 1e-12);
    }

    #[test]
    fn area_of_cw_square_is_negative_but_area_is_not() {
        let c = polyline2!(tol: 1e-6, closed: true; (0, 0), (0, 1), (1, 1), (1, 0)).unwrap();
        assert_relative_eq!(c.signed_area().unwrap(), -1.0, epsilon = 1e-12);
        assert_relative_eq!(c.area().unwrap(), 1.0, epsilon = 1e-12);
    }

    #[test]
    fn open_curve_has_no_area_or_centroid() {
        let c = polyline2!((0, 0), (1, 0), (1, 1), (0, 1)).unwrap();
        assert!(c.signed_area().is_none());
        assert!(c.area().is_none());
        assert!(c.area_centroid().is_none());
    }

    /// A closed ring whose last vertex explicitly repeats its first must agree with one that
    /// relies on `force_closed`, since both describe the same polygon.
    #[test]
    fn explicit_and_forced_closure_agree() {
        let forced = Polyline2::from_points(&sample_points(&sample1()), 1e-6, true).unwrap();
        let explicit = Polyline2::from_points(&sample_points(&sample2()), 1e-6, false).unwrap();
        assert!(explicit.is_closed());
        assert_relative_eq!(
            forced.signed_area().unwrap(),
            explicit.signed_area().unwrap()
        );
        assert_relative_eq!(
            forced.area_centroid().unwrap(),
            explicit.area_centroid().unwrap()
        );
    }

    /// The area centroid is the center of mass of the region, not the mean of its vertices. An
    /// L-shaped region distinguishes the two: its vertex mean is (1, 1), but its area centroid is
    /// not.
    #[test]
    fn area_centroid_of_l_shape() {
        let c = polyline2!(tol: 1e-6, closed: true; (0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2))
            .unwrap();
        assert_relative_eq!(c.area().unwrap(), 3.0, epsilon = 1e-12);

        // Two rectangles: [0,2]x[0,1] (area 2, centroid (1, 0.5)) and [0,1]x[1,2] (area 1,
        // centroid (0.5, 1.5)).
        let expected = Point2::new(2.5 / 3.0, 2.5 / 3.0);
        assert_relative_eq!(c.area_centroid().unwrap(), expected, epsilon = 1e-12);
    }

    #[test]
    fn area_centroid_ignores_winding() {
        let ccw =
            polyline2!(tol: 1e-6, closed: true; (0, 0), (2, 0), (2, 1), (1, 1), (1, 2), (0, 2))
                .unwrap();
        let cw = ccw.reversed();
        assert!(cw.is_closed());
        assert_relative_eq!(
            ccw.area_centroid().unwrap(),
            cw.area_centroid().unwrap(),
            epsilon = 1e-12
        );
    }

    /// Sampling a loop more densely changes the vertex mean but not the region, so the area
    /// centroid must remain unchanged. A circle offset from the origin makes any drift visible.
    #[test]
    fn area_centroid_does_not_depend_on_sampling_density() {
        let center = Point2::new(3.0, -2.0);
        let r = 1.5;
        for n in [8usize, 50, 1000] {
            let pts = (0..n)
                .map(|i| {
                    let t = 2.0 * PI * i as f64 / n as f64;
                    center + Vector2::new(r * t.cos(), r * t.sin())
                })
                .collect::<Vec<_>>();
            let c = Polyline2::from_points(&pts, 1e-9, true).unwrap();
            assert_relative_eq!(c.area_centroid().unwrap(), center, epsilon = 1e-9);

            // The inscribed regular n-gon has a known area.
            let expected = 0.5 * n as f64 * r * r * (2.0 * PI / n as f64).sin();
            assert_relative_eq!(c.signed_area().unwrap(), expected, epsilon = 1e-9);
        }
    }

    /// A small loop at large coordinates is where a naive shoelace loses digits to cancellation.
    #[test]
    fn area_keeps_precision_far_from_origin() {
        let x0 = 1.0e6;
        let y0 = -2.0e6;
        let s = 1.0e-3;
        let c = polyline2!(tol: 1e-9, closed: true; (x0, y0), (x0 + s, y0), (x0 + s, y0 + s), (x0, y0 + s))
            .unwrap();
        // The vertices themselves only hold about 1e-10 absolute at this magnitude, so the side
        // length is known to roughly 1e-7 relative before any sum is taken.
        assert_relative_eq!(c.signed_area().unwrap(), s * s, max_relative = 1e-6);
        assert_relative_eq!(
            c.area_centroid().unwrap(),
            Point2::new(x0 + s / 2.0, y0 + s / 2.0),
            epsilon = 1e-9
        );
    }

    /// A closed loop that doubles back over itself encloses nothing: it has an area of zero
    /// and no centroid, rather than a division by zero.
    #[test]
    fn degenerate_closed_loop_has_zero_area_and_no_centroid() {
        let c = polyline2!(tol: 1e-6, closed: true; (0, 0), (1, 0), (2, 0), (1, 0)).unwrap();
        assert!(c.is_closed());
        assert_relative_eq!(c.area().unwrap(), 0.0);
        assert!(c.area_centroid().is_none());
    }

    #[test]
    fn turning_angle_closed_forward() {
        let c = polyline2!(tol: 1e-4, closed: true; (0, 0), (1, 0), (1, 1), (0, 1)).unwrap();
        assert_relative_eq!(2.0 * PI, c.get_turning_angle());
    }

    #[test]
    fn turning_angle_closed_backward() {
        let c = polyline2!(tol: 1e-4, closed: true; (0, 0), (0, 1), (1, 1), (1, 0)).unwrap();
        assert_relative_eq!(-2.0 * PI, c.get_turning_angle());
    }

    #[test]
    fn offset_segments_closed() {
        let curve = Polyline2::from_points(&sample_points(&sample2()), 1e-6, true).unwrap();
        let offset = curve.offset_segments(0.1).unwrap();

        assert!(offset.is_closed());
        assert_eq!(offset.count(), curve.count());
        assert_relative_eq!(Point2::new(-0.1, -0.1), offset.vtx(0), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(1.1, -0.1), offset.vtx(1), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(1.1, 1.1), offset.vtx(2), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(-0.1, 1.1), offset.vtx(3), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(-0.1, -0.1), offset.vtx(4), epsilon = 1e-6);
    }

    #[test]
    fn offset_segments_open() {
        let curve = Polyline2::from_points(&sample_points(&sample1()), 1e-6, false).unwrap();
        let offset = curve.offset_segments(0.1).unwrap();

        assert!(!offset.is_closed());
        assert_eq!(offset.count(), curve.count());
        assert_relative_eq!(Point2::new(0.0, -0.1), offset.vtx(0), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(1.1, -0.1), offset.vtx(1), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(1.1, 1.1), offset.vtx(2), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(0.0, 1.1), offset.vtx(3), epsilon = 1e-6);
    }

    #[test]
    fn offset_segments_parallel() {
        let curve = Polyline2::from_points(
            &sample_points(&[(0.0, 0.0), (1.0, 0.0), (2.0, 0.0)]),
            1e-6,
            false,
        )
        .unwrap();

        let offset = curve.offset_segments(0.1).unwrap();
        assert!(!offset.is_closed());
        assert_eq!(offset.count(), curve.count());

        assert_relative_eq!(Point2::new(0.0, -0.1), offset.vtx(0), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(1.0, -0.1), offset.vtx(1), epsilon = 1e-6);
        assert_relative_eq!(Point2::new(2.0, -0.1), offset.vtx(2), epsilon = 1e-6);
    }

    #[test]
    fn closest_point() {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, true).unwrap();

        let p = curve.at_closest_to_point(&Point2::new(2.0, 0.5));
        assert_eq!(p.index, 1);
        assert_relative_eq!(1.0, p.point.x, epsilon = 1e-8);
        assert_relative_eq!(0.5, p.point.y, epsilon = 1e-8);
    }

    /// The container methods have to be a real path to the format, not just a forwarder that
    /// compiles. The chord tolerance and the closed flag are carried as file metadata and a flag
    /// bit rather than as geometry, so they are the things most likely to be quietly lost.
    #[test]
    fn a_curve_round_trips_through_the_container_methods() {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-4, true).unwrap();
        assert!(curve.is_closed());

        let path = std::env::temp_dir().join("engeom_polyline2_container.tccurve2");
        let tol = 1e-6;

        curve.save_tccurve2(&path, tol).unwrap();
        let back = Polyline2::load_tccurve2(&path).unwrap();

        assert_eq!(back.count(), curve.count());
        assert_eq!(back.is_closed(), curve.is_closed());
        assert_relative_eq!(back.tol(), curve.tol(), epsilon = 1e-15);
        for (a, b) in curve.points().iter().zip(back.points().iter()) {
            assert_relative_eq!(a, b, epsilon = tol);
        }

        let _ = std::fs::remove_file(&path);
    }

    /// An open curve must not come back closed, which is the failure that would follow from
    /// dropping the flag rather than storing it.
    #[test]
    fn an_open_curve_stays_open_through_the_container_methods() {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, false).unwrap();
        assert!(!curve.is_closed());

        let path = std::env::temp_dir().join("engeom_polyline2_container_open.tccurve2");
        curve.save_tccurve2(&path, 1e-6).unwrap();

        assert!(!Polyline2::load_tccurve2(&path).unwrap().is_closed());
        let _ = std::fs::remove_file(&path);
    }

    #[test]
    fn create_open() {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, false).unwrap();

        assert!(!curve.is_closed());
        assert_relative_eq!(3.0, curve.length(), epsilon = 1e-10);
    }

    #[test]
    fn create_force_closed() {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, true).unwrap();

        assert!(curve.is_closed());
        assert_relative_eq!(4.0, curve.length(), epsilon = 1e-10);
    }

    #[test]
    fn create_naturally_closed() {
        let points = sample_points(&sample2());
        let curve = Polyline2::from_points(&points, 1e-6, false).unwrap();

        assert!(curve.is_closed());
        assert_relative_eq!(4.0, curve.length(), epsilon = 1e-10);
    }

    #[test_case(0.5, 0, 0.5)]
    #[test_case(0.0, 0, 0.0)]
    #[test_case(2.0, 2, 0.0)]
    #[test_case(2.25, 2, 0.25)]
    fn test_lengths(l: f64, ei: usize, ef: f64) {
        let points = sample_points_scaled(&sample1(), 0.5);
        let curve = Polyline2::from_points(&points, 1e-6, true).unwrap();

        let r = curve.at_length(l * 0.5).unwrap();
        assert_eq!(ei, r.index);
        assert_relative_eq!(ef, r.fraction, epsilon = 1e-8);
    }

    #[test_case(0.5, (0.5, 0.0))]
    #[test_case(0.0, (0.0, 0.0))]
    #[test_case(2.0, (1.0, 1.0))]
    #[test_case(2.25, (0.75, 1.0))]
    fn points_at_length(l: f64, e: (f64, f64)) {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, true).unwrap();
        let result = curve.at_length(l).unwrap();

        assert_relative_eq!(e.0, result.point.x, epsilon = 1e-8);
        assert_relative_eq!(e.1, result.point.y, epsilon = 1e-8);
    }

    #[test_case(0.0, (-1.0, -1.0))]
    #[test_case(0.5, (0.0, -1.0))]
    #[test_case(1.0, (1.0, -1.0))]
    #[test_case(1.5, (1.0, 0.0))]
    #[test_case(2.0, (1.0, 1.0))]
    #[test_case(2.5, (0.0, 1.0))]
    #[test_case(3.0, (-1.0, 1.0))]
    #[test_case(3.5, (-1.0, 0.0))]
    #[test_case(4.0, (-1.0, -1.0))]
    fn normals_at_length_closed(l: f64, ec: (f64, f64)) {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, true).unwrap();
        let e = Unit::new_normalize(Vector2::new(ec.0, ec.1));
        let n = curve.at_length(l).unwrap().normal();

        assert_relative_eq!(e.x, n.x, epsilon = 1e-8);
        assert_relative_eq!(e.y, n.y, epsilon = 1e-8);
    }

    #[test_case(0.0, (0.0, -1.0))]
    #[test_case(0.5, (0.0, -1.0))]
    #[test_case(1.0, (1.0, -1.0))]
    #[test_case(1.5, (1.0, 0.0))]
    #[test_case(2.0, (1.0, 1.0))]
    #[test_case(2.5, (0.0, 1.0))]
    #[test_case(3.0, (0.0, 1.0))]
    fn normals_at_length_open(l: f64, ec: (f64, f64)) {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, false).unwrap();
        let e = Unit::new_normalize(Vector2::new(ec.0, ec.1));
        let n = curve.at_length(l).unwrap().normal();

        assert_relative_eq!(e.x, n.x, epsilon = 1e-8);
        assert_relative_eq!(e.y, n.y, epsilon = 1e-8);
    }

    #[test_case(0.001)]
    #[test_case(0.5)]
    #[test_case(0.75)]
    #[test_case(2.0)]
    #[test_case(2.1)]
    #[test_case(3.9)]
    fn distance_along(l: f64) {
        let points = sample_points(&sample1());
        let curve = Polyline2::from_points(&points, 1e-6, true).unwrap();
        let p = curve.at_length(l).unwrap().point;
        let d = curve.at_closest_to_point(&p);

        assert_relative_eq!(l, d.length_along(), epsilon = 1e-6);
    }

    #[test]
    fn polyline2_macro_builds_open_curve() {
        let curve = crate::polyline2!((0.0, 0.0), (1.0, 0.0), (1.0, 1.0)).unwrap();
        assert!(!curve.is_closed());
        assert_eq!(curve.count(), 3);
    }

    #[test]
    fn polyline2_macro_builds_force_closed_curve() {
        let curve =
            crate::polyline2!(tol: 1e-6, closed: true; (0.0, 0.0), (1.0, 0.0), (1.0, 1.0)).unwrap();
        assert!(curve.is_closed());
        assert_eq!(curve.count(), 4);
    }

    #[test]
    fn polyline2_macro_returns_error_for_too_few_points() {
        let result = crate::polyline2!((0.0, 0.0));
        assert!(result.is_err());
    }
}
