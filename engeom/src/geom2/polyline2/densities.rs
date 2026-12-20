//! This module has some special density-like functions for 2D curves.

use crate::common::DiscreteDomain;
use crate::geom2::LineOps2;
use crate::{Line2, Point2, Polyline2, Series1, Vector2};
use parry2d_f64::partitioning::TraversalAction;

impl Polyline2 {
    /// Calculates a `Series1` of the density of directional traversal along a given direction.
    ///
    /// Provide a parameterized line that defines the direction of interest. Imagine that the curve
    /// is reoriented so that the line origin is now at (0, 0) and the line direction is +Y. This
    /// method will then sweep through the X direction based on the provided spacing, looking at
    /// the bin from `x - bin_width / 2.0` to `x + bin_width / 2.0`, and calculating the amount of
    /// Y distance covered by the curve within that rectangular slice of space.
    ///
    /// The result will be a `Series1` struct containing the result. The domain (x values) of
    /// the series will correspond with the X values in the description above. The range (y values)
    /// will be the amount of Y distance covered by the curve in the associated bin.
    ///
    /// To transform an X position in the `Series1` domain back to a line in the original space,
    /// create a line at (x, 0) with a normal (0, 1) and transform it by the result of the
    /// `.to_iso_from_y()` method. Or, if you are using a `Line2` for the original line, use the
    /// `.offset_by(x)` method directly.
    ///
    /// # Arguments
    ///
    /// * `line`: A parameterized line that defines the direction of interest.
    /// * `spacing`: The spacing between bins in the X direction.
    /// * `bin_width`: The width of the bins in the X direction. The bin will range from `x -
    ///   bin_width / 2.0` to `x + bin_width / 2.0`.
    ///
    /// returns: Series1
    pub fn directional_density(
        &self,
        line: &impl LineOps2,
        spacing: f64,
        bin_width: f64,
    ) -> Series1 {
        let line = Line2::from(line);
        let iso = line.to_iso_from_y().inverse();
        let moved = self.new_transformed_by(&iso);

        let x0 = (moved.aabb().mins.x / spacing).floor() * spacing;
        let x1 = (moved.aabb().maxs.x / spacing).ceil() * spacing;
        let n = ((x1 - x0) / spacing).ceil() as usize + 1;
        let domain = DiscreteDomain::linear(x0, x1, n);
        let mut range = Vec::with_capacity(n);
        for x in domain.iter() {
            range.push(y_dist(&moved, x - bin_width / 2.0, x + bin_width / 2.0));
        }

        Series1::new(domain, range)
    }
}

fn y_dist(curve: &Polyline2, x0: f64, x1: f64) -> f64 {
    let mut candidates = Vec::new();
    curve.shape.bvh().traverse(|node| {
        if let Some(data) = node.leaf_data() {
            candidates.push(data)
        };

        if node.aabb().maxs.x <= x0 || node.aabb().mins.x >= x1 {
            TraversalAction::Prune
        } else {
            TraversalAction::Continue
        }
    });

    let l0 = Line2::new([x0, 0.0].into(), Vector2::y());
    let l1 = Line2::new([x1, 0.0].into(), Vector2::y());

    let mut sum = 0.0;
    for i in candidates.iter() {
        let edge = curve.shape.indices()[*i as usize];
        let p0 = curve.points()[edge[0] as usize];
        let p1 = curve.points()[edge[1] as usize];

        // Check for complete miss
        if p0.x.max(p1.x) <= x0 || p0.x.min(p1.x) >= x1 {
            continue;
        }

        let l = Line2::from_points(&p0, &p1);

        // Each end is clipped to the side of the band it actually falls outside of. Clipping both
        // ends against the same line, or against the wrong one, measures a span the edge never
        // covered: an edge running from beyond `x1` down into the band would be measured from
        // `x0` instead of from `x1`.
        let clip = |p: Point2| {
            if p.x < x0 {
                l0.intersect(&l).unwrap()
            } else if p.x > x1 {
                l1.intersect(&l).unwrap()
            } else {
                p
            }
        };

        sum += (clip(p1).y - clip(p0).y).abs();
    }

    sum
}

#[cfg(test)]
mod tests {
    use super::super::tests::sample_points;
    use super::*;
    use approx::assert_abs_diff_eq;

    #[test]
    fn y_dist_vertical() {
        let points = sample_points(&[(0.0, 0.0), (1.0, 0.0), (1.0, 2.0), (2.0, 2.0)]);
        let curve = Polyline2::from_points(&points, 0.01, false).unwrap();
        assert_abs_diff_eq!(y_dist(&curve, 0.5, 1.5), 2.0);
    }

    #[test]
    fn y_dist_diagonal() {
        let points = sample_points(&[(0.0, 0.0), (2.0, 2.0)]);
        let curve = Polyline2::from_points(&points, 0.01, false).unwrap();
        assert_abs_diff_eq!(y_dist(&curve, 0.5, 1.5), 1.0);
    }

    /// The y-extent of the curve inside the vertical band, computed by clipping each edge in its
    /// own parameter rather than by intersecting lines, so it shares no branch with `y_dist`.
    fn manual_y_dist(curve: &Polyline2, x0: f64, x1: f64) -> f64 {
        let mut sum = 0.0;
        for i in 0..curve.points().len() - 1 {
            let p0 = curve.points()[i];
            let p1 = curve.points()[i + 1];
            let dx = p1.x - p0.x;

            let (mut t0, mut t1) = (0.0f64, 1.0f64);
            if dx.abs() < 1e-15 {
                // A vertical edge is either wholly in the band or wholly out of it. `y_dist`
                // tests the band with strict inequalities, so one exactly on a wall is out.
                if p0.x <= x0 || p0.x >= x1 {
                    continue;
                }
            } else {
                let a = (x0 - p0.x) / dx;
                let b = (x1 - p0.x) / dx;
                let (lo, hi) = if a < b { (a, b) } else { (b, a) };
                t0 = t0.max(lo);
                t1 = t1.min(hi);
                if t1 <= t0 {
                    continue;
                }
            }

            sum += ((p1.y - p0.y) * (t1 - t0)).abs();
        }
        sum
    }

    #[test]
    fn y_dist_clips_an_edge_that_runs_right_to_left_into_the_band() {
        // A single edge entering the band from beyond its far wall. Clipping its outside end
        // against the near wall instead measures from x = 0.5 rather than x = 1.5 and reports
        // 0.375, which is what this did before the clip was made side aware.
        let points = sample_points(&[(1.6, 0.0), (0.8, 1.0)]);
        let curve = Polyline2::from_points(&points, 1e-9, false).unwrap();

        assert_abs_diff_eq!(y_dist(&curve, 0.5, 1.5), 0.875, epsilon = 1e-12);
    }

    #[test]
    fn y_dist_matches_clipping_every_edge_in_its_own_parameter() {
        // Curves that double back in x, so that edges enter and leave the band from both sides,
        // which is the case the clipping gets wrong if it is not side aware. The zigzag has
        // enough edges for the traversal to prune subtrees rather than visit all of them.
        let zigzag: Vec<(f64, f64)> = (0..40)
            .map(|i| {
                let t = i as f64;
                (2.0 + 1.8 * (t * 0.7).sin(), t * 0.25)
            })
            .collect();

        let cases: Vec<Vec<(f64, f64)>> = vec![
            zigzag,
            vec![(1.6, 0.0), (0.8, 1.0)],
            vec![(0.0, 0.0), (2.0, 1.0), (0.0, 2.0), (2.0, 3.0)],
            vec![(2.0, 0.0), (0.0, 2.0)],
            vec![(1.0, 0.0), (1.0, 2.0), (3.0, 2.0), (3.0, 0.0)],
        ];

        let mut nonzero = 0;
        for points in cases {
            let curve = Polyline2::from_points(&sample_points(&points), 1e-9, false).unwrap();

            // Bands of several widths, swept across the curve and past both ends of it
            for width in [0.05, 0.37, 1.0, 3.0] {
                for k in -30..=60 {
                    let center = k as f64 * 0.1;
                    let (x0, x1) = (center - width / 2.0, center + width / 2.0);

                    let got = y_dist(&curve, x0, x1);
                    let want = manual_y_dist(&curve, x0, x1);
                    assert_abs_diff_eq!(got, want, epsilon = 1e-9);

                    if want > 1e-9 {
                        nonzero += 1;
                    }
                }
            }
        }

        // A guard on the sweep rather than on the code: if the bands stopped reaching the curves,
        // every comparison above would hold at zero.
        assert!(nonzero > 500, "only {nonzero} bands covered any curve");
    }

    #[test]
    fn directional_density_totals_the_travel_along_the_line_it_was_given() {
        // With bins as wide as their spacing, the bins tile the curve, so the total has to come
        // out as the whole of the curve's travel along the line's direction, however the curve
        // wanders across it. Which axis that is comes from the line: the curve is reoriented so
        // that the line direction becomes +Y, so a line along +X totals the curve's X travel.
        let points = sample_points(&[(0.0, 0.0), (2.0, 1.0), (0.5, 2.0), (3.0, 3.5), (1.0, 4.0)]);
        let curve = Polyline2::from_points(&points, 1e-9, false).unwrap();

        let travel = |axis: fn(&Point2) -> f64| -> f64 {
            (0..curve.points().len() - 1)
                .map(|i| (axis(&curve.points()[i + 1]) - axis(&curve.points()[i])).abs())
                .sum()
        };

        let spacing = 0.01;
        for (dir, expected) in [
            (Vector2::x(), travel(|p| p.x)),
            (Vector2::y(), travel(|p| p.y)),
        ] {
            let line = Line2::new([0.0, 0.0].into(), dir);
            let density = curve.directional_density(&line, spacing, spacing);

            let total: f64 = density.xys().map(|(_, y)| *y).sum();
            assert_abs_diff_eq!(total, expected, epsilon = 1e-6);
        }

        // The two axes differ, so neither case above could have passed by measuring the other
        assert!((travel(|p| p.x) - travel(|p| p.y)).abs() > 1.0);
    }

    #[test]
    fn directional_density() {
        let points = sample_points(&[(0.0, 0.0), (0.0, 1.0), (2.0, 1.0), (2.0, 2.0)]);
        let curve = Polyline2::from_points(&points, 0.01, false).unwrap();
        let line = Line2::new([0.0, 0.0].into(), Vector2::x());
        let density = curve.directional_density(&line, 0.1, 0.1);

        let (x, y) = density.global_maxima_xy();
        assert_abs_diff_eq!(y, 2.0);
        assert_abs_diff_eq!(x, -1.0);
    }
}
