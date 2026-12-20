//! Tools for working with axis-aligned bounding boxes in 2D space.

use crate::common::IntervalOps;
use crate::{AngleInterval, Circle2, Point2, Vector2};
use std::f64::consts::{FRAC_PI_2, PI};

/// An axis-aligned bounding box in 2D space.
///
/// This is one of `engeom`'s 2D geometric primitives.
pub type Aabb2 = crate::common::aabb::Aabb<2>;

pub fn circle_aabb2(center: &Point2, radius: f64) -> Aabb2 {
    let half_extents = Vector2::new(radius, radius);
    Aabb2::new(center - half_extents, center + half_extents)
}

pub fn arc_aabb2(circle: &Circle2, angle0: f64, angle: f64) -> Aabb2 {
    // TODO: this can probably still be made better, ideally removing all the branching
    // Note, the only reason this particular function warrants any further performance consideration
    // is because when we created the rule that we weren't going to cache values in geometric
    // primitives anymore, Arc2 was the only entity left that had a non-trivial calculation, and
    // it was for this. The original implementation I had was extremely naive (I was in a rush),
    // so this implementation is already a huge step up. However, if we can make the AABB
    // creation fast enough here that we don't care about caching it, we can defer/avoid the need
    // to address the fact that all our AABBs are generated on demand for the current entities that
    // implement BoundaryElement.  Otherwise we probably need to add complexity in the CompositeCurve2
    // struct to deal with it.

    let e0 = circle.point_at_angle(angle0);
    let e1 = circle.point_at_angle(angle0 + angle);
    let check = AngleInterval::new_start_angle(angle0, angle);

    let mut mins = e0;
    let mut maxs = e0;
    mins.x = mins.x.min(e1.x);
    maxs.x = maxs.x.max(e1.x);
    mins.y = mins.y.min(e1.y);
    maxs.y = maxs.y.max(e1.y);

    if check.contains_value(0.0) {
        maxs.x = circle.center.x + circle.radius;
    }
    if check.contains_value(FRAC_PI_2) {
        maxs.y = circle.center.y + circle.radius;
    }
    if check.contains_value(PI) {
        mins.x = circle.center.x - circle.radius;
    }
    if check.contains_value(3.0 * FRAC_PI_2) {
        mins.y = circle.center.y - circle.radius;
    }

    Aabb2::new(mins, maxs)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::linear_space;
    use crate::common::points::dist;
    use crate::common::random_geometry::RandomGeometry2;
    use approx::assert_relative_eq;

    #[test]
    fn circle_aabb2_is_the_square_that_touches_the_circle() {
        let center = Point2::new(-3.0, 2.0);
        let aabb = circle_aabb2(&center, 1.5);

        assert_relative_eq!(aabb.mins, Point2::new(-4.5, 0.5), epsilon = 1e-12);
        assert_relative_eq!(aabb.maxs, Point2::new(-1.5, 3.5), epsilon = 1e-12);

        // The box touches the circle at the four axis points and encloses every point of it
        let circle = Circle2::from_point(center, 1.5);
        for i in 0..360 {
            let p = circle.point_at_angle(i as f64 * PI / 180.0);
            assert!(aabb.contains_local_point(&p), "{p:?} is outside the box");
        }
    }

    // --- What engeom reads off an Aabb2 -------------------------------------------------------
    //
    // `Aabb2` is engeom's name for the geometry library's own box type, so its accessors are part
    // of engeom's public surface without engeom defining any of them. `half_extents` against
    // `extents` is the pair worth stating: they differ by a factor of two, both are read in
    // production code, and a swap would compile.

    #[test]
    fn an_aabb2_reports_its_center_and_its_extents() {
        let aabb = Aabb2::new(Point2::new(-1.0, 2.0), Point2::new(3.0, 8.0));

        assert_relative_eq!(aabb.center(), Point2::new(1.0, 5.0), epsilon = 1e-12);

        // The full span across each axis
        assert_relative_eq!(aabb.extents(), Vector2::new(4.0, 6.0), epsilon = 1e-12);

        // And half of it, which is what an oriented box is built from
        assert_relative_eq!(aabb.half_extents(), Vector2::new(2.0, 3.0), epsilon = 1e-12);
    }

    #[test]
    fn an_aabb2_contains_the_points_on_its_own_boundary() {
        // Point-in-box filtering reads this, so whether the boundary counts as inside decides
        // whether a point sitting on a grid line is kept or dropped
        let aabb = Aabb2::new(Point2::new(-1.0, 2.0), Point2::new(3.0, 8.0));

        assert!(aabb.contains_local_point(&aabb.center()));
        for corner in [
            Point2::new(-1.0, 2.0),
            Point2::new(3.0, 2.0),
            Point2::new(3.0, 8.0),
            Point2::new(-1.0, 8.0),
        ] {
            assert!(aabb.contains_local_point(&corner), "corner {corner:?}");
        }
        assert!(aabb.contains_local_point(&Point2::new(-1.0, 5.0)));

        // And nothing outside it
        assert!(!aabb.contains_local_point(&Point2::new(-1.001, 5.0)));
        assert!(!aabb.contains_local_point(&Point2::new(1.0, 8.001)));
    }

    #[test]
    fn stress_test_arc_aabb2() {
        let mut rng = RandomGeometry2::new();

        for _ in 0..1000 {
            let center = Point2::new(0.0, 0.0);
            let radius = rng.positive(10.0);
            let circle = Circle2::from_point(center, radius);
            let angle0 = rng.angle_sym_pi();
            let angle = rng.angle_sym_2pi();

            let aabb = arc_aabb2(&circle, angle0, angle);

            let thetas = linear_space(angle0, angle0 + angle, 1000);
            let points = thetas
                .iter()
                .map(|&t| circle.point_at_angle(t))
                .collect::<Vec<_>>();
            let expected = Aabb2::from_points(points);
            assert!(
                dist(&aabb.mins, &expected.mins) < 1.0e-4,
                "radius: {}, angle0: {}, angle: {}",
                radius,
                angle0,
                angle
            );
            assert!(
                dist(&aabb.maxs, &expected.maxs) < 1.0e-4,
                "radius: {}, angle0: {}, angle: {}",
                radius,
                angle0,
                angle
            );

            // assert_relative_eq!(aabb.mins, expected.mins, epsilon = 1.0e-4);
            // assert_relative_eq!(aabb.maxs, expected.maxs, epsilon = 1.0e-4);
        }
    }

    #[test]
    fn arc_aabb_failure_case1() {
        let r = 4.865468058323412;
        let a0 = -2.3109122718910333;
        let a = 1.806427857721145;

        // Construct the expected AABB
        let circle = Circle2::from_point(Point2::new(0.0, 0.0), r);
        let thetas = linear_space(a0, a0 + a, 1000);
        let points = thetas
            .iter()
            .map(|&t| circle.point_at_angle(t))
            .collect::<Vec<_>>();
        let expected = Aabb2::from_points(points);

        // Construct the AABB using the function
        let aabb = arc_aabb2(&circle, a0, a);

        assert_relative_eq!(aabb.mins, expected.mins, epsilon = 1.0e-4);
        assert_relative_eq!(aabb.maxs, expected.maxs, epsilon = 1.0e-4);
    }

    #[test]
    fn arc_aabb_failure_case2() {
        let r = 2.3918324202302066;
        let a0 = -3.1342936470156273;
        let a = -4.057966682848482;

        // Construct the expected AABB
        let circle = Circle2::from_point(Point2::new(0.0, 0.0), r);
        let thetas = linear_space(a0, a0 + a, 1000);
        let points = thetas
            .iter()
            .map(|&t| circle.point_at_angle(t))
            .collect::<Vec<_>>();
        let expected = Aabb2::from_points(points);

        // Construct the AABB using the function
        let aabb = arc_aabb2(&circle, a0, a);

        assert_relative_eq!(aabb.mins, expected.mins, epsilon = 1.0e-4);
        assert_relative_eq!(aabb.maxs, expected.maxs, epsilon = 1.0e-4);
    }
}
