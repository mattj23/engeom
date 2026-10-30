//! Closed-form rigid alignment from known point correspondences.

use crate::common::AlignError;
use crate::na::{Matrix3, Rotation3, Translation3, UnitQuaternion};
use crate::{Iso3, Point3, Result, Vector3};

/// Finds the rigid transform that best maps `src` onto `dst` in the weighted least-squares sense,
/// where `src[i]` corresponds to `dst[i]`.
///
/// This is the Kabsch (or Umeyama without scale) solution: the rotation comes from the singular
/// value decomposition of the weighted cross-covariance of the two centered point sets, with a
/// correction that prevents the result from being a reflection. This closed-form solution does
/// not need a starting pose, which makes it a suitable seed for an iterative alignment such as
/// [`crate::geom3::align3::points_to_surface3`] when correspondences are known, for example from
/// fiducials.
///
/// The returned transform `T` minimizes `sum(w_i * |T * src_i - dst_i|^2)`.
///
/// # Arguments
///
/// * `src`: the points to be moved
/// * `dst`: the points they should land on, the same length as `src`
/// * `weights`: an optional non-negative weight for each correspondence. If `None`, every
///   correspondence has a weight of 1. A zero weight excludes a correspondence.
///
/// returns: Result<Iso3>
///
/// # Errors
///
/// Returns a boxed [`AlignError`] in these cases:
///
/// * [`AlignError::TooFewPoints`] when there are fewer than three correspondences
/// * [`AlignError::InvalidParams`] when the lengths do not match, a weight is negative or not
///   finite, the weights sum to zero, or the weighted points are collinear or coincident, which
///   leaves the rotation about their line undetermined
///
/// # Examples
///
/// ```
/// use engeom::{Iso3, Point3, Vector3};
/// use engeom::geom3::align3::rigid_from_correspondences;
/// use approx::assert_relative_eq;
///
/// let src = vec![
///     Point3::new(0.0, 0.0, 0.0),
///     Point3::new(1.0, 0.0, 0.0),
///     Point3::new(0.0, 2.0, 0.0),
///     Point3::new(0.0, 0.0, 3.0),
/// ];
/// let truth = Iso3::new(Vector3::new(1.0, -2.0, 0.5), Vector3::new(0.1, 0.2, -0.3));
/// let dst: Vec<Point3> = src.iter().map(|p| truth * p).collect();
///
/// let found = rigid_from_correspondences(&src, &dst, None).unwrap();
/// for (s, d) in src.iter().zip(dst.iter()) {
///     assert_relative_eq!(found * s, *d, epsilon = 1e-10);
/// }
/// ```
pub fn rigid_from_correspondences(
    src: &[Point3],
    dst: &[Point3],
    weights: Option<&[f64]>,
) -> Result<Iso3> {
    Ok(rigid_fit(src, dst, weights)?)
}

fn rigid_fit(
    src: &[Point3],
    dst: &[Point3],
    weights: Option<&[f64]>,
) -> std::result::Result<Iso3, AlignError> {
    if src.len() != dst.len() {
        return Err(AlignError::InvalidParams(format!(
            "there are {} source points but {} destination points",
            src.len(),
            dst.len()
        )));
    }

    if src.len() < 3 {
        return Err(AlignError::TooFewPoints {
            given: src.len(),
            needed: 3,
        });
    }

    if let Some(w) = weights {
        if w.len() != src.len() {
            return Err(AlignError::InvalidParams(format!(
                "there are {} weights but {} correspondences",
                w.len(),
                src.len()
            )));
        }
        if let Some(i) = w.iter().position(|v| !v.is_finite() || *v < 0.0) {
            return Err(AlignError::InvalidParams(format!(
                "weights[{i}] is {}, but every weight must be finite and non-negative",
                w[i]
            )));
        }
    }

    let weight = |i: usize| weights.map_or(1.0, |w| w[i]);

    let total: f64 = (0..src.len()).map(weight).sum();
    if total <= 0.0 {
        return Err(AlignError::InvalidParams(
            "the correspondence weights sum to zero".into(),
        ));
    }

    let mut cs = Vector3::zeros();
    let mut cd = Vector3::zeros();
    for i in 0..src.len() {
        cs += src[i].coords * weight(i);
        cd += dst[i].coords * weight(i);
    }
    cs /= total;
    cd /= total;

    let mut h = Matrix3::zeros();
    for i in 0..src.len() {
        h += (src[i].coords - cs) * (dst[i].coords - cd).transpose() * weight(i);
    }

    let svd = h.svd(true, true);
    let (Some(u), Some(v_t)) = (svd.u, svd.v_t) else {
        return Err(AlignError::InvalidParams(
            "the cross-covariance decomposition failed".into(),
        ));
    };

    // Collinear or coincident points leave the cross-covariance with rank one or less, and the
    // rotation about their common line is then undetermined.
    let mut s = svd.singular_values;
    s.as_mut_slice().sort_by(|a, b| b.total_cmp(a));
    if s[0] <= 0.0 || s[1] <= s[0] * 1e-10 {
        return Err(AlignError::InvalidParams(
            "the correspondences are collinear or coincident, so the rotation is undetermined"
                .into(),
        ));
    }

    // The least-squares orthogonal matrix may be a reflection; flipping the axis of the smallest
    // singular value gives the best proper rotation instead.
    let v = v_t.transpose();
    let d = (v * u.transpose()).determinant().signum();
    let correction = Matrix3::from_diagonal(&Vector3::new(1.0, 1.0, d));
    let r = v * correction * u.transpose();

    let rotation = UnitQuaternion::from_rotation_matrix(&Rotation3::from_matrix_unchecked(r));
    let translation = cd - rotation * cs;

    Ok(Iso3::from_parts(Translation3::from(translation), rotation))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::random_geometry::RandomGeometry3;
    use approx::assert_relative_eq;

    fn error_of(result: Result<Iso3>) -> AlignError {
        result
            .unwrap_err()
            .downcast_ref::<AlignError>()
            .expect("error should downcast to AlignError")
            .clone()
    }

    #[test]
    fn recovers_random_transforms() {
        let mut rg = RandomGeometry3::from_seed(11);
        for _ in 0..50 {
            let truth = rg.iso3(100.0);
            let src: Vec<Point3> = (0..10).map(|_| rg.point(50.0)).collect();
            let dst: Vec<Point3> = src.iter().map(|p| truth * p).collect();

            let found = rigid_from_correspondences(&src, &dst, None).unwrap();
            for (s, d) in src.iter().zip(dst.iter()) {
                assert_relative_eq!(found * s, *d, epsilon = 1e-10);
            }
        }
    }

    #[test]
    fn three_points_are_exact() {
        let mut rg = RandomGeometry3::from_seed(5);
        for _ in 0..50 {
            let truth = rg.iso3(10.0);
            let src: Vec<Point3> = (0..3).map(|_| rg.point(5.0)).collect();
            let dst: Vec<Point3> = src.iter().map(|p| truth * p).collect();

            let found = rigid_from_correspondences(&src, &dst, None).unwrap();
            assert_relative_eq!(
                found.to_homogeneous(),
                truth.to_homogeneous(),
                epsilon = 1e-9
            );
        }
    }

    #[test]
    fn planar_points_are_not_reflected() {
        // Coplanar points make the smallest singular value zero, which can cause a naive solution
        // to produce a reflection.
        let truth = Iso3::new(Vector3::new(0.0, 1.0, 2.0), Vector3::new(2.5, -0.4, 1.1));
        let src = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(4.0, 0.0, 0.0),
            Point3::new(0.0, 3.0, 0.0),
            Point3::new(2.0, 5.0, 0.0),
        ];
        let dst: Vec<Point3> = src.iter().map(|p| truth * p).collect();
        let found = rigid_from_correspondences(&src, &dst, None).unwrap();
        assert_relative_eq!(
            found.rotation.to_rotation_matrix().matrix().determinant(),
            1.0,
            epsilon = 1e-12
        );
        for (s, d) in src.iter().zip(dst.iter()) {
            assert_relative_eq!(found * s, *d, epsilon = 1e-10);
        }
    }

    #[test]
    fn a_zero_weight_outlier_is_ignored() {
        let mut rg = RandomGeometry3::from_seed(8);
        let truth = rg.iso3(10.0);
        let src: Vec<Point3> = (0..8).map(|_| rg.point(20.0)).collect();
        let mut dst: Vec<Point3> = src.iter().map(|p| truth * p).collect();
        dst[3] += Vector3::new(50.0, -20.0, 10.0);

        let mut weights = vec![1.0; src.len()];
        let unweighted = rigid_from_correspondences(&src, &dst, Some(&weights)).unwrap();
        assert!((unweighted * src[0] - truth * src[0]).norm() > 1e-3);

        weights[3] = 0.0;
        let found = rigid_from_correspondences(&src, &dst, Some(&weights)).unwrap();
        for i in [0, 1, 2, 4, 5, 6, 7] {
            assert_relative_eq!(found * src[i], truth * src[i], epsilon = 1e-10);
        }
    }

    #[test]
    fn collinear_input_is_rejected() {
        let src: Vec<Point3> = (0..5)
            .map(|i| Point3::new(i as f64, 2.0 * i as f64, 1.0))
            .collect();
        let dst = src.clone();
        assert!(matches!(
            error_of(rigid_from_correspondences(&src, &dst, None)),
            AlignError::InvalidParams(_)
        ));

        // Weighting away all but two points also makes the input collinear.
        let src = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        assert!(matches!(
            error_of(rigid_from_correspondences(
                &src,
                &src,
                Some(&[1.0, 1.0, 0.0])
            )),
            AlignError::InvalidParams(_)
        ));
    }

    #[test]
    fn bad_arguments_are_rejected() {
        let p = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        assert_eq!(
            error_of(rigid_from_correspondences(&p[..2], &p[..2], None)),
            AlignError::TooFewPoints {
                given: 2,
                needed: 3
            }
        );
        assert!(matches!(
            error_of(rigid_from_correspondences(&p, &p[..2], None)),
            AlignError::InvalidParams(_)
        ));
        for bad in [
            vec![1.0, 1.0],
            vec![1.0, -1.0, 1.0],
            vec![1.0, f64::NAN, 1.0],
            vec![0.0, 0.0, 0.0],
        ] {
            assert!(matches!(
                error_of(rigid_from_correspondences(&p, &p, Some(&bad))),
                AlignError::InvalidParams(_)
            ));
        }
    }
}
