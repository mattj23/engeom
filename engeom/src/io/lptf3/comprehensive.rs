use crate::common::ToParry;
use crate::common::{DiscreteDomain, IndexMask};
use crate::geom3::Ray3;
use crate::io::lptf3::{Lptf3Loader, Lptf3UncertaintyModel};
use crate::io::{Lptf3DsParams, Lptf3Load, load_lptf3_mesh_data};
use crate::sensors::LaserProfileGeom;
use crate::{Mesh3, Point3, PointCloud3, Result, SurfacePoint3, UnitVec3};
use parry3d_f64::query::RayCast;
use rayon::prelude::*;
use std::path::Path;

struct ProcessedFrame {
    y: f64,
    points: Vec<Point3>,
    normals: Vec<UnitVec3>,
    colors: Vec<u8>,
}

impl ProcessedFrame {
    fn new(y: f64, points: Vec<Point3>, normals: Vec<UnitVec3>, colors: Vec<u8>) -> Self {
        Self {
            y,
            points,
            normals,
            colors,
        }
    }
}

/// Load a laser profile scan as a point cloud with a normal at every point, dropping the points
/// at the ends of each profile and next to gaps in it, where the sensor is least reliable.
///
/// Each normal is the normal of the closest face of a smoothed, downsampled mesh of the same scan.
/// Smoothing makes the normals far more reliable than the raw points would, but on surfaces seen
/// nearly edge-on it can tip an estimate slightly past what the sensor could have seen.
///
/// # Arguments
///
/// * `file_path`: the `.lptf3` file to load
/// * `uncertainty_model`: when given, sets each point's standard deviation from its position in
///   the profile. Without one the cloud has no standard deviations.
/// * `bad_edge_count`: how many row spacings (the scan's y translation per frame) from the ends
///   of a profile, and from a gap in it, a point must be to be kept
/// * `sensor`: when given, the geometry of the sensor that took the scan (in the frame of each
///   profile, see `LaserProfileGeom`), paired with an optional occlusion offset:
///   - every normal is constrained to face both the emitter and the detector (see
///     `LaserProfileGeom::constrain_normal`), since a surface facing away from either cannot
///     have been measured. Without the sensor geometry the normals are left as estimated, and on
///     production scans around 100 to 200 per million of them face slightly away from the sensor.
///   - with an occlusion offset, a point is dropped when the ray from it towards the detector,
///     started this far off the surface, hits the smoothed mesh. `None` keeps every point.
///
///   For example, `Some((&geom, Some(0.1)))` constrains the normals and drops occluded points,
///   `Some((&geom, None))` only constrains the normals, and `None` does neither.
///
/// returns: Result<PointCloud3, Box<dyn Error, Global>>
pub fn load_lptf3_comprehensive(
    file_path: &Path,
    uncertainty_model: Option<&dyn Lptf3UncertaintyModel>,
    bad_edge_count: usize,
    sensor: Option<(&LaserProfileGeom, Option<f64>)>,
) -> Result<PointCloud3> {
    // This mesh is used only as a query surface, to get a normal at every point and to check
    // whether a point is occluded from the detector, so it carries no attributes of its own.
    let base_params = Lptf3Load::SmoothSample(Lptf3DsParams::new(8, 1.5, 1.0, 1.0));
    let (base_points, base_faces, _, _) =
        load_lptf3_mesh_data(file_path, base_params, None)?.into_parts();
    let mesh = Mesh3::new(base_points, base_faces, false);

    let mut loader = Lptf3Loader::new(file_path, None, false)?;

    let mut frames = Vec::new();
    while let Some(frame) = loader.get_next_frame_points()? {
        if frame.points.len() < 2 {
            continue;
        }
        frames.push(frame);
    }

    let mut results = frames
        .par_iter()
        .map(|frame| {
            let mut edge_mask = IndexMask::new(frame.points.len(), false);
            edge_mask.set(0, true);
            edge_mask.set(frame.points.len() - 1, true);

            for i0 in 0..frame.points.len() - 2 {
                let i1 = i0 + 1;
                let p0 = frame.points[i0].as_point2();
                let p1 = frame.points[i1].as_point2();

                if (p1 - p0).norm() > loader.y_translation * 100.0 {
                    edge_mask.set(i0, true);
                    edge_mask.set(i1, true);
                }
            }

            // Pass to mark neighbors of bad edges
            let xs = edge_mask
                .to_indices()
                .iter()
                .map(|&i| frame.points[i].x)
                .collect::<Vec<_>>();
            let xs = DiscreteDomain::try_from(xs).expect("Failed to create discrete domain");
            let mut ci = xs
                .closest_index(frame.points[0].x)
                .expect("Failed to find closest index");

            for (i, p) in frame.points.iter().enumerate() {
                if edge_mask.get(i) {
                    continue;
                }

                let d0 = (p.x - xs.values()[ci]).abs();
                let d1 = if ci < xs.values().len() - 1 {
                    (p.x - xs.values()[ci + 1]).abs()
                } else {
                    f64::INFINITY
                };
                if d1 < d0 {
                    ci += 1;
                }
                let d = d0.min(d1);

                if d < loader.y_translation * bad_edge_count as f64 {
                    edge_mask.set(i, true);
                    continue;
                }
            }

            // Figure out the position of the scanner head

            let mut points = Vec::new();
            let mut normals = Vec::new();
            let mut colors = Vec::new();
            edge_mask.not_mut();

            for i in edge_mask.to_indices() {
                let p = frame.points[i].at_y(frame.y_pos);

                if let Some((geom, Some(offset))) = sensor {
                    let detector = Point3::new(0.0, frame.y_pos + geom.detector_y, geom.detector_z);
                    let ray_point = SurfacePoint3::new_normalize(p, detector - p).shifted(offset);
                    let ray = Ray3::from(&ray_point);
                    let intersect =
                        mesh.tri_mesh()
                            .cast_local_ray(&ray.to_parry(), f64::INFINITY, false);
                    if intersect.is_some() {
                        continue;
                    }
                }

                let mut normal = mesh.surface_closest_to(&p).sp.normal;
                if let Some((geom, _)) = sensor {
                    // The sensor's frame is the profile's own, so the point is taken at y = 0
                    normal = geom.constrain_normal(&frame.points[i].at_zero(), &normal);
                }
                points.push(p);
                normals.push(normal);

                if let Some(color) = frame.points[i].color {
                    colors.push(color);
                }
            }

            ProcessedFrame::new(frame.y_pos, points, normals, colors)
        })
        .collect::<Vec<_>>();

    results.sort_by(|a, b| a.y.partial_cmp(&b.y).unwrap());
    let mut points = Vec::new();
    let mut normals = Vec::new();
    let mut colors = Vec::new();
    let mut uncertainties = Vec::new();

    for frame in results {
        points.extend(frame.points);
        normals.extend(frame.normals);
        colors.extend(frame.colors.iter().map(|&c| [c; 3]));
    }

    if let Some(model) = uncertainty_model {
        for p in points.iter() {
            uncertainties.push(model.value(p.x, p.z));
        }
    }

    let c = if loader.has_color { Some(colors) } else { None };

    let mut cloud = PointCloud3::new(points);
    cloud.set_point_normals(Some(normals))?;
    if c.is_some() {
        cloud.set_point_colors(c)?;
    }
    if uncertainty_model.is_some() {
        cloud.set_point_stdev(Some(uncertainties))?;
    }

    Ok(cloud)
}

/// These run the loader on `laser-sample.lptf3`, the real laser profile scan described with the
/// tests in `mesh.rs`.
#[cfg(test)]
mod tests {
    use super::*;
    use crate::io::DiffTanModel;
    use crate::tests::get_test_file_path;
    use std::path::PathBuf;

    fn scan_path() -> PathBuf {
        get_test_file_path("laser-sample.lptf3")
    }

    /// The geometry of the sensor which produced the fixture
    fn sensor() -> LaserProfileGeom {
        LaserProfileGeom::new(209.2, 79.8, 230.1)
    }

    /// The point in the sensor's frame at the moment it was measured: every point lies at its
    /// profile's y position, so in that profile's frame its y is zero
    fn in_profile(p: &Point3) -> Point3 {
        Point3::new(p.x, 0.0, p.z)
    }

    /// Load the fixture with and without `geom`, check that every constrained normal faces the
    /// sensor and that only the estimates facing away were changed, and return how many there were
    fn check_constrained(geom: &LaserProfileGeom) -> Result<usize> {
        let estimated = load_lptf3_comprehensive(&scan_path(), None, 16, None)?;
        let constrained = load_lptf3_comprehensive(&scan_path(), None, 16, Some((geom, None)))?;

        // The geometry alone drops nothing
        assert_eq!(constrained.points(), estimated.points());

        let (mut facing_away, mut changed) = (0, 0);
        let pairs = estimated
            .point_normals()
            .unwrap()
            .iter()
            .zip(constrained.point_normals().unwrap());
        for (p, (e, c)) in estimated.points().iter().zip(pairs) {
            let local = in_profile(p);
            assert!(
                geom.faces_sensor(&local, c),
                "{p:?}: {c:?} faces away from the sensor"
            );
            // Constraining never turns a normal around, it moves it at most to edge-on
            assert!(c.dot(e) > 0.0 || !geom.faces_sensor(&local, e));
            if geom.faces_sensor(&local, e) {
                // A normal which already faced the sensor is left exactly as estimated
                assert_eq!(c, e);
            } else {
                facing_away += 1;
                changed += (c != e) as usize;
            }
        }

        assert_eq!(changed, facing_away);
        Ok(facing_away)
    }

    #[test]
    fn with_the_sensor_geometry_every_normal_faces_the_sensor() -> Result<()> {
        // The fixture is a small region of the scan, and none of its estimates face away from
        // the real sensor, so this checks that they are all left alone
        assert_eq!(check_constrained(&sensor())?, 0);
        Ok(())
    }

    #[test]
    fn normals_facing_away_from_the_sensor_are_constrained() -> Result<()> {
        // A geometry the fixture was not scanned with, the detector low and to the -y side, which
        // many of its estimates face away from. Each point is constrained in its own profile's
        // frame, so this would also fail if the loader used the wrong frame.
        let skewed = LaserProfileGeom::new(209.2, -150.0, 20.0);
        let facing_away = check_constrained(&skewed)?;
        assert!(facing_away > 1000, "only {facing_away} estimates face away");
        Ok(())
    }

    #[test]
    fn the_occlusion_check_only_drops_points() -> Result<()> {
        let geom = sensor();
        let all = load_lptf3_comprehensive(&scan_path(), None, 16, Some((&geom, None)))?;
        let visible = load_lptf3_comprehensive(&scan_path(), None, 16, Some((&geom, Some(0.1))))?;

        assert!(visible.points().len() < all.points().len());
        // What it keeps is a subsequence of the same points, with the same normals
        let mut j = 0;
        for (p, n) in visible
            .points()
            .iter()
            .zip(visible.point_normals().unwrap())
        {
            while all.points()[j] != *p {
                j += 1;
            }
            assert_eq!(all.point_normals().unwrap()[j], *n);
        }
        Ok(())
    }

    #[test]
    fn the_uncertainty_model_is_optional() -> Result<()> {
        let model = DiffTanModel::new(230.0, 80.0, 0.00037716);
        let with = load_lptf3_comprehensive(&scan_path(), Some(&model), 16, None)?;
        let without = load_lptf3_comprehensive(&scan_path(), None, 16, None)?;

        assert_eq!(with.points(), without.points());
        assert_eq!(
            with.point_stdev().map(|s| s.len()),
            Some(with.points().len())
        );
        assert!(without.point_stdev().is_none());
        Ok(())
    }
}
