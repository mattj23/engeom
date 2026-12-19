//! This module has tools for simulating laser profile triangulation sensors, which work by emitting
//! a laser line into a scene and using a detector to measure the angle of the reflected laser line.
//! These are commonly used sensors in metrology because of the relatively high performance they
//! are capable of achieving at a disproportionately low cost compared to other technologies.
//!
//! Examples include the LMI Gocator 2D profile series, the Micro-Epsilon scanCONTROL series,
//! and the Keyence LJ series.

use crate::SurfacePoint3;
use crate::geom3::Ray3;
use crate::geom3::mesh::FaceSide;
use crate::na::Translation3;
use crate::sensors::SimulatedPointSensor;
use crate::{Iso3, Mesh3, Point3, PointCloud3, UnitVec3, Vector3};
use std::f64::consts::PI;

/// How far past edge-on (as the cosine of the angle between a normal and the direction to the
/// emitter or detector) a normal may be and still count as facing it, to absorb rounding.
pub const EDGE_ON_TOLERANCE: f64 = 1.0e-12;

/// The positions of a laser profile sensor's emitter and detector, in the sensor's frame: the
/// laser line runs along X, +Z points up towards the emitter, which sits at `(0, 0, emitter_z)`,
/// and the detector's optical center sits at `(0, detector_y, detector_z)`. These are the same
/// conventions as `LaserProfile`.
#[derive(Debug, Clone)]
pub struct LaserProfileGeom {
    pub emitter_z: f64,
    pub detector_y: f64,
    pub detector_z: f64,
}

impl LaserProfileGeom {
    pub fn new(emitter_z: f64, detector_y: f64, detector_z: f64) -> Self {
        Self {
            emitter_z,
            detector_y,
            detector_z,
        }
    }

    /// The position of the laser emitter in the sensor's frame.
    pub fn emitter(&self) -> Point3 {
        Point3::new(0.0, 0.0, self.emitter_z)
    }

    /// The position of the detector's optical center in the sensor's frame.
    pub fn detector(&self) -> Point3 {
        Point3::new(0.0, self.detector_y, self.detector_z)
    }

    /// Whether a surface with this normal at this point could have been measured: the sensor only
    /// measures a surface that the laser lights and the detector sees, so the surface must face
    /// both the emitter and the detector. A surface seen edge-on counts as facing, to within
    /// rounding (`EDGE_ON_TOLERANCE`), so every normal from `constrain_normal` passes.
    ///
    /// # Arguments
    ///
    /// * `point`: the measured point, in the sensor's frame at the moment it was measured
    /// * `normal`: the surface normal at the point
    pub fn faces_sensor(&self, point: &Point3, normal: &UnitVec3) -> bool {
        let (to_emitter, to_detector) = self.directions_from(point);
        normal.dot(&to_emitter) >= -EDGE_ON_TOLERANCE
            && normal.dot(&to_detector) >= -EDGE_ON_TOLERANCE
    }

    /// The unit directions from a point to the emitter and to the detector
    fn directions_from(&self, point: &Point3) -> (Vector3, Vector3) {
        (
            (self.emitter() - point).normalize(),
            (self.detector() - point).normalize(),
        )
    }

    /// The normal closest to `normal` (smallest angle between them) that faces both the emitter
    /// and the detector from `point`, as `faces_sensor` defines it. A normal which already faces
    /// both is returned unchanged; any other is moved onto the boundary of the directions the
    /// sensor could have measured, which means a surface seen edge-on by the emitter or the
    /// detector, or by both.
    ///
    /// Use it on a normal that was estimated from the measured points, where noise or smoothing
    /// can tip a surface seen at a grazing angle slightly past edge-on: the measurement itself
    /// rules out anything further.
    ///
    /// # Arguments
    ///
    /// * `point`: the measured point, in the sensor's frame at the moment it was measured
    /// * `normal`: the estimated surface normal at the point
    pub fn constrain_normal(&self, point: &Point3, normal: &UnitVec3) -> UnitVec3 {
        if self.faces_sensor(point, normal) {
            return *normal;
        }
        let (to_emitter, to_detector) = self.directions_from(point);
        let n = normal.into_inner();

        // The directions facing both form a wedge of the unit sphere between two great circles,
        // and the closest of them to a direction outside it lies either on one of the two
        // boundary circles (the direction projected onto that circle's plane), or on the line
        // where the two meet.
        let mut candidates = Vec::with_capacity(4);
        for (plane, other) in [(to_emitter, to_detector), (to_detector, to_emitter)] {
            let projected = n - plane * n.dot(&plane);
            if let Some(c) = projected.try_normalize(1.0e-12) {
                // Rounding leaves the projection a hair to either side of its plane, so the other
                // constraint is checked with a matching tolerance
                if c.dot(&other) >= -EDGE_ON_TOLERANCE {
                    candidates.push(c);
                }
            }
        }
        if let Some(edge) = to_emitter.cross(&to_detector).try_normalize(1.0e-12) {
            candidates.push(edge);
            candidates.push(-edge);
        }

        let best = candidates
            .into_iter()
            .max_by(|a, b| a.dot(&n).total_cmp(&b.dot(&n)))
            .expect("the emitter and the detector are not in line with the point");
        UnitVec3::new_normalize(best)
    }
}

/// Represents the geometry of a laser profile line sensor, which emits a laser line into a scene
/// and detects the reflection of that line to triangulate the distance to points on a surface.
#[derive(Debug, Clone)]
pub struct LaserProfile {
    pub emitter_z: f64,
    pub detector_y: f64,
    pub detector_z: f64,
    pub volume_width: f64,
    pub volume_z_min: f64,
    pub volume_z_max: f64,
    pub resolution: usize,
    pub angle_limit: Option<f64>,

    /// Which side of a target's faces the emitted laser may strike. Defaults to
    /// [`FaceSide::Front`]; see [`LaserProfile::with_face_side`] for when to change it.
    pub face_side: FaceSide,
}

impl LaserProfile {
    /// Create the base geometry of a laser profile line sensor, which emits a laser line into a
    /// scene and detects the reflection of that line to triangulate the distance to points on a
    /// surface.
    ///
    /// The general coordinate system is specified in X and Z. The center of the detection volume
    /// is at the origin, with the laser line ranging from the -X direction to the +X direction.
    /// The +Z direction points directly up towards the emitter.  The +Y direction is orthogonal to
    /// laser line and is typically the direction which the sensor will be panned.
    ///
    /// The geometry is specified with the following assumptions:
    ///   - The laser line is emitted from a point directly on the +Z axis, with no offset in
    ///     the X or Y direction.
    ///   - The detector is not offset in the X direction, and can be specified with a Y and
    ///     Z offset from the center of the detection volume.
    ///   - The detection volume is trapezoidal, and its flat top and bottom are specified by a
    ///     maximum and minimum Z value.
    ///   - The detection volume's with is specified at Z=0, and is symmetrical around X=0.
    ///
    /// # Arguments
    ///
    /// * `emitter_z`: The Z coordinate of the laser emitter. This is the height from the volume
    ///   center where the laser fans into a triangle.
    /// * `detector_y`: The Y coordinate of the detector's optical center. This is the out-of-plane
    ///   offset from the plane of the laser line.
    /// * `detector_z`: The Z coordinate of the detector's optical center. This is the height from
    ///   the volume center where the detector's optical center is located.
    /// * `volume_width`: The width of the detection volume at Z=0. The volume is assumed to be
    ///   symmetrical around the X axis, ranging from -volume_width/2 to +volume_width/2.
    /// * `volume_z_min`: The minimum Z value of the detection volume. This is the bottom of the
    ///   trapezoidal volume, the farthest distance from the emitter where the sensor will still
    ///   return points.
    /// * `volume_z_max`: The maximum Z value of the detection volume. This is the top of the
    ///   trapezoidal volume, the closest distance to the emitter where the sensor will still
    ///   return points.
    /// * `resolution`: The number of rays to cast across the laser line. This is the number of
    ///   points that will be returned in the point cloud.
    /// * `angle_limit`: An optional angle limit in radians. If specified, the sensor will only
    ///   return a point if the angle between the surface normal at the point and the detector is
    ///   less than this limit.
    ///
    /// The emitted laser strikes the front of a target's faces only. Use
    /// [`LaserProfile::with_face_side`] on a target whose winding does not face the sensor.
    ///
    /// returns: Result<LaserProfileSensor, Box<dyn Error, Global>>
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        emitter_z: f64,
        detector_y: f64,
        detector_z: f64,
        volume_width: f64,
        volume_z_min: f64,
        volume_z_max: f64,
        resolution: usize,
        angle_limit: Option<f64>,
    ) -> Self {
        Self {
            emitter_z,
            detector_y,
            detector_z,
            volume_width,
            volume_z_min,
            volume_z_max,
            resolution,
            angle_limit,
            face_side: FaceSide::Front,
        }
    }

    /// Set which side of a target's faces the emitted laser may strike, returning the modified
    /// sensor.
    ///
    /// The default is [`FaceSide::Front`], which is what an opaque part wants: where the laser
    /// would reach the inside of a wall, it carries on to the surface behind instead of reporting
    /// the wall as though it had been measured from the outside. The reported normal always
    /// opposes the emitted ray, so without this the sensor cannot tell the two apart and a point
    /// measured through a wall looks like any other.
    ///
    /// [`FaceSide::Either`] is the behavior before this option existed, and is what a target that
    /// is a single open sheet wants: a sheet is physically visible from both sides, and its
    /// winding is often arbitrary. [`FaceSide::Back`] is there for a target known to be wound
    /// inside out.
    ///
    /// Only the emitted laser is affected. An obstruction, and the target's own occlusion of the
    /// path back to the detector, are read from either side whatever this is set to, because
    /// something in the way blocks the light however it is wound.
    ///
    /// # Arguments
    ///
    /// * `face_side`: which side of a face the emitted laser may strike
    pub fn with_face_side(mut self, face_side: FaceSide) -> Self {
        self.face_side = face_side;
        self
    }

    // /// Load a point cloud from a file in the LPTF3 format using this sensor's geometry. This
    // /// allows for some extra information to be calculated, such as the geometric uncertainty of
    // /// the points, the general direction of normal vectors, and a brightness correction value
    // /// based on reflection from the emitter to the detector.
    // ///
    // /// # Arguments
    // ///
    // /// * `file_path`: the path to the `.lptf3` file to load
    // /// * `take_every`: an optional parameter which specifies which rows to keep from the file,
    // ///   allowing fast, grid-like downsampling of the point cloud. Every `take_every`-th row is
    // ///   kept, and the columns are downsampled to roughly match the spacing of the skipped rows.
    // /// * `normal_neighborhood`: Optional parameter which specifies the neighborhood radius to use
    // ///   when estimating the point cloud normals. If `None`, the normals will not be estimated.
    // ///
    // /// returns: Result<(PointCloud, PointExtras), Box<dyn Error, Global>>
    // pub fn load_lptf3(
    //     &self,
    //     file_path: &Path,
    //     take_every: Option<u32>,
    //     normal_neighborhood: Option<f64>,
    // ) -> Result<(PointCloud, Vec<f64>, PointExtras)> {
    // let mut loader = Lptf3Loader::new(file_path, take_every, false)?;
    // let mut points = Vec::new();
    // let mut colors = Vec::new();
    //
    // // The vector from each point to the detector when the point was sampled
    // let mut to_detector = Vec::new();
    // // let mut to_emitter = Vec::new();
    //
    // // The relative positions of the detector and the emitter for each frame at the moment the
    // // frame was sampled.
    // let detector = Point3::new(0.0, self.detector_y, self.detector_z);
    // let emitter = Point3::new(0.0, 0.0, self.emitter_z);
    //
    // while let Some(full) = loader.get_next_frame_points()? {
    //     for i in full.to_take.iter() {
    //         points.push(full.points[*i].at_y(full.y_pos));
    //
    //         if let Some(color) = full.points[*i].color {
    //             colors.push([color; 3]);
    //         }
    //
    //         if normal_neighborhood.is_some() {
    //             let v = detector - full.points[*i].at_zero();
    //             to_detector.push(v);
    //         }
    //     }
    // }
    //
    // // Do the normal estimation if requested
    // let normal_estimates = if let Some(radius) = normal_neighborhood {
    //     let tree = KdTree3::new(&points);
    //     let estimates = estimate_by_neighborhood(&points, &to_detector, &tree, radius);
    //     Some(estimates)
    // } else {
    //     None
    // };
    //
    // let rgb = if colors.is_empty() {
    //     None
    // } else {
    //     Some(colors)
    // };
    //
    // let (normals, certainties) = if let Some(estimates) = normal_estimates {
    //     (Some(estimates.normals), estimates.confidence)
    // } else {
    //     (None, Vec::new())
    // };
    //
    // Ok((
    //     PointCloud::try_new(points, normals, rgb)?,
    //     certainties,
    //     PointExtras::empty(),
    // ))
    //     todo!()
    // }
}

// pub struct PointExtras {
//     pub stdev: Vec<f64>,
//     pub brightness: Vec<f64>,
// }
//
// impl PointExtras {
//     pub fn new(stdev: Vec<f64>, brightness: Vec<f64>) -> Self {
//         Self { stdev, brightness }
//     }
//
//     pub fn empty() -> Self {
//         Self {
//             stdev: Vec::new(),
//             brightness: Vec::new(),
//         }
//     }
// }
//
/// How far along `ray` an obstruction stands, or `f64::MAX` when nothing does.
///
/// An obstruction is read from either side. Something in the way blocks the light whichever way its
/// faces are wound, and an obstruction mesh is a stand-in for whatever is physically there rather
/// than a surface being measured, so its winding carries no claim about which side the sensor is
/// on.
fn obstruction_limit(obstruction: Option<&Mesh3>, ray: &Ray3, iso: &Iso3) -> f64 {
    obstruction
        .map(|ob| {
            ob.cast_ray_t(ray, f64::MAX, FaceSide::Either, Some(iso))
                .unwrap_or(f64::MAX)
        })
        .unwrap_or(f64::MAX)
}

impl SimulatedPointSensor for LaserProfile {
    fn get_points(
        &self,
        target: &Mesh3,
        obstruction: Option<&Mesh3>,
        iso: &Iso3,
    ) -> (PointCloud3, Option<Vec<f64>>) {
        let limit = self.angle_limit.unwrap_or(PI / 2.0);

        let mut points = Vec::new();
        let mut normals = Vec::new();
        let emitter = Point3::new(0.0, 0.0, self.emitter_z);
        let detector = Point3::new(0.0, self.detector_y, self.detector_z);
        let spacing = self.volume_width / (self.resolution - 1) as f64;

        for i in 0..self.resolution {
            let focus = Point3::new(i as f64 * spacing - self.volume_width / 2.0, 0.0, 0.0);
            let surf_point = SurfacePoint3::new_normalize(emitter, focus - emitter);
            let ray = Ray3::from(&surf_point);

            // Calculate the min and max T values for the ray which correspond with the volume's
            // min and max Z values.
            let (min_t, max_t) = min_max_t(&ray, self.volume_z_min, self.volume_z_max);

            // Check if the emitted ray intersects with an obstruction. If it does, the ob_limit
            // will be less than the f64::MAX value
            let ob_limit = obstruction_limit(obstruction, &ray, iso);

            // The range limit is a way of accounting for both
            let range_limit = ob_limit.min(max_t);

            // Check if the emitted ray intersects with the target before the obstruction
            if let Some(hit) = target.cast_ray(&ray, range_limit, self.face_side, Some(iso)) {
                // Check that we're at least at the minimum range
                if hit.t < min_t {
                    continue;
                }

                // Check the normal to the emitted ray. The hit's normal opposes the ray, so
                // negating it gives the direction the ray was travelling into the surface.
                let n = -hit.normal.into_inner();
                if ray.dir.angle(&n) > limit {
                    continue;
                }

                // Create the witness ray
                let impact: Point3 = ray.point_at(hit.t);
                let witness = Ray3::new(emitter, impact - detector);

                // Check if the witness ray intersects with the obstruction
                let ob_limit = obstruction_limit(obstruction, &witness, iso);
                if ob_limit < 1.0 - 1e-4 {
                    continue;
                }

                // Check if the witness ray intersects with the target before expected. The
                // target occludes its own line of sight from either side: an overhang between the
                // measured point and the detector blocks the reflection whichever way it faces.
                if target
                    .cast_ray_t(&witness, 1.0 - 1e-4, FaceSide::Either, Some(iso))
                    .is_some()
                {
                    continue;
                }

                points.push(impact);
                normals.push(hit.normal);
            }
        }

        // This should be safe because we assembled the points and normals together
        let mut cloud = PointCloud3::new(points);
        cloud
            .set_point_normals(Some(normals))
            .expect("normals were built one per point");

        (cloud, None)
    }
}

/// Calculate the minimum and maximum time of flight values for a ray that intersects with the
/// volume min and max Z values.  Because the ray will be originating from the +Z direction and
/// pointing in -Z, the minimum time of flight will correspond with the volume's maximum Z value
/// and the maximum time of flight will correspond with the volume's minimum Z value.
///
/// # Arguments
///
/// * `ray`: The ray to calculate the time of flight limits for. MUST BE NORMALIZED.
/// * `volume_z_min`: The minimum Z value of the volume. This is the bottom of the trapezoidal
///   volume, farthest from the emitter.
/// * `volume_z_max`: The maximum Z value of the volume. This is the top of the trapezoidal
///   volume, closest to the emitter.
///
/// returns: (f64, f64)
fn min_max_t(ray: &Ray3, volume_z_min: f64, volume_z_max: f64) -> (f64, f64) {
    let to_max = ray.origin.z - volume_z_max;
    let to_min = ray.origin.z - volume_z_min;
    let scale = 1.0 / -ray.dir.z;

    (scale * to_max, scale * to_min)
}

#[derive(Debug, Clone)]
pub struct PanningLaserProfile {
    laser_line: LaserProfile,
    y_step: f64,
    steps: usize,
}

impl PanningLaserProfile {
    pub fn new(laser_line: LaserProfile, y_step: f64, steps: usize) -> Self {
        Self {
            laser_line,
            y_step,
            steps,
        }
    }
}

impl SimulatedPointSensor for PanningLaserProfile {
    fn get_points(
        &self,
        target: &Mesh3,
        obstruction: Option<&Mesh3>,
        iso: &Iso3,
    ) -> (PointCloud3, Option<Vec<f64>>) {
        let pan_vector = Vector3::new(0.0, self.y_step, 0.0);
        let mut points = Vec::new();
        let mut normals = Vec::new();

        for i in 0..self.steps {
            let shift = Translation3::from(-pan_vector * i as f64);
            let inv = shift.inverse();
            let t = shift * iso;
            let (cloud, _) = self.laser_line.get_points(target, obstruction, &t);
            points.extend(cloud.points().iter().map(|p| inv * p));
            normals.extend(
                cloud
                    .point_normals()
                    .expect("the laser line always attaches normals"),
            );
        }

        let mut cloud = PointCloud3::new(points);
        cloud
            .set_point_normals(Some(normals))
            .expect("normals were built one per point");

        (cloud, None)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use approx::assert_relative_eq;

    fn geom() -> LaserProfileGeom {
        LaserProfileGeom::new(200.0, 80.0, 230.0)
    }

    fn profile() -> LaserProfile {
        LaserProfile::new(200.0, 80.0, 230.0, 40.0, -20.0, 20.0, 11, None)
    }

    /// A square in the z = 0 plane spanning [-size, size], wound so its normal points toward +z
    /// when `facing_up` and toward -z otherwise.
    fn plate(size: f64, facing_up: bool) -> Mesh3 {
        let points = vec![
            Point3::new(-size, -size, 0.0),
            Point3::new(size, -size, 0.0),
            Point3::new(size, size, 0.0),
            Point3::new(-size, size, 0.0),
        ];
        let faces = if facing_up {
            vec![[0, 1, 2], [0, 2, 3]]
        } else {
            vec![[0, 2, 1], [0, 3, 2]]
        };
        Mesh3::new(points, faces, false)
    }

    /// The sensor measures a surface facing it, and by default does not measure one wound away
    /// from it.
    ///
    /// This is what the face side is for. The hit's normal always opposes the emitted ray, so a
    /// surface measured through its back comes back with a normal pointing at the sensor exactly
    /// like one measured properly: nothing downstream can tell the two apart, which is why the
    /// cast has to refuse it rather than the caller filtering it.
    #[test]
    fn a_plate_wound_away_from_the_sensor_is_not_measured_by_default() {
        let sensor = profile();
        assert_eq!(sensor.face_side, FaceSide::Front);
        let iso = Iso3::identity();

        let (facing, _) = sensor.get_points(&plate(50.0, true), None, &iso);
        assert_eq!(facing.points().len(), 11);
        for n in facing.point_normals().expect("normals come with the cloud") {
            assert_relative_eq!(n.into_inner(), Vector3::z(), epsilon = 1e-9);
        }

        // Wound away, the same plate is invisible to the default sensor.
        let (away, _) = sensor.get_points(&plate(50.0, false), None, &iso);
        assert_eq!(away.points().len(), 0);

        // Told to read either side, it measures the plate through its back and reports a normal
        // pointing up at the sensor, which is the surface the face does not have.
        let both_sides = profile().with_face_side(FaceSide::Either);
        let (through, _) = both_sides.get_points(&plate(50.0, false), None, &iso);
        assert_eq!(through.points().len(), 11);
        for n in through
            .point_normals()
            .expect("normals come with the cloud")
        {
            assert_relative_eq!(n.into_inner(), Vector3::z(), epsilon = 1e-9);
        }
    }

    /// An obstruction blocks the laser whichever way it is wound, since it stands for whatever is
    /// physically in the way rather than for a surface being measured.
    #[test]
    fn an_obstruction_blocks_from_either_side() {
        let sensor = profile();
        let iso = Iso3::identity();
        let target = plate(50.0, true);

        for facing_up in [true, false] {
            let mut blocker = plate(50.0, facing_up);
            blocker.transform_in_place(&Iso3::translation(0.0, 0.0, 10.0));
            let (blocked, _) = sensor.get_points(&target, Some(&blocker), &iso);
            assert_eq!(
                blocked.points().len(),
                0,
                "a blocker wound {} did not block",
                if facing_up { "up" } else { "down" }
            );
        }
    }

    /// Directions spread evenly over the unit sphere (a Fibonacci lattice)
    fn sphere(count: usize) -> Vec<UnitVec3> {
        let golden = PI * (3.0 - 5.0_f64.sqrt());
        (0..count)
            .map(|i| {
                let z = 1.0 - 2.0 * (i as f64 + 0.5) / count as f64;
                let r = (1.0 - z * z).sqrt();
                let a = golden * i as f64;
                UnitVec3::new_normalize(Vector3::new(r * a.cos(), r * a.sin(), z))
            })
            .collect()
    }

    /// The constrained normal faces the sensor (to rounding), and no direction which faces the
    /// sensor is closer to the original
    fn assert_closest_facing(g: &LaserProfileGeom, p: &Point3, n: &UnitVec3, lattice: &[UnitVec3]) {
        let c = g.constrain_normal(p, n);
        assert!(g.faces_sensor(p, &c), "{c:?} does not face the sensor");
        assert_relative_eq!(c.norm(), 1.0, epsilon = 1e-12);

        let best_on_lattice = lattice
            .iter()
            .filter(|d| g.faces_sensor(p, d))
            .map(|d| d.dot(n))
            .fold(f64::MIN, f64::max);
        assert!(
            c.dot(n) >= best_on_lattice - 1e-12,
            "{n:?} -> {c:?} ({}), but a facing direction is closer ({best_on_lattice})",
            c.dot(n)
        );
    }

    #[test]
    fn a_normal_facing_the_sensor_is_unchanged() {
        let g = geom();
        let p = Point3::new(10.0, 0.0, -5.0);
        let n = UnitVec3::new_normalize(Vector3::new(0.2, 0.1, 1.0));
        assert!(g.faces_sensor(&p, &n));
        assert_eq!(g.constrain_normal(&p, &n), n);
    }

    #[test]
    fn a_normal_tipped_away_from_the_detector_is_brought_onto_its_edge_on_boundary() {
        // A steep wall facing -y, tipped just past the detector's line of sight. It still faces
        // the emitter, so only the detector's constraint moves it, and it ends up exactly
        // perpendicular to the direction to the detector.
        let g = geom();
        let p = Point3::new(0.0, 0.0, 0.0);
        let n = UnitVec3::new_normalize(Vector3::new(0.0, -0.95, 0.28));
        assert!(!g.faces_sensor(&p, &n));

        let c = g.constrain_normal(&p, &n);
        let to_d = (g.detector() - p).normalize();
        assert_relative_eq!(c.dot(&to_d), 0.0, epsilon = 1e-12);
        assert_relative_eq!(c.x, 0.0, epsilon = 1e-12);
        // It moves by exactly as far as it was past edge-on, here about 2.7 degrees
        let past = (-n.dot(&to_d)).asin();
        assert_relative_eq!(c.angle(&n), past, epsilon = 1e-9);
        assert!(past < 3.0_f64.to_radians());
    }

    #[test]
    fn a_normal_facing_away_from_both_ends_up_on_both_boundaries() {
        // Straight down, away from everything: the closest direction facing both is edge-on to
        // both, along the line where the two boundaries meet.
        let g = geom();
        let p = Point3::new(5.0, 0.0, 0.0);
        let n = UnitVec3::new_normalize(Vector3::new(0.0, 0.0, -1.0));
        let c = g.constrain_normal(&p, &n);
        assert_relative_eq!(c.dot(&(g.emitter() - p).normalize()), 0.0, epsilon = 1e-12);
        assert_relative_eq!(c.dot(&(g.detector() - p).normalize()), 0.0, epsilon = 1e-12);
    }

    #[test]
    fn the_constrained_normal_is_the_closest_facing_direction() {
        let g = geom();
        let lattice = sphere(200_000);
        let points = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(40.0, 0.0, -20.0),
            Point3::new(-60.0, 0.0, 15.0),
        ];
        for p in points.iter() {
            for n in sphere(500).iter() {
                assert_closest_facing(&g, p, n, &lattice);
            }
        }
    }

    #[test]
    fn time_of_flight_limits() {
        let z_min = -5.0;
        let z_max = 10.0;
        let emitter = Point3::new(0.0, 0.0, 20.0);
        let focus = Point3::new(13.0, 0.0, 0.0);
        let surf_point = SurfacePoint3::new_normalize(emitter, focus - emitter);
        let ray = Ray3::from(&surf_point);

        let (min_t, max_t) = min_max_t(&ray, z_min, z_max);

        assert_relative_eq!(z_max, surf_point.at_distance(min_t).z, epsilon = 1e-8);
        assert_relative_eq!(z_min, surf_point.at_distance(max_t).z, epsilon = 1e-8);
    }
}
