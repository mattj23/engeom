use crate::common::face_side_from_str;
use crate::geom3::Iso3;
use crate::mesh::Mesh3;
use crate::point_cloud::PointCloud3;
use engeom::sensors::SimulatedPointSensor;
use pyo3::{PyResult, pyclass, pymethods};

#[pyclass(from_py_object, module = "engeom.sensors")]
#[derive(Clone)]
pub struct LaserProfile {
    pub inner: engeom::sensors::LaserProfile,
}

impl LaserProfile {
    pub fn get_inner(&self) -> &engeom::sensors::LaserProfile {
        &self.inner
    }

    pub fn from_inner(inner: engeom::sensors::LaserProfile) -> Self {
        Self { inner }
    }
}

#[allow(clippy::too_many_arguments)]
#[pymethods]
impl LaserProfile {
    #[new]
    #[pyo3(signature = (emitter_z, detector_y, detector_z, volume_width, volume_z_min, volume_z_max, resolution, angle_limit = None, face_side = "front"))]
    #[allow(clippy::too_many_arguments)]
    fn new(
        emitter_z: f64,
        detector_y: f64,
        detector_z: f64,
        volume_width: f64,
        volume_z_min: f64,
        volume_z_max: f64,
        resolution: usize,
        angle_limit: Option<f64>,
        face_side: &str,
    ) -> PyResult<Self> {
        let inner = engeom::sensors::LaserProfile::new(
            emitter_z,
            detector_y,
            detector_z,
            volume_width,
            volume_z_min,
            volume_z_max,
            resolution,
            angle_limit,
        )
        .with_face_side(face_side_from_str(face_side)?);

        Ok(Self { inner })
    }

    fn get_points(
        &self,
        target: &Mesh3,
        obstruction: Option<&Mesh3>,
        iso: &Iso3,
    ) -> PyResult<PointCloud3> {
        let (cloud, _) = self.inner.get_points(
            target.get_inner(),
            obstruction.map(|o| o.get_inner()),
            iso.get_inner(),
        );
        Ok(PointCloud3::from_inner(cloud))
    }

    // #[pyo3(signature=(path, take_every=None, normal_neighborhood=None))]
    // fn load_lptf3<'py>(
    //     &self,
    //     py: Python<'py>,
    //     path: PathBuf,
    //     take_every: Option<u32>,
    //     normal_neighborhood: Option<f64>,
    // ) -> PyResult<(PointCloud, Bound<'py, PyArray1<f64>>)> {
    //     let (cloud, certainties, _) = self
    //         .inner
    //         .load_lptf3(&path, take_every, normal_neighborhood)
    //         .map_err(|e| pyo3::exceptions::PyIOError::new_err(e.to_string()))?;
    //
    //     let mut c = Array1::zeros(certainties.len());
    //     for (i, &certainty) in certainties.iter().enumerate() {
    //         c[i] = certainty;
    //     }
    //
    //     Ok((PointCloud::from_inner(cloud), c.into_pyarray(py)))
    // }
}

#[pyclass(from_py_object, module = "engeom.sensors")]
#[derive(Clone)]
pub struct PanningLaserProfile {
    pub inner: engeom::sensors::PanningLaserProfile,
}

impl PanningLaserProfile {
    pub fn get_inner(&self) -> &engeom::sensors::PanningLaserProfile {
        &self.inner
    }

    pub fn from_inner(inner: engeom::sensors::PanningLaserProfile) -> Self {
        Self { inner }
    }
}

#[pymethods]
impl PanningLaserProfile {
    #[new]
    fn new(laser_line: LaserProfile, y_step: f64, steps: usize) -> PyResult<Self> {
        let inner = engeom::sensors::PanningLaserProfile::new(
            laser_line.get_inner().clone(),
            y_step,
            steps,
        );

        Ok(Self { inner })
    }

    fn get_points(
        &self,
        target: &Mesh3,
        obstruction: Option<&Mesh3>,
        iso: &Iso3,
    ) -> PyResult<PointCloud3> {
        let (cloud, _) = self.inner.get_points(
            target.get_inner(),
            obstruction.map(|o| o.get_inner()),
            iso.get_inner(),
        );
        Ok(PointCloud3::from_inner(cloud))
    }
}
