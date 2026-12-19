//! Distance queries and measurements on meshes

use super::{FaceSide, Mesh3, MeshRayHit, MeshSurfPoint};
use crate::common::barycentric::barycentric_point;
use crate::common::points::{dist, finite_query_point};
use crate::common::{FromParry, SplitResult, ToParry};
use crate::common::{IndexMask, PCoords};
use crate::geom3::Ray3;
use crate::{Iso3, Plane3, Point3, Result, SurfacePoint3, UnitVec3};
use parry3d_f64::partitioning::BvhNode;
use parry3d_f64::query::{
    PointProjection, PointQuery, PointQueryWithLocation, RayCast, RayCullingMode,
};
use parry3d_f64::shape::{FeatureId, TrianglePointLocation};
use rayon::prelude::*;
use std::f64::consts::PI;

/// The culling a one-sided cast needs, or `None` when both sides may be struck and the plain
/// traversal will do.
fn culling_of(side: FaceSide) -> Option<RayCullingMode> {
    match side {
        FaceSide::Either => None,
        FaceSide::Front => Some(RayCullingMode::IgnoreBackfaces),
        FaceSide::Back => Some(RayCullingMode::IgnoreFrontfaces),
    }
}

impl Mesh3 {
    /// This is an extremely simple closest distance query that returns only the scalar distance
    /// from the mesh to the point. It does not return any information about the face or which
    /// side of the corresponding face normal the point is on.  It will always return a single
    /// zero or positive value, which is the distance from the point to its closest projection on
    /// the mesh.
    ///
    /// # Arguments
    ///
    /// * `point`: the test point to seek the closest distance to
    ///
    /// returns: f64
    pub fn distance_closest_to(&self, point: &impl PCoords<3>) -> f64 {
        let point = finite_query_point(point);
        let result = self
            .shape
            .project_local_point_and_get_location(point.to_parry(), self.is_solid);
        let (projection, _) = result;
        dist(&point, &Point3::from_parry(projection.point))
    }

    /// Get the point and normal of a position on the mesh given a face ID and the barycentric
    /// coordinates of interest within the face.
    ///
    /// If the face ID is invalid or the normal is invalid, an error is returned.
    ///
    /// # Arguments
    ///
    /// * `face_id`: The ID of the face to query.
    /// * `bc`: An array of barycentric coordinates [u, v, w] where u + v + w = 1.0.
    ///
    /// returns: Result<SurfacePoint<3>, Box<dyn Error, Global>>
    pub fn at_barycentric(&self, face_id: u32, bc: [f64; 3]) -> Result<MeshSurfPoint> {
        if face_id >= self.faces().len() as u32 {
            return Err("Invalid face ID".into());
        }

        let face = self.shape.triangle(face_id);
        let at = barycentric_point(
            &Point3::from_parry(face.a),
            &Point3::from_parry(face.b),
            &Point3::from_parry(face.c),
            bc,
        );
        let normal = UnitVec3::from_parry(face.normal().ok_or("No face normal found")?);
        let sp = SurfacePoint3::new(at, normal);
        Ok(MeshSurfPoint {
            face_index: face_id,
            bc,
            sp,
        })
    }

    /// Find the index of the face that is closest to the given point in local coordinates.
    ///
    /// # Arguments
    ///
    /// * `point`: the test point to seek the closest face to
    ///
    /// returns: u32
    pub fn face_closest_to(&self, point: &impl PCoords<3>) -> u32 {
        let point = finite_query_point(point);
        let result = self
            .shape
            .project_local_point_and_get_location(point.to_parry(), self.is_solid);
        let (_, (tri_id, _)) = result;
        tri_id
    }

    /// Find the closest point on the mesh surface to the specified test point. This method will
    /// return a descriptor which includes the face index, barycentric coordinates, and a
    /// point/normal combination.
    ///
    /// Faces with no normal (zero area, or too thin for their normal to be computed) are skipped,
    /// since there is no surface direction to report at them. Such a face has no surface of its
    /// own: its closest point lies on an edge or vertex, so where a neighboring face shares that
    /// edge or vertex the result is the same point, reported on the neighbor. The skip costs
    /// nothing unless the closest face is one of these, and then one more search of the same kind.
    ///
    /// # Arguments
    ///
    /// * `point`: the test point to seek the closest surface point to
    ///
    /// returns: MeshSurfPoint
    ///
    /// # Panics
    ///
    /// If no face of the mesh has a normal, there is no surface point to return.
    pub fn surface_closest_to(&self, point: &impl PCoords<3>) -> MeshSurfPoint {
        let point = finite_query_point(point);
        self.project_onto_face_with_normal(&point, f64::MAX)
            .expect("surface_closest_to: no face of the mesh has a normal")
    }

    /// Project a point onto the closest face which has a normal, within `max_dist`.
    ///
    /// The ordinary query runs first. Only if the face it finds has no normal does a second search
    /// of the bounding volume tree run, which rejects such faces as it goes, so it still finds the
    /// closest qualifying face rather than searching outward from the first answer.
    ///
    /// This is the one place the three surface projections share, so all three agree on what a
    /// projection is and on which faces are eligible to receive one.
    fn project_onto_face_with_normal(
        &self,
        point: &Point3,
        max_dist: f64,
    ) -> Option<MeshSurfPoint> {
        let (projection, (tri_id, location)) = self
            .shape
            .project_local_point_and_get_location_with_max_dist(
                point.to_parry(),
                self.is_solid,
                max_dist,
            )?;
        if let Some(normal) = self.shape.triangle(tri_id).normal() {
            return Some(surf_point_of(
                projection,
                tri_id,
                location,
                UnitVec3::from_parry(normal),
            ));
        }

        let (tri_id, (_, (projection, location, normal))) = self.shape.bvh().find_best(
            max_dist,
            |node: &BvhNode, _| node.aabb().distance_to_local_point(point.to_parry(), true),
            |id, _| {
                let triangle = self.shape.triangle(id);
                let normal = UnitVec3::from_parry(triangle.normal()?);
                let (projection, location) =
                    triangle.project_local_point_and_get_location(point.to_parry(), self.is_solid);
                let cost = dist(point, &Point3::from_parry(projection.point));
                Some((cost, (projection, location, normal)))
            },
        )?;
        Some(surf_point_of(projection, tri_id, location, normal))
    }

    /// Find the closest point on the mesh surface to the specified point.
    ///
    /// This returns only the projected position, not the face index, barycentric
    /// coordinates, or surface normal. If the point projects onto an edge or vertex,
    /// the returned position is the nearest point on the mesh surface at that location.
    ///
    /// # Arguments
    ///
    /// * `point` - The test point to project onto the mesh.
    ///
    /// # Returns
    ///
    /// The closest point on the mesh surface to `point`.
    pub fn point_closest_to(&self, point: &impl PCoords<3>) -> Point3 {
        let query = finite_query_point(point);
        let (result, _) = self
            .shape
            .project_local_point_and_get_location(query.to_parry(), self.is_solid);
        Point3::from_parry(result.point)
    }

    /// Find the closest point on the mesh surface to the specified point, if the surface comes
    /// within `max_dist` of it.
    ///
    /// This is `surface_closest_to` with a search bound: a point further than `max_dist` from the
    /// mesh gets `None` rather than an answer. Unlike `surface_closest_facing` no angle test is
    /// applied, so a point beyond the boundary of an open mesh that projects onto an edge or a
    /// vertex is still returned.
    ///
    /// As in `surface_closest_to`, faces with no normal are skipped: the projection is onto the
    /// closest face that has one, so a degenerate face near the point does not take the answer.
    ///
    /// # Arguments
    ///
    /// * `point`: the test point to project onto the mesh
    /// * `max_dist`: the maximum search distance from the test point to find a projection
    ///
    /// returns: `Option<MeshSurfPoint>`
    pub fn surface_closest_within(
        &self,
        point: &impl PCoords<3>,
        max_dist: f64,
    ) -> Option<MeshSurfPoint> {
        let point = Point3::from(point.coords());
        self.project_onto_face_with_normal(&point, max_dist)
    }

    /// Find the closest point on the mesh surface to the specified point *if and only if* the
    /// surface comes within `max_dist` of it and the face it lands on faces the point, meaning
    /// that the angle between the face normal and the +/- vector from the face to the point is
    /// less than `max_angle`.
    ///
    /// When a test point projects onto to the face of a triangle, the vector from the triangle
    /// point to the test point will be parallel to the triangle normal, by definition.  The angle
    /// tolerance will come into effect when the test point projects to an edge or vertex.  This
    /// will happen occasionally when the test point is near an edge with two triangles that reflex
    /// away from the point, and it will happen when the test point is beyond the edge of the mesh.
    ///
    /// A point lying on the surface itself always passes the angle test. Its offset from the
    /// projection is rounding noise with an arbitrary direction, so the angle is meaningless there.
    ///
    /// As in `surface_closest_to`, faces with no normal are skipped: the projection is onto the
    /// closest face that has one, so a degenerate face near the point does not cause it to be
    /// rejected.
    ///
    /// # Arguments
    ///
    /// * `point`: the test point to project onto the mesh
    /// * `max_dist`: the maximum search distance from the test point to find a projection
    /// * `max_angle`: the max allowable angle deviation between the mesh normal at the projection
    ///   and the vector from the projection to the test point
    /// * `transform`: an optional transform to apply to the test point before projecting it onto
    ///   the mesh
    ///
    /// returns: `Option<MeshSurfPoint>`
    pub fn surface_closest_facing(
        &self,
        point: &impl PCoords<3>,
        max_dist: f64,
        max_angle: f64,
        transform: Option<&Iso3>,
    ) -> Option<MeshSurfPoint> {
        let point = Point3::from(point.coords());
        let point = if let Some(transform) = transform {
            transform * point
        } else {
            point
        };

        let mp = self.project_onto_face_with_normal(&point, max_dist)?;
        let local = point - mp.sp.point;
        // At rounding level the offset has no meaningful direction, so the angle test is
        // skipped rather than allowed to reject a point which is on the surface.
        let on_surface = local.norm() <= 1.0e-12 * point.coords.norm().max(1.0);
        let angle = mp.sp.normal.angle(&local).abs();
        if on_surface || angle < max_angle || angle > PI - max_angle {
            Some(mp)
        } else {
            None
        }
    }

    /// Find which of the given points project onto the mesh within the given distance and angle
    /// tolerances.
    ///
    /// The returned mask is indexed by **the given `points` slice**, not by the mesh's own points
    /// or faces, and so has the same length as `points`.
    ///
    /// # Arguments
    ///
    /// * `points`: the points to test
    /// * `max_dist`: the furthest a point may be from the mesh and still be kept
    /// * `max_angle`: the largest angle allowed between the point's direction of approach and the
    ///   surface normal at its projection
    /// * `transform`: an optional transform applied to each point before it is projected
    ///
    /// The points are tested in parallel.
    ///
    /// returns: `IndexMask` over `points`, set where the point is within tolerance of the mesh
    pub fn find_points_in_tol(
        &self,
        points: &[Point3],
        max_dist: f64,
        max_angle: f64,
        transform: Option<&Iso3>,
    ) -> IndexMask {
        let keep: Vec<bool> = points
            .par_iter()
            .map(|p| {
                self.surface_closest_facing(p, max_dist, max_angle, transform)
                    .is_some()
            })
            .collect();

        let mut result = IndexMask::new(points.len(), false);
        for (i, _) in keep.iter().enumerate().filter(|(_, k)| **k) {
            result.set(i, true);
        }
        result
    }

    /// Cast a ray against the mesh and report what the first surface it strikes is, or `None` if
    /// it strikes nothing within `max_t`.
    ///
    /// `side` chooses which side of a face may be struck, and the hit says which side was reached.
    /// The reported face index is always a valid index into `faces()`. The cast ignores
    /// `is_solid`, so a ray starting inside a solid mesh reports the wall it reaches rather than
    /// zero.
    ///
    /// The ray's direction need not be a unit vector. It sets the units of `max_t` and of the
    /// hit's `t`, which is useful when the interesting question is whether anything lies between
    /// two points: cast from the first with the difference as the direction and ask whether
    /// anything was struck before `t = 1`.
    ///
    /// # Arguments
    ///
    /// * `ray`: the ray to cast
    /// * `max_t`: the largest parameter along the ray to consider
    /// * `side`: which side of a face the ray may strike; see [`FaceSide`]
    /// * `transform`: the transform placing this mesh in the ray's coordinates, or `None` if the
    ///   two are already in the same frame
    ///
    /// returns: `Option<MeshRayHit>`
    pub fn cast_ray(
        &self,
        ray: &Ray3,
        max_t: f64,
        side: FaceSide,
        transform: Option<&Iso3>,
    ) -> Option<MeshRayHit> {
        let hit = match (culling_of(side), transform) {
            (None, Some(iso)) => {
                self.shape
                    .cast_ray_and_get_normal(&iso.to_parry(), &ray.to_parry(), max_t, false)
            }
            (None, None) => self
                .shape
                .cast_local_ray_and_get_normal(&ray.to_parry(), max_t, false),
            (Some(culling), Some(iso)) => {
                self.shape
                    .cast_ray_with_culling(&iso.to_parry(), &ray.to_parry(), max_t, culling)
            }
            (Some(culling), None) => {
                self.shape
                    .cast_local_ray_with_culling(&ray.to_parry(), max_t, culling)
            }
        }?;

        // The sub-shape of a trimesh is the triangle that was struck, from either side, and the
        // feature is which of that triangle's two faces was reached.
        Some(MeshRayHit {
            t: hit.time_of_impact,
            face_index: hit.subshape,
            backface: hit.feature == FeatureId::Face(1),
            normal: UnitVec3::from_parry(hit.normal),
        })
    }

    /// Cast a ray against the mesh and report only the parameter at which it strikes the first
    /// surface, or `None` if it strikes nothing within `max_t`.
    ///
    /// This is the cheaper half of [`Mesh3::cast_ray`], which it otherwise matches in every
    /// respect: the traversal does not compute a normal. Use it when the cast is asking whether
    /// anything is in the way rather than what.
    ///
    /// The saving applies to [`FaceSide::Either`] only. Culling a side needs each candidate face's
    /// normal to decide whether it may be struck at all, so a one-sided cast costs what
    /// [`Mesh3::cast_ray`] costs and merely discards the normal it computed.
    ///
    /// # Arguments
    ///
    /// * `ray`: the ray to cast
    /// * `max_t`: the largest parameter along the ray to consider
    /// * `side`: which side of a face the ray may strike; see [`FaceSide`]
    /// * `transform`: the transform placing this mesh in the ray's coordinates, or `None` if the
    ///   two are already in the same frame
    ///
    /// returns: `Option<f64>`
    pub fn cast_ray_t(
        &self,
        ray: &Ray3,
        max_t: f64,
        side: FaceSide,
        transform: Option<&Iso3>,
    ) -> Option<f64> {
        match (culling_of(side), transform) {
            (None, Some(iso)) => {
                self.shape
                    .cast_ray(&iso.to_parry(), &ray.to_parry(), max_t, false)
            }
            (None, None) => self.shape.cast_local_ray(&ray.to_parry(), max_t, false),
            (Some(_), _) => self.cast_ray(ray, max_t, side, transform).map(|h| h.t),
        }
    }

    /// Cast many rays against the mesh in parallel. See [`Mesh3::cast_ray`] for the meaning of
    /// each result.
    ///
    /// # Arguments
    ///
    /// * `rays`: the rays to cast
    /// * `max_t`: the largest parameter along each ray to consider
    /// * `side`: which side of a face the rays may strike; see [`FaceSide`]
    /// * `transform`: the transform placing this mesh in the rays' coordinates, or `None` if the
    ///   two are already in the same frame
    ///
    /// returns: `Vec<Option<MeshRayHit>>`, in the same order as `rays`
    pub fn cast_rays(
        &self,
        rays: &[Ray3],
        max_t: f64,
        side: FaceSide,
        transform: Option<&Iso3>,
    ) -> Vec<Option<MeshRayHit>> {
        rays.par_iter()
            .map(|r| self.cast_ray(r, max_t, side, transform))
            .collect()
    }

    /// Split the mesh by a plane into the portions on the negative and positive sides.
    ///
    /// If the plane intersects the mesh, the result contains two new meshes:
    /// - `Pair(negative, positive)` when the mesh is cut into two parts
    /// - `Negative` when the entire mesh lies on the negative side of the plane
    /// - `Positive` when the entire mesh lies on the positive side of the plane
    ///
    /// The returned meshes are newly constructed from the split triangle meshes and are not
    /// solid.
    ///
    /// # Attributes
    ///
    /// The cut introduces new points along the plane and re-triangulates the faces it crosses, and
    /// `parry3d` gives no mapping from the result back to the original. There is therefore no
    /// correct value to carry any attribute forward with, so a mesh which has any is refused unless
    /// the caller says the loss is acceptable.
    ///
    /// Note that `Negative` and `Positive` mean the plane missed the mesh entirely, so nothing is
    /// rebuilt and nothing would have been lost. The check still runs, because whether the plane
    /// intersects is not something the caller can be expected to know in advance, and an operation
    /// which silently kept the attributes on one path and dropped them on another would be worse
    /// than one which is consistent.
    ///
    /// # Arguments
    ///
    /// * `plane`: the plane used to split the mesh
    /// * `allow_attribute_loss`: accept the loss of every attribute this mesh carries
    ///
    /// # Returns
    ///
    /// A `SplitResult<Mesh3>` describing how the mesh relates to the plane.
    pub fn split(&self, plane: &Plane3, allow_attribute_loss: bool) -> Result<SplitResult<Mesh3>> {
        self.check_attribute_loss("a plane split", allow_attribute_loss)?;

        let result = self
            .shape
            .local_split(plane.normal.to_parry(), plane.d, 1.0e-6);
        Ok(match result {
            SplitResult::Pair(a, b) => {
                let mesh_a = Mesh3::from_trimesh(a, false);
                let mesh_b = Mesh3::from_trimesh(b, false);
                SplitResult::Pair(mesh_a, mesh_b)
            }
            SplitResult::Negative => SplitResult::Negative,
            SplitResult::Positive => SplitResult::Positive,
        })
    }
}

/// Assemble a `MeshSurfPoint` from what a parry projection reports.
///
/// The barycentric coordinates are `None` only for `TrianglePointLocation::OnSolid`, which
/// requires the solid test to have fired. It never does: see the `is_solid` contract recorded in
/// `PARRY_MIGRATION.md` and pinned by the tests below.
fn surf_point_of(
    projection: PointProjection,
    face_index: u32,
    location: TrianglePointLocation,
    normal: UnitVec3,
) -> MeshSurfPoint {
    MeshSurfPoint {
        face_index,
        bc: location
            .barycentric_coordinates()
            .expect("Barycentric coordinates should be valid"),
        sp: SurfacePoint3::new(Point3::from_parry(projection.point), normal),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::common::random_geometry::RandomGeometry3;
    use crate::geom3::Mesh3;
    use crate::tests::stanford_bun_4;
    use approx::assert_relative_eq;
    use nalgebra::Vector3;

    /// A unit square at z = 0 (faces 0 and 1), plus the given extra points and faces
    fn square_with(extra_points: &[Point3], extra_faces: &[[u32; 3]]) -> Mesh3 {
        let mut points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(1.0, 1.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
        ];
        points.extend_from_slice(extra_points);
        let mut faces = vec![[0, 1, 2], [0, 2, 3]];
        faces.extend_from_slice(extra_faces);
        Mesh3::new(points, faces, false)
    }

    /// A zero-area face (three collinear points) hanging above the square, closer to the query
    /// than the square is
    fn square_with_floating_sliver() -> Mesh3 {
        square_with(
            &[
                Point3::new(0.5, 0.5, 0.1),
                Point3::new(0.6, 0.5, 0.1),
                Point3::new(0.7, 0.5, 0.1),
            ],
            &[[4, 5, 6]],
        )
    }

    #[test]
    fn surface_closest_to_skips_a_face_with_no_normal() {
        let mesh = square_with_floating_sliver();
        assert!(mesh.tri_mesh().triangle(2).normal().is_none());
        // The sliver is the closest face (0.9 away); the square is the closest one with a normal
        let query = Point3::new(0.55, 0.5, 1.0);
        assert_eq!(mesh.face_closest_to(&query), 2);

        let closest = mesh.surface_closest_to(&query);
        assert!(closest.face_index < 2, "face {}", closest.face_index);
        assert_relative_eq!(
            closest.sp.point,
            Point3::new(0.55, 0.5, 0.0),
            epsilon = 1.0e-12
        );
        assert_relative_eq!(closest.sp.normal.z.abs(), 1.0, epsilon = 1.0e-12);
    }

    #[test]
    fn surface_closest_to_reports_a_collapsed_face_on_its_neighbor() {
        // A face collapsed onto the square's corner (1, 1, 0): the corner is the closest point
        // whichever face the search meets first, and it must come back with a real normal
        let corner = Point3::new(1.0, 1.0, 0.0);
        let mesh = square_with(&[corner, corner, corner], &[[4, 5, 6]]);
        let closest = mesh.surface_closest_to(&Point3::new(1.5, 1.5, 0.2));
        assert!(closest.face_index < 2, "face {}", closest.face_index);
        assert_relative_eq!(closest.sp.point, corner, epsilon = 1.0e-12);
        assert_relative_eq!(closest.sp.normal.z.abs(), 1.0, epsilon = 1.0e-12);
    }

    #[test]
    #[should_panic(expected = "no face of the mesh has a normal")]
    fn surface_closest_to_panics_when_no_face_has_a_normal() {
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(2.0, 0.0, 0.0),
        ];
        let mesh = Mesh3::new(points, vec![[0, 1, 2]], false);
        mesh.surface_closest_to(&Point3::new(0.5, 1.0, 0.0));
    }

    #[test]
    fn surface_closest_facing_projects_past_a_face_with_no_normal() {
        // The sliver is 0.05 from the query, the square 0.15; within 0.2 the square is found
        // rather than the point being rejected because the sliver has no normal
        let mesh = square_with_floating_sliver();
        let query = Point3::new(0.55, 0.5, 0.15);
        let mp = mesh
            .surface_closest_facing(&query, 0.2, 0.1, None)
            .expect("projected onto the square");
        assert!(mp.face_index < 2, "face {}", mp.face_index);
        assert_relative_eq!(mp.sp.point, Point3::new(0.55, 0.5, 0.0), epsilon = 1.0e-12);

        // Within 0.1 only the sliver is in reach, so there is nothing to project onto
        assert!(
            mesh.surface_closest_facing(&query, 0.1, 0.1, None)
                .is_none()
        );
    }

    #[test]
    fn surface_closest_within_projects_past_a_face_with_no_normal() {
        // The sibling of the test above, and the reason the two share one search: a bounded
        // projection with no angle test still has to answer with a face that has a normal,
        // because its answer is a surface point and a surface point has a direction.
        let mesh = square_with_floating_sliver();
        let query = Point3::new(0.55, 0.5, 0.15);
        let mp = mesh
            .surface_closest_within(&query, 0.2)
            .expect("projected onto the square");
        assert!(mp.face_index < 2, "face {}", mp.face_index);
        assert_relative_eq!(mp.sp.point, Point3::new(0.55, 0.5, 0.0), epsilon = 1.0e-12);
        assert_relative_eq!(mp.sp.normal.into_inner(), Vector3::z(), epsilon = 1.0e-12);

        // Within 0.1 only the sliver is in reach, so there is nothing to project onto
        assert!(mesh.surface_closest_within(&query, 0.1).is_none());
    }

    #[test]
    fn cast_ray_from_inside_reports_the_back_face() {
        // Along the axis, so the hit lands on the edge the box's two +x triangles share. Which of
        // the pair is reported is not a promise, but it has to be one of them.
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, true);
        let hit = mesh
            .cast_ray(
                &Ray3::new(Point3::origin(), Vector3::x()),
                f64::MAX,
                FaceSide::Either,
                None,
            )
            .unwrap();
        assert_relative_eq!(hit.t, 1.0, epsilon = 1e-12);
        assert!((hit.face_index as usize) < mesh.faces().len());
        assert!(hit.backface, "a ray from inside struck the front of a wall");

        // The reported normal is the side that was struck, so it opposes the ray while the face's
        // own normal points out of the box.
        assert_relative_eq!(hit.normal.into_inner(), -Vector3::x(), epsilon = 1e-12);

        for v in mesh.faces()[hit.face_index as usize] {
            assert_relative_eq!(mesh.points()[v as usize].x, 1.0, epsilon = 1e-12);
        }
    }

    /// Two parallel unit squares in the z = 1 and z = 0 planes, wound so that a ray travelling in
    /// -z reaches the **back** of the near one and the **front** of the far one. Four faces, the
    /// near pair first.
    fn stacked_squares() -> Mesh3 {
        let mut points = Vec::new();
        let mut faces = Vec::new();
        for (i, z) in [1.0, 0.0].into_iter().enumerate() {
            let base = (i * 4) as u32;
            points.extend_from_slice(&[
                Point3::new(-1.0, -1.0, z),
                Point3::new(1.0, -1.0, z),
                Point3::new(1.0, 1.0, z),
                Point3::new(-1.0, 1.0, z),
            ]);

            // The winding of [a, b, c] puts the normal along (b - a) x (c - a), which is +z for
            // the order below. The near square is reversed so its normal points away from the ray.
            if i == 0 {
                faces.push([base, base + 2, base + 1]);
                faces.push([base, base + 3, base + 2]);
            } else {
                faces.push([base, base + 1, base + 2]);
                faces.push([base, base + 2, base + 3]);
            }
        }
        Mesh3::new(points, faces, false)
    }

    /// A ray restricted to one side of a face passes through the faces it may not strike rather
    /// than stopping at them, which is the whole point of the option: the surface behind is
    /// reported instead of nothing.
    #[test]
    fn a_one_sided_cast_passes_through_the_side_it_may_not_strike() {
        let mesh = stacked_squares();
        let ray = Ray3::new(Point3::new(0.0, 0.0, 5.0), -Vector3::z());

        // Either side: the near square, reached from behind.
        let either = mesh
            .cast_ray(&ray, f64::MAX, FaceSide::Either, None)
            .expect("the nearest square must be struck");
        assert_relative_eq!(either.t, 4.0, epsilon = 1e-12);
        assert!(either.backface);
        assert!(
            (either.face_index as usize) < 2,
            "the near pair comes first"
        );

        // Front faces only: the near square is passed through and the far one is struck.
        let front = mesh
            .cast_ray(&ray, f64::MAX, FaceSide::Front, None)
            .expect("the far square must be struck through the near one");
        assert_relative_eq!(front.t, 5.0, epsilon = 1e-12);
        assert!(!front.backface);
        assert!(
            (front.face_index as usize) >= 2,
            "the far pair comes second"
        );
        assert_relative_eq!(front.normal.into_inner(), Vector3::z(), epsilon = 1e-12);

        // Back faces only: the near square again, and the far one is now the invisible side. The
        // reported normal still opposes the ray, as it does for every hit.
        let back = mesh
            .cast_ray(&ray, f64::MAX, FaceSide::Back, None)
            .expect("the near square must be struck");
        assert_eq!(back.face_index, either.face_index);
        assert_relative_eq!(back.t, 4.0, epsilon = 1e-12);
        assert!(back.backface);
        assert_relative_eq!(back.normal.into_inner(), Vector3::z(), epsilon = 1e-12);
    }

    /// A one-sided cast which finds nothing at all finds nothing, rather than falling back on the
    /// side it was told to ignore.
    #[test]
    fn a_one_sided_cast_with_nothing_facing_it_misses() {
        // One square only, wound away from the ray.
        let mesh = Mesh3::new(
            vec![
                Point3::new(-1.0, -1.0, 0.0),
                Point3::new(1.0, -1.0, 0.0),
                Point3::new(1.0, 1.0, 0.0),
            ],
            vec![[0, 2, 1]],
            false,
        );
        let ray = Ray3::new(Point3::new(0.0, -0.5, 5.0), -Vector3::z());

        assert!(
            mesh.cast_ray(&ray, f64::MAX, FaceSide::Either, None)
                .is_some()
        );
        assert!(
            mesh.cast_ray(&ray, f64::MAX, FaceSide::Back, None)
                .is_some()
        );
        assert!(
            mesh.cast_ray(&ray, f64::MAX, FaceSide::Front, None)
                .is_none()
        );
    }

    /// `cast_ray_t` reports the same parameter as `cast_ray` under every side, which is what lets
    /// a caller use the cheap form for an occlusion test without changing the answer.
    #[test]
    fn cast_ray_t_agrees_with_cast_ray_under_every_side() {
        let mesh = stacked_squares();
        let ray = Ray3::new(Point3::new(0.0, 0.0, 5.0), -Vector3::z());

        for side in [FaceSide::Either, FaceSide::Front, FaceSide::Back] {
            let full = mesh.cast_ray(&ray, f64::MAX, side, None).map(|h| h.t);
            let cheap = mesh.cast_ray_t(&ray, f64::MAX, side, None);
            assert_eq!(full, cheap, "{side:?} disagreed");
        }
    }

    /// A transform places the mesh in the ray's frame, and the side a face presents is a property
    /// of the posed geometry, so a rotation that turns a square around turns its visible side
    /// around with it.
    #[test]
    fn a_one_sided_cast_reads_the_side_after_the_transform() {
        let mesh = stacked_squares();
        let ray = Ray3::new(Point3::new(0.0, 0.0, 5.0), -Vector3::z());

        // Turning the mesh over about x carries the near square to z = -1 and leaves the far one
        // at z = 0, and rotates both normals: the near square now faces the ray and the far one
        // faces away. So the square the ray reached from behind is the only one it may strike, and
        // it is now the further of the two.
        let flip = Iso3::rotation(Vector3::x() * PI);
        let front = mesh
            .cast_ray(&ray, f64::MAX, FaceSide::Front, Some(&flip))
            .expect("the turned-over square must face the ray");
        assert_relative_eq!(front.t, 6.0, epsilon = 1e-12);
        assert!(!front.backface);
        assert!(
            (front.face_index as usize) < 2,
            "the originally near pair is the one now facing the ray"
        );

        // The square at z = 0 is nearer, and either side would have found it first.
        let either = mesh
            .cast_ray(&ray, f64::MAX, FaceSide::Either, Some(&flip))
            .expect("the nearer square must be struck");
        assert_relative_eq!(either.t, 5.0, epsilon = 1e-12);
        assert!(either.backface);
    }

    fn box2() -> Mesh3 {
        Mesh3::create_box(2.0, 2.0, 2.0, false)
    }

    /// The barycentric coordinates sorted ascending, which is what tells a projection onto the
    /// interior of a face from one onto an edge or a vertex without naming which corner or side
    /// it landed on. Three positive values is the interior, one zero is an edge, and two zeros
    /// with a one is a vertex.
    fn sorted_bc(mp: &MeshSurfPoint) -> [f64; 3] {
        let mut bc = mp.bc;
        bc.sort_by(|a, b| a.partial_cmp(b).unwrap());
        bc
    }

    #[test]
    fn surface_closest_within_lands_on_a_face_an_edge_or_a_vertex() {
        let mesh = box2();

        // Square onto the interior of a face.
        let mp = mesh
            .surface_closest_within(&Point3::new(1.5, 0.1, 0.2), 0.6)
            .unwrap();
        assert_relative_eq!(mp.sp.point, Point3::new(1.0, 0.1, 0.2), epsilon = 1e-12);
        let bc = sorted_bc(&mp);
        assert!(bc[0] > 0.0, "interior of a face, but bc is {bc:?}");
        assert!(
            mesh.surface_closest_within(&Point3::new(1.5, 0.1, 0.2), 0.4)
                .is_none()
        );

        // Off the side of an edge, which the two faces meeting there share.
        let mp = mesh
            .surface_closest_within(&Point3::new(1.3, 1.3, 0.2), 0.5)
            .unwrap();
        assert_relative_eq!(mp.sp.point, Point3::new(1.0, 1.0, 0.2), epsilon = 1e-12);
        assert!((mp.face_index as usize) < mesh.faces().len());
        let bc = sorted_bc(&mp);
        assert_relative_eq!(bc[0], 0.0, epsilon = 1e-12);
        assert!(bc[1] > 0.0, "an edge, not a vertex, but bc is {bc:?}");

        // Off a corner.
        let mp = mesh
            .surface_closest_within(&Point3::new(1.2, 1.2, 1.2), 0.4)
            .unwrap();
        assert_relative_eq!(mp.sp.point, Point3::new(1.0, 1.0, 1.0), epsilon = 1e-12);
        let bc = sorted_bc(&mp);
        assert_relative_eq!(bc[0], 0.0, epsilon = 1e-12);
        assert_relative_eq!(bc[1], 0.0, epsilon = 1e-12);
        assert_relative_eq!(bc[2], 1.0, epsilon = 1e-12);
        assert!(
            mesh.surface_closest_within(&Point3::new(1.2, 1.2, 1.2), 0.3)
                .is_none()
        );
    }

    #[test]
    fn find_points_in_tol_distance_only() {
        let mesh = box2();
        let points = [
            Point3::new(1.5, 0.0, 0.0),  // 0.5 from a face
            Point3::new(0.0, -1.2, 0.3), // 0.2 from a face
            Point3::new(1.3, 1.3, 0.0),  // 0.42 from an edge
            Point3::new(1.2, 1.2, 1.2),  // 0.35 from a vertex
            Point3::new(0.0, 0.0, 3.0),  // 2.0 from a face
        ];

        let mask = mesh.find_points_in_tol(&points, 0.45, PI, None);
        assert_eq!(mask.len(), points.len());
        assert_eq!(mask.to_indices(), vec![1, 2, 3]);

        let mask = mesh.find_points_in_tol(&points, 0.3, PI, None);
        assert_eq!(mask.to_indices(), vec![1]);
    }

    #[test]
    fn find_points_in_tol_angle_rejects_edges_and_vertices() {
        let mesh = box2();
        let points = [
            Point3::new(1.3, 0.0, 0.0), // face, angle 0
            Point3::new(0.0, 0.0, 0.7), // inside, face, angle PI
            Point3::new(1.3, 1.3, 0.0), // edge, 45 degrees
            Point3::new(1.2, 1.2, 1.2), // vertex, 54.7 degrees
        ];

        let mask = mesh.find_points_in_tol(&points, 1.0, 0.1, None);
        assert_eq!(mask.to_indices(), vec![0, 1]);

        let mask = mesh.find_points_in_tol(&points, 1.0, PI / 4.0 + 0.01, None);
        assert_eq!(mask.to_indices(), vec![0, 1, 2]);

        let vertex_angle = (1.0 / 3.0_f64.sqrt()).acos();
        let mask = mesh.find_points_in_tol(&points, 1.0, vertex_angle + 0.01, None);
        assert_eq!(mask.to_indices(), vec![0, 1, 2, 3]);
    }

    #[test]
    fn find_points_in_tol_applies_the_transform() {
        let mesh = box2();
        let iso = Iso3::new(Vector3::new(5.0, -2.0, 1.0), Vector3::new(0.3, -0.2, 0.9));
        let world = [
            Point3::new(1.3, 0.0, 0.0),
            Point3::new(1.3, 1.3, 0.0),
            Point3::new(4.0, 0.0, 0.0),
        ];

        // Move the points away with the inverse, so the transform must be applied to find them.
        let moved: Vec<Point3> = world.iter().map(|p| iso.inverse() * p).collect();
        assert_eq!(
            mesh.find_points_in_tol(&moved, 0.5, 0.1, None).count_true(),
            0
        );
        let mask = mesh.find_points_in_tol(&moved, 0.5, 0.1, Some(&iso));
        assert_eq!(mask.to_indices(), vec![0]);
    }

    #[test]
    fn find_points_in_tol_matches_serial_on_bunny() {
        let mesh = stanford_bun_4();
        let aabb = mesh.aabb();
        let center = aabb.center();
        let extent = aabb.half_extents().max() * 1.2;
        let mut rg = RandomGeometry3::from_seed(3);
        let points: Vec<Point3> = (0..100_000)
            .map(|_| center + rg.vector::<3>(extent))
            .collect();
        let iso = Iso3::new(Vector3::new(0.01, 0.0, -0.02), Vector3::new(0.0, 0.05, 0.0));
        let max_dist = extent * 0.05;

        for (angle, transform) in [(PI, None), (0.3, None), (0.3, Some(&iso))] {
            let parallel = mesh.find_points_in_tol(&points, max_dist, angle, transform);
            let serial: Vec<usize> = points
                .iter()
                .enumerate()
                .filter(|(_, p)| {
                    mesh.surface_closest_facing(*p, max_dist, angle, transform)
                        .is_some()
                })
                .map(|(i, _)| i)
                .collect();

            assert!(!serial.is_empty() && serial.len() < points.len());
            assert_eq!(parallel.to_indices(), serial);
        }
    }

    #[test]
    fn distance_closest_to_unit_box_face() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let point = Point3::new(1.5, 0.0, 0.0);

        let distance = mesh.distance_closest_to(&point);
        let closest = mesh.point_closest_to(&point);

        assert_relative_eq!(distance, 1.0, epsilon = 1.0e-12);
        assert_relative_eq!(closest, Point3::new(0.5, 0.0, 0.0), epsilon = 1.0e-12);
    }

    #[test]
    fn distance_closest_to_unit_box_edge() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let point = Point3::new(1.5, 1.5, 0.0);

        let distance = mesh.distance_closest_to(&point);
        let closest = mesh.point_closest_to(&point);

        assert_relative_eq!(distance, 2.0_f64.sqrt(), epsilon = 1.0e-12);
        assert_relative_eq!(closest, Point3::new(0.5, 0.5, 0.0), epsilon = 1.0e-12);
    }

    #[test]
    fn distance_closest_to_unit_box_corner_vertex() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let point = Point3::new(1.5, 1.5, 1.5);

        let distance = mesh.distance_closest_to(&point);
        let closest = mesh.point_closest_to(&point);

        assert_relative_eq!(distance, 3.0_f64.sqrt(), epsilon = 1.0e-12);
        assert_relative_eq!(closest, Point3::new(0.5, 0.5, 0.5), epsilon = 1.0e-12);
    }

    #[test]
    fn closest_to_matches_brute_force_on_unit_box() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let eps = 1.0e-12;

        for face_index in 0..mesh.face_count() as u32 {
            let [a, b, c] = mesh.face_points(face_index);

            let centroid = Point3::from((a.coords + b.coords + c.coords) / 3.0);
            let normal = mesh.face_normal(face_index).unwrap();

            let edge1 = b - a;
            let edge2 = c - a;
            let tangent = if edge1.norm_squared() > eps {
                edge1.normalize()
            } else {
                edge2.normalize()
            };
            let bitangent = normal.cross(&tangent).normalize();

            // Sample points across the face plane and slightly off the surface on both sides.
            for u in [-0.40, -0.20, 0.0, 0.20, 0.40] {
                for v in [-0.40, -0.20, 0.0, 0.20, 0.40] {
                    for n in [-0.25, 0.0, 0.25] {
                        let query =
                            centroid + tangent * u + bitangent * v + normal.into_inner() * n;

                        let brute = brute_force_closest(&query, &mesh);

                        // Check the closest face
                        let closest_face = mesh.face_closest_to(&query);
                        assert!(
                            brute.iter().any(|(id, _)| *id == closest_face),
                            "face_closest_to returned face {} for query {:?}, but brute force found {:?}",
                            closest_face,
                            query,
                            brute.iter().map(|(id, _)| *id).collect::<Vec<_>>()
                        );

                        // Check the closest surface
                        let closest_surf = mesh.surface_closest_to(&query);
                        assert!(
                            brute.iter().any(|(id, _)| *id == closest_surf.face_index),
                            "surface_closest_to returned face {} for query {:?}, but brute force found {:?}",
                            closest_surf.face_index,
                            query,
                            brute.iter().map(|(id, _)| *id).collect::<Vec<_>>()
                        );
                        let cp = brute
                            .iter()
                            .find(|(id, _)| *id == closest_surf.face_index)
                            .unwrap()
                            .1;
                        assert_relative_eq!(cp, closest_surf.sp.point, epsilon = 1.0e-12);
                        let abc = mesh
                            .at_barycentric(closest_surf.face_index, closest_surf.bc)
                            .unwrap();
                        assert_relative_eq!(cp, abc.sp.point, epsilon = 1.0e-12);
                        assert_relative_eq!(
                            abc.sp.normal,
                            closest_surf.sp.normal,
                            epsilon = 1.0e-12
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn surface_closest_facing_accepts_the_surface_and_rejects_beyond_the_edge() {
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, false);
        let max_angle = std::f64::consts::PI / 4.0;

        // Above a face, within distance.
        let mp = mesh
            .surface_closest_facing(&Point3::new(0.3, -0.2, 1.05), 0.1, max_angle, None)
            .expect("above the +z face");
        assert_relative_eq!(mp.sp.point, Point3::new(0.3, -0.2, 1.0), epsilon = 1e-12);

        // On the face itself, where the offset from the projection is rounding noise.
        assert!(
            mesh.surface_closest_facing(&Point3::new(0.3, -0.2, 1.0), 0.1, max_angle, None)
                .is_some()
        );

        // Too far away.
        assert!(
            mesh.surface_closest_facing(&Point3::new(0.3, -0.2, 1.2), 0.1, max_angle, None)
                .is_none()
        );

        // Off the edge of the box at the height of the +z face: the projection lands on the edge
        // at a right angle to both adjacent normals.
        assert!(
            mesh.surface_closest_facing(&Point3::new(1.05, -0.2, 1.05), 0.2, max_angle, None)
                .is_none()
        );

        // A transform moves the point before projecting.
        let shift = Iso3::translation(0.0, 0.0, -0.5);
        assert!(
            mesh.surface_closest_facing(
                &Point3::new(0.3, -0.2, 1.55),
                0.1,
                max_angle,
                Some(&shift)
            )
            .is_some()
        );
    }

    #[test]
    fn at_barycentric_matches_face_vertices_and_center() {
        let mesh = stanford_bun_4();

        for (face_id, face) in mesh.faces().iter().enumerate() {
            let face_id = face_id as u32;
            let a = mesh.points()[face[0] as usize];
            let b = mesh.points()[face[1] as usize];
            let c = mesh.points()[face[2] as usize];

            // A face's normal follows from its winding, which is engeom's own convention, so
            // compute it here rather than asking the shape for it
            let expected_normal = UnitVec3::new_normalize((b - a).cross(&(c - a)));

            let vertex_cases = [
                ([1.0, 0.0, 0.0], a),
                ([0.0, 1.0, 0.0], b),
                ([0.0, 0.0, 1.0], c),
                (
                    [1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0],
                    Point3::from((a.coords + b.coords + c.coords) / 3.0),
                ),
            ];

            for (bc, expected_point) in vertex_cases {
                let sp = mesh.at_barycentric(face_id, bc).unwrap();

                assert_eq!(sp.face_index, face_id);
                assert_relative_eq!(sp.bc[0], bc[0], epsilon = 1.0e-12);
                assert_relative_eq!(sp.bc[1], bc[1], epsilon = 1.0e-12);
                assert_relative_eq!(sp.bc[2], bc[2], epsilon = 1.0e-12);
                assert_relative_eq!(sp.point(), expected_point, epsilon = 1.0e-12);
                assert_relative_eq!(
                    sp.normal().into_inner(),
                    expected_normal.into_inner(),
                    epsilon = 1.0e-12
                );
            }
        }
    }

    #[test]
    fn check_brute_force_closest_edge() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let point = Point3::new(1.5, 1.5, 0.0);

        let results = brute_force_closest(&point, &mesh);
        assert_eq!(results.len(), 2);
        for (_, p) in results.iter() {
            assert_relative_eq!(*p, Point3::new(0.5, 0.5, 0.0), epsilon = 1.0e-12);
        }
    }

    #[test]
    fn check_brute_force_closest_face() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let point = Point3::new(0.33, 0.0, 0.51);

        let results = brute_force_closest(&point, &mesh);
        assert_eq!(results.len(), 1);
        for (_, p) in results.iter() {
            assert_relative_eq!(*p, Point3::new(0.33, 0.0, 0.5), epsilon = 1.0e-12);
        }
    }

    fn brute_force_closest(query_point: &Point3, mesh: &Mesh3) -> Vec<(u32, Point3)> {
        let mut closest: Vec<(u32, Point3)> = Vec::new();
        let mut best_dist = f64::INFINITY;

        for (face_index, face) in mesh.faces().iter().enumerate() {
            let a = mesh.points()[face[0] as usize];
            let b = mesh.points()[face[1] as usize];
            let c = mesh.points()[face[2] as usize];

            let closest_point = manual_closest_point_on_triangle(a, b, c, *query_point);
            let dist = dist(&closest_point, query_point);

            if dist + f64::EPSILON < best_dist {
                best_dist = dist;
                closest.clear();
                closest.push((face_index as u32, closest_point));
            } else if (dist - best_dist).abs() <= f64::EPSILON {
                closest.push((face_index as u32, closest_point));
            }
        }

        closest
    }
    #[test]
    fn split_unit_box_through_center_yields_two_nonempty_parts() -> Result<()> {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let plane = Plane3::yz();

        match mesh.split(&plane, false)? {
            SplitResult::Pair(negative, positive) => {
                assert!(!negative.faces().is_empty());
                assert!(!positive.faces().is_empty());

                for vertex in negative.points() {
                    assert!(vertex.x <= 1.0e-12);
                }
                for vertex in positive.points() {
                    assert!(vertex.x >= -1.0e-12);
                }
            }
            _ => panic!("expected mesh to split into two parts"),
        }

        Ok(())
    }

    #[test]
    fn split_unit_box_with_plane_outside_returns_positive_side() -> Result<()> {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let plane = Plane3::new(Vector3::x_axis(), -2.0);

        match mesh.split(&plane, false)? {
            SplitResult::Positive => {}
            _ => panic!("expected whole mesh on positive side"),
        }

        Ok(())
    }

    #[test]
    fn split_unit_box_with_plane_outside_returns_negative_side() -> Result<()> {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let plane = Plane3::new(Vector3::x_axis(), 2.0);

        match mesh.split(&plane, false)? {
            SplitResult::Negative => {}
            _ => panic!("expected whole mesh on negative side"),
        }

        Ok(())
    }

    #[test]
    fn split_keeps_every_original_vertex_and_adds_only_points_on_the_plane() -> Result<()> {
        // What the two pieces are made of is the part of a split that a quiet change in the
        // underlying implementation would disturb without changing the variant it reports
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let plane = Plane3::new(Vector3::x_axis(), 0.1);

        let SplitResult::Pair(negative, positive) = mesh.split(&plane, false)? else {
            panic!("expected the mesh to split into two parts");
        };

        // Every point of either piece is either one of the original points or a new one on the
        // cutting plane
        for piece in [&negative, &positive] {
            for p in piece.points() {
                let on_plane = plane.distance_to_point(p) <= 1.0e-6;
                let original = mesh.points().iter().any(|q| dist(p, q) <= 1.0e-12);
                assert!(
                    on_plane || original,
                    "{p:?} is neither original nor on the cut"
                );
            }
        }

        // And every original point survives, in the piece its own side names
        for p in mesh.points() {
            let piece = if plane.point_is_positive(p) {
                &positive
            } else {
                &negative
            };
            assert!(
                piece.points().iter().any(|q| dist(p, q) <= 1.0e-12),
                "{p:?} is in neither piece"
            );
        }

        Ok(())
    }

    #[test]
    fn split_on_a_face_of_the_mesh_does_not_cut_it() -> Result<()> {
        // A plane lying on a face touches the mesh without crossing it. The side it reports is a
        // convention of the underlying implementation rather than a choice engeom makes, so this
        // records it: both faces of a box come back whole, on the side the rest of the box is on.
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);

        match mesh.split(&Plane3::new(Vector3::x_axis(), 0.5), false)? {
            SplitResult::Negative => {}
            other => panic!(
                "expected the whole mesh on the negative side, got {}",
                split_name(&other)
            ),
        }

        match mesh.split(&Plane3::new(Vector3::x_axis(), -0.5), false)? {
            SplitResult::Positive => {}
            other => panic!(
                "expected the whole mesh on the positive side, got {}",
                split_name(&other)
            ),
        }

        Ok(())
    }

    fn split_name(result: &SplitResult<Mesh3>) -> &'static str {
        match result {
            SplitResult::Negative => "negative",
            SplitResult::Positive => "positive",
            SplitResult::Pair(..) => "a pair",
        }
    }

    fn manual_closest_point_on_triangle(a: Point3, b: Point3, c: Point3, p: Point3) -> Point3 {
        let ab = b - a;
        let ac = c - a;
        let ap = p - a;

        let d1 = ab.dot(&ap);
        let d2 = ac.dot(&ap);
        if d1 <= 0.0 && d2 <= 0.0 {
            return a;
        }

        let bp = p - b;
        let d3 = ab.dot(&bp);
        let d4 = ac.dot(&bp);
        if d3 >= 0.0 && d4 <= d3 {
            return b;
        }

        let vc = d1 * d4 - d3 * d2;
        if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
            let v = d1 / (d1 - d3);
            return a + ab * v;
        }

        let cp = p - c;
        let d5 = ab.dot(&cp);
        let d6 = ac.dot(&cp);
        if d6 >= 0.0 && d5 <= d6 {
            return c;
        }

        let vb = d5 * d2 - d1 * d6;
        if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
            let w = d2 / (d2 - d6);
            return a + ac * w;
        }

        let va = d3 * d6 - d5 * d4;
        if va <= 0.0 && (d4 - d3) >= 0.0 && (d5 - d6) >= 0.0 {
            let bc = c - b;
            let w = (d4 - d3) / ((d4 - d3) + (d5 - d6));
            return b + bc * w;
        }

        let denom = 1.0 / (va + vb + vc);
        let v = vb * denom;
        let w = vc * denom;
        a + ab * v + ac * w
    }

    // --- Ray casting: the face index a hit reports ------------------------------------------
    //
    // `cast_ray` undoes the underlying library's back-face index offset by hand, and nothing
    // asserted that it came out right. These tests pin the behavior in engeom's own terms, a
    // face index into `faces()` and a distance along the ray, so a change in how a hit face is
    // encoded shows up here rather than as quietly wrong geometry.

    /// Check a hit against the mesh's own point and face lists: the index names a real face, and
    /// the point the ray reaches at the reported distance lies on that face.
    fn assert_hit_is_on_its_face(mesh: &Mesh3, ray: &Ray3, hit: MeshRayHit) {
        let face = hit.face_index;
        assert!(
            (face as usize) < mesh.faces().len(),
            "face {face} is outside the mesh's {} faces",
            mesh.faces().len()
        );

        let point = ray.point_at(hit.t);
        let [a, b, c] = mesh.faces()[face as usize];
        let closest = manual_closest_point_on_triangle(
            mesh.points()[a as usize],
            mesh.points()[b as usize],
            mesh.points()[c as usize],
            point,
        );
        assert_relative_eq!(closest, point, epsilon = 1.0e-9);
    }

    /// Rays fired at a mesh from a sphere around it, aimed at jittered points inside its bounds,
    /// from a fixed seed so the set is the same on every run. Some miss.
    fn inward_rays(mesh: &Mesh3) -> Vec<Ray3> {
        let aabb = mesh.aabb();
        let center = aabb.center();
        let radius = aabb.half_extents().norm() * 2.0;
        let mut rg = RandomGeometry3::from_seed(21);

        (0..2000)
            .map(|_| {
                let origin = center + rg.unit_vec().into_inner() * radius;
                let aim = center + rg.vector::<3>(aabb.half_extents().max());
                Ray3::new(origin, (aim - origin).normalize())
            })
            .collect()
    }

    #[test]
    fn cast_ray_reports_the_same_face_from_either_side() {
        let mesh = square_with(&[], &[]);

        // Face 0 covers the half of the square below the diagonal, face 1 the half above it
        for ((x, y), expected) in [((0.6, 0.3), 0u32), ((0.3, 0.6), 1)] {
            let above = Point3::new(x, y, 1.0);
            let below = Point3::new(x, y, -1.0);

            let front = mesh
                .cast_ray(
                    &Ray3::new(above, -Vector3::z()),
                    10.0,
                    FaceSide::Either,
                    None,
                )
                .expect("the ray from above must hit the square");
            let back = mesh
                .cast_ray(
                    &Ray3::new(below, Vector3::z()),
                    10.0,
                    FaceSide::Either,
                    None,
                )
                .expect("the ray from below must hit the square");

            assert_eq!(front.face_index, expected);
            assert_eq!(
                back.face_index, expected,
                "the back face reports a different index"
            );
            assert_relative_eq!(front.t, 1.0, epsilon = 1.0e-12);
            assert_relative_eq!(back.t, 1.0, epsilon = 1.0e-12);

            // The square is wound so its normal is +z, so the ray from above sees the front
            assert!(!front.backface);
            assert!(back.backface);
        }
    }

    #[test]
    fn cast_ray_from_inside_a_solid_mesh_reports_the_wall_it_reaches() {
        // Every wall of the box is hit from the back, which is the case the index offset exists
        // for, and `is_solid` must not shorten the ray to zero
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, true);
        let origin = Point3::new(0.0, 0.0, 0.0);

        // Aimed off the diagonals so each hit is inside one triangle rather than on its edge
        for out in [
            Vector3::new(1.0, 0.3, -0.1),
            Vector3::new(-1.0, 0.2, 0.4),
            Vector3::new(0.25, 1.0, -0.3),
            Vector3::new(-0.3, -1.0, 0.2),
            Vector3::new(0.2, -0.35, 1.0),
            Vector3::new(-0.4, 0.15, -1.0),
        ] {
            let ray = Ray3::new(origin, out.normalize());
            let hit = mesh
                .cast_ray(&ray, 10.0, FaceSide::Either, None)
                .expect("a ray from the center must reach a wall");
            assert_hit_is_on_its_face(&mesh, &ray, hit);
            assert!(hit.backface, "every wall is reached from the inside");

            // The wall is one unit away along the dominant axis, so the distance is set by how
            // much of the direction lies along it
            let along = out.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
            assert_relative_eq!(hit.t, out.norm() / along, epsilon = 1.0e-12);
        }
    }

    #[test]
    fn cast_ray_hits_report_a_face_the_ray_reaches() {
        let mesh = stanford_bun_4();
        let rays = inward_rays(&mesh);

        let mut hits = 0;
        for ray in &rays {
            if let Some(hit) = mesh.cast_ray(ray, f64::MAX, FaceSide::Either, None) {
                assert_hit_is_on_its_face(&mesh, ray, hit);
                hits += 1;
            }
        }

        // The aim is jittered across the whole bounding box, so some rays hit and some miss
        assert!(
            hits > 100 && hits < rays.len(),
            "{hits} of {} rays hit",
            rays.len()
        );

        // A ray turned around misses, and so does one cut short of the surface
        let ray = rays[0];
        let reversed = Ray3::new(ray.origin, -ray.dir);
        assert!(
            mesh.cast_ray(&reversed, f64::MAX, FaceSide::Either, None)
                .is_none()
        );
        assert!(
            mesh.cast_ray(&ray, 1.0e-6, FaceSide::Either, None)
                .is_none()
        );
    }

    #[test]
    fn cast_rays_matches_cast_ray_one_at_a_time() {
        let mesh = stanford_bun_4();
        let rays = inward_rays(&mesh);

        let batch = mesh.cast_rays(&rays, f64::MAX, FaceSide::Either, None);
        assert_eq!(batch.len(), rays.len());

        for (i, ray) in rays.iter().enumerate() {
            let single = mesh.cast_ray(ray, f64::MAX, FaceSide::Either, None);
            match (single, batch[i]) {
                (None, None) => {}
                (Some(a), Some(b)) => {
                    assert_eq!(a, b);
                }
                (a, b) => panic!("ray {i} disagrees: {a:?} one at a time, {b:?} in the batch"),
            }
        }
    }

    // --- `is_solid` ---------------------------------------------------------------------------
    //
    // Every projection query passes `is_solid` down as parry's `solid` argument, and five public
    // constructors document it as deciding whether a point inside the mesh is treated as being at
    // zero distance. It does nothing. These tests pin that, deliberately: the flag is a known
    // defect, recorded in PARRY_MIGRATION.md, to be fixed after the migration rather than during
    // the preparation for it. Until then the suite states what the library really does, so the
    // migration is measured against the truth rather than against the documentation.
    //
    // The cause is not in engeom's own code. A `TriMesh` reports `is_inside` only when it carries
    // parry's `ORIENTED` flag, which engeom never sets on any of its four construction paths, and
    // even with the flag set the projection stays on the surface, so the query layer here would
    // also have to read `is_inside` and return a zero distance itself. Both halves are missing.
    // Setting the flag would also change what the queries mean on an open mesh, where the test is
    // a local "behind the surface here" rather than containment, which is most of what engeom is
    // given. That is the decision the fix has to make.

    /// Every query in this module, run against the same mesh and point, as plain numbers.
    fn query_results(mesh: &Mesh3, p: Point3) -> Vec<String> {
        let surf = mesh.surface_closest_to(&p);
        vec![
            format!("{:?}", mesh.distance_closest_to(&p)),
            format!("{:?}", mesh.point_closest_to(&p)),
            format!("{:?}", mesh.face_closest_to(&p)),
            format!("{} {:?} {:?}", surf.face_index, surf.sp.point, surf.bc),
            format!(
                "{:?}",
                mesh.surface_closest_within(&p, 0.1).map(|m| (
                    m.sp.point,
                    m.sp.normal,
                    m.face_index,
                    m.bc
                ))
            ),
            format!(
                "{:?}",
                mesh.surface_closest_within(&p, f64::MAX).map(|m| (
                    m.sp.point,
                    m.sp.normal,
                    m.face_index,
                    m.bc
                ))
            ),
            format!(
                "{:?}",
                mesh.surface_closest_facing(&p, f64::MAX, 0.8, None)
                    .map(|m| (m.sp.point, m.sp.normal, m.face_index, m.bc))
            ),
        ]
    }

    #[test]
    fn is_solid_makes_no_difference_to_any_query() {
        // A point well inside a closed mesh is the case the flag is documented to change
        let inside = Point3::new(0.1, -0.2, 0.3);
        let outside = Point3::new(3.0, 0.0, 0.0);

        for point in [inside, outside] {
            let hollow = query_results(&Mesh3::create_box(2.0, 2.0, 2.0, false), point);
            let solid = query_results(&Mesh3::create_box(2.0, 2.0, 2.0, true), point);
            assert_eq!(hollow, solid, "is_solid changed a query at {point:?}");
        }
    }

    #[test]
    fn a_point_inside_a_solid_mesh_is_reported_at_its_distance_to_the_wall() {
        // What a solid mesh does instead of the documented behavior. The box is 2 units across,
        // so the point is 0.7 from the +z wall, and that is what comes back rather than zero.
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, true);
        assert!(mesh.is_solid());

        let inside = Point3::new(0.1, -0.2, 0.3);
        assert_relative_eq!(mesh.distance_closest_to(&inside), 0.7, epsilon = 1.0e-12);
        assert_relative_eq!(
            mesh.point_closest_to(&inside),
            Point3::new(0.1, -0.2, 1.0),
            epsilon = 1.0e-12
        );

        // And the bounded projection lands on the wall rather than on the point itself, on a
        // mesh that encloses it. `PointProjection::is_inside`, always false, used to be the direct
        // witness here; it left the public API with the parry types, and the position says the
        // same thing.
        let mp = mesh.surface_closest_within(&inside, f64::MAX).unwrap();
        assert_relative_eq!(mp.sp.point, Point3::new(0.1, -0.2, 1.0), epsilon = 1.0e-12);

        // A search shorter than the wall distance finds nothing, where a solid mesh that honored
        // the flag would report the point itself at zero distance
        assert!(mesh.surface_closest_within(&inside, 0.1).is_none());
    }

    // --- A non-finite query point ------------------------------------------------------------
    //
    // The unbounded projections end in an `unwrap` on the search result, so a `NaN` or infinite
    // coordinate panics rather than returning anything. That is arguably the right behavior for a
    // caller's bad data, and it is certainly the loud one, but it is behavior nobody chose: it
    // falls out of the geometry library's implementation. Parry 0.31.1 replaces that `unwrap`
    // with a fallback that returns a projection onto face 0, so after the migration these would
    // silently return an answer for a point that has no answer. See contract 6 in
    // PARRY_MIGRATION.md; which behavior engeom wants is a decision for then, and these tests
    // exist so the change cannot pass unnoticed.

    /// Infinite rather than `NaN`, so that the tests cover both ways a coordinate can be
    /// non-finite without doubling the test count.
    fn non_finite_points() -> [Point3; 2] {
        [
            Point3::new(f64::NAN, 0.0, 0.0),
            Point3::new(f64::INFINITY, 0.0, 0.0),
        ]
    }

    #[test]
    #[should_panic]
    fn distance_closest_to_panics_on_a_nan_point() {
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, false);
        mesh.distance_closest_to(&non_finite_points()[0]);
    }

    #[test]
    #[should_panic]
    fn distance_closest_to_panics_on_an_infinite_point() {
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, false);
        mesh.distance_closest_to(&non_finite_points()[1]);
    }

    #[test]
    #[should_panic]
    fn point_closest_to_panics_on_a_nan_point() {
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, false);
        mesh.point_closest_to(&non_finite_points()[0]);
    }

    #[test]
    #[should_panic]
    fn face_closest_to_panics_on_a_nan_point() {
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, false);
        mesh.face_closest_to(&non_finite_points()[0]);
    }

    #[test]
    #[should_panic]
    fn surface_closest_to_panics_on_a_nan_point() {
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, false);
        mesh.surface_closest_to(&non_finite_points()[0]);
    }

    #[test]
    fn the_bounded_projections_return_nothing_for_a_non_finite_point() {
        // These go through the distance-limited search, which already returns an `Option`, so
        // they have somewhere to put the failure and do not panic. The split between the two
        // groups is the thing to preserve: whatever is decided for the four above, these two
        // already behave.
        let mesh = Mesh3::create_box(2.0, 2.0, 2.0, false);

        for point in non_finite_points() {
            assert!(
                mesh.surface_closest_within(&point, 1.0).is_none(),
                "surface_closest_within answered for {point:?}"
            );
            assert!(
                mesh.surface_closest_facing(&point, 1.0, 1.0, None)
                    .is_none(),
                "surface_closest_facing answered for {point:?}"
            );
        }
    }
}
