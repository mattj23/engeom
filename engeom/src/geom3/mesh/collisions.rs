//! Mesh3 collision detection and distance checks

use crate::common::ToParry;
use crate::common::hash::{HashMap, HashSet};
use crate::{Iso3, Mesh3, Result};
use parry3d_f64::query::intersection_test;
use std::cmp::PartialEq;

#[derive(Debug, Clone, PartialEq)]
enum MeshType {
    Stationary,
    Moving,
}

struct MeshItem {
    mesh: Mesh3,
    mesh_type: MeshType,
}

pub struct MeshCollisionSet {
    meshes: HashMap<usize, MeshItem>,
    exceptions: HashSet<(usize, usize)>,
}

impl Default for MeshCollisionSet {
    fn default() -> Self {
        Self::new()
    }
}

impl MeshCollisionSet {
    pub fn new() -> Self {
        Self {
            meshes: HashMap::default(),
            exceptions: HashSet::default(),
        }
    }

    pub fn add_exception(&mut self, id1: usize, id2: usize) {
        let lower = id1.min(id2);
        let upper = id1.max(id2);
        self.exceptions.insert((lower, upper));
    }

    fn skip_collision(&self, id1: usize, id2: usize) -> bool {
        let lower = id1.min(id2);
        let upper = id1.max(id2);
        self.exceptions.contains(&(lower, upper))
    }

    fn add_mesh(&mut self, mesh: Mesh3, mesh_type: MeshType) -> usize {
        let id = self.meshes.len();
        self.meshes.insert(id, MeshItem { mesh, mesh_type });

        id
    }

    pub fn add_stationary(&mut self, mesh: Mesh3) -> usize {
        self.add_mesh(mesh, MeshType::Stationary)
    }

    pub fn add_moving(&mut self, mesh: Mesh3) -> usize {
        self.add_mesh(mesh, MeshType::Moving)
    }

    /// This function will check for all collisions between the meshes in the set, according to the
    /// following rules:
    ///
    /// - Moving meshes will be checked against all meshes that don't contain an exception,
    ///   including both stationary and other moving meshes
    /// - Stationary meshes will not be checked against any other meshes, and so a collision will
    ///   only be reported if it is with a stationary mesh
    ///
    /// A collision means the two surfaces touch or pass through each other. A mesh lying wholly
    /// inside another without touching it is *not* a collision, because the surfaces never meet;
    /// a caller who needs to catch that case has to test containment separately.
    ///
    /// The order of the returned pairs, and which id of a pair comes first, come from hash
    /// iteration over the set rather than from the ids. The hasher is fixed-seed, so the result
    /// is reproducible for a given build, but it is not sorted. With `stop_at_first`, which
    /// collision each moving mesh reports is decided the same way.
    ///
    /// # Arguments
    ///
    /// * `transforms`: transforms for the moving meshes
    /// * `stop_at_first`: If true, the function will stop at the first collision found for each
    ///   moving mesh. If false, it will check all collisions.
    ///
    /// returns: Vec<(usize, usize), Global>
    ///
    /// # Examples
    ///
    /// ```
    ///
    /// ```
    pub fn check_all(
        &self,
        transforms: &[(usize, Iso3)],
        stop_at_first: bool,
    ) -> Result<Vec<(usize, usize)>> {
        // Create the fast isometry lookup:
        let lookups = self.quick_lookups(transforms)?;

        // We'll iterate through all the moving meshes (this can be parallelized later).
        // For each moving mesh, we'll iterate through all stationary meshes and then all moving
        // meshes. Whether a collision check occurs depends on the following:
        // - Is the current mesh id lower than the other mesh id?
        // - Is there an exception for the current pair of meshes?
        let mut pairs = Vec::new();

        for (&id1, mesh1) in self.meshes.iter() {
            if mesh1.mesh_type == MeshType::Stationary {
                continue;
            }

            let iso1 = &lookups[id1];

            for (&id2, mesh2) in self.meshes.iter() {
                if mesh2.mesh_type == MeshType::Moving && id1 >= id2 {
                    continue;
                }

                if self.skip_collision(id1, id2) {
                    continue;
                }

                let iso2 = &lookups[id2];

                // Check for collision
                if let Ok(check) = intersection_test(
                    &iso1.to_parry(),
                    mesh1.mesh.tri_mesh(),
                    &iso2.to_parry(),
                    mesh2.mesh.tri_mesh(),
                ) && check.intersecting
                {
                    pairs.push((id1, id2));
                    if stop_at_first {
                        break;
                    }
                }
            }
        }

        Ok(pairs)
    }

    fn quick_lookups(&self, transforms: &[(usize, Iso3)]) -> Result<Vec<Iso3>> {
        let mut lookups = vec![Iso3::identity(); self.meshes.len()];
        for &(id, iso) in transforms.iter() {
            if id >= self.meshes.len() {
                return Err(format!("Transform id {} out of bounds", id).into());
            }

            lookups[id] = iso;
        }

        Ok(lookups)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Iso3;
    use crate::geom3::Mesh3;
    use std::collections::BTreeSet;

    fn unit_box() -> Mesh3 {
        Mesh3::create_box(1.0, 1.0, 1.0, true)
    }

    /// The reported pairs as an unordered set of unordered pairs.
    ///
    /// `check_all` iterates a hash map, so both the order of the pairs and which member of a pair
    /// comes first depend on hash iteration rather than on anything about the meshes. The hasher
    /// is fixed-seed, so it is reproducible for a given build, but it is not an ordering anyone
    /// chose and it moves if the hasher does. Nothing here asserts on it.
    fn pair_set(pairs: &[(usize, usize)]) -> BTreeSet<(usize, usize)> {
        pairs.iter().map(|&(a, b)| (a.min(b), a.max(b))).collect()
    }

    #[test]
    fn collision_set() {
        let mut set = MeshCollisionSet::new();
        let mesh1 = Mesh3::create_box(1.0, 1.0, 1.0, true);
        let mesh2 = Mesh3::create_box(1.0, 1.0, 1.0, true);

        let _id1 = set.add_stationary(mesh1);
        let id2 = set.add_moving(mesh2);

        let transforms = vec![(id2, Iso3::translation(0.5, 0.5, 0.5))];

        let pairs = set.check_all(&transforms, false).unwrap();
        assert_eq!(pairs.len(), 1);
    }

    #[test]
    fn collision_set_exception_skips() {
        let mut set = MeshCollisionSet::new();
        let mesh1 = Mesh3::create_box(1.0, 1.0, 1.0, true);
        let mesh2 = Mesh3::create_box(1.0, 1.0, 1.0, true);

        let id1 = set.add_stationary(mesh1);
        let id2 = set.add_moving(mesh2);
        set.add_exception(id2, id1);

        let transforms = vec![(id2, Iso3::translation(0.5, 0.5, 0.5))];

        let pairs = set.check_all(&transforms, false).unwrap();
        assert_eq!(pairs.len(), 0);
    }

    #[test]
    fn an_enclosed_mesh_is_not_a_collision() {
        // The check is between two surfaces, so a mesh wholly inside another, touching nothing,
        // reports no collision. For a set whose purpose is clearance checking this is worth
        // stating out loud: a part swallowed by another part is not a collision here, and a
        // caller who needs that has to test containment separately.
        let mut set = MeshCollisionSet::new();
        let outer = set.add_stationary(Mesh3::create_box(10.0, 10.0, 10.0, true));
        let inner = set.add_moving(unit_box());

        let pairs = set.check_all(&[(inner, Iso3::identity())], false).unwrap();
        assert!(
            pairs.is_empty(),
            "the enclosed mesh {inner} was reported against {outer}"
        );

        // Moved until it pokes through a wall, it does collide, which shows the two meshes are
        // capable of reporting one at all
        let pairs = set
            .check_all(&[(inner, Iso3::translation(5.0, 0.0, 0.0))], false)
            .unwrap();
        assert_eq!(pair_set(&pairs), pair_set(&[(outer, inner)]));
    }

    #[test]
    fn meshes_that_meet_at_a_face_collide() {
        // Two boxes sharing a face exactly, with no overlap of their interiors. The surfaces do
        // touch, so this is a collision, which is the other side of the enclosure case.
        let mut set = MeshCollisionSet::new();
        let a = set.add_stationary(unit_box());
        let b = set.add_moving(unit_box());

        let pairs = set
            .check_all(&[(b, Iso3::translation(1.0, 0.0, 0.0))], false)
            .unwrap();
        assert_eq!(pair_set(&pairs), pair_set(&[(a, b)]));
    }

    #[test]
    fn moving_meshes_are_checked_against_each_other_and_reported_once() {
        let mut set = MeshCollisionSet::new();
        let a = set.add_moving(unit_box());
        let b = set.add_moving(unit_box());

        let pairs = set
            .check_all(&[(b, Iso3::translation(0.5, 0.0, 0.0))], false)
            .unwrap();

        // One pair, not two: the pair is skipped in the direction where the first id is the
        // higher of the two, so a moving-moving collision is not reported from both sides
        assert_eq!(pairs.len(), 1);
        assert_eq!(pair_set(&pairs), pair_set(&[(a, b)]));
    }

    #[test]
    fn stationary_meshes_are_never_checked_against_each_other() {
        // Two stationary meshes in the same place. Nothing moves, so nothing is checked, and the
        // documented rule is that a collision is only reported for a moving mesh.
        let mut set = MeshCollisionSet::new();
        set.add_stationary(unit_box());
        set.add_stationary(unit_box());

        assert!(set.check_all(&[], false).unwrap().is_empty());
    }

    #[test]
    fn stop_at_first_reports_one_collision_per_moving_mesh() {
        // Three stationary boxes all on top of each other, with two moving boxes in the same
        // place. Every pair collides, so the full check finds all six.
        let mut set = MeshCollisionSet::new();
        let stationary: Vec<usize> = (0..3).map(|_| set.add_stationary(unit_box())).collect();
        let moving: Vec<usize> = (0..2).map(|_| set.add_moving(unit_box())).collect();
        let transforms: Vec<(usize, Iso3)> =
            moving.iter().map(|&m| (m, Iso3::identity())).collect();

        let all = set.check_all(&transforms, false).unwrap();
        let mut expected = BTreeSet::new();
        for &m in &moving {
            for &s in &stationary {
                expected.insert((m.min(s), m.max(s)));
            }
        }
        expected.insert((moving[0].min(moving[1]), moving[0].max(moving[1])));
        assert_eq!(pair_set(&all), expected);

        // Stopping at the first gives one per moving mesh, not one overall. Which collision each
        // moving mesh reports comes off hash order, so only the count and the membership are
        // asserted.
        let first = set.check_all(&transforms, true).unwrap();
        assert_eq!(first.len(), moving.len());
        let reporters: BTreeSet<usize> = first.iter().map(|&(a, _)| a).collect();
        assert_eq!(reporters, moving.iter().copied().collect::<BTreeSet<_>>());
        assert!(pair_set(&first).is_subset(&expected));
    }

    #[test]
    fn a_transform_for_a_mesh_the_set_does_not_have_is_an_error() {
        let mut set = MeshCollisionSet::new();
        let id = set.add_moving(unit_box());

        assert!(set.check_all(&[(id, Iso3::identity())], false).is_ok());
        assert!(set.check_all(&[(id + 1, Iso3::identity())], false).is_err());
    }

    #[test]
    fn a_mesh_with_no_transform_is_left_where_it_is() {
        // The lookup table is filled with identities, so a moving mesh that no transform names
        // is checked in place rather than skipped.
        let mut set = MeshCollisionSet::new();
        let a = set.add_stationary(unit_box());
        let b = set.add_moving(unit_box());

        let pairs = set.check_all(&[], false).unwrap();
        assert_eq!(pair_set(&pairs), pair_set(&[(a, b)]));
    }

    #[test]
    fn collision_set_misses() {
        let mut set = MeshCollisionSet::new();
        let mesh1 = Mesh3::create_box(1.0, 1.0, 1.0, true);
        let mesh2 = Mesh3::create_box(1.0, 1.0, 1.0, true);

        let _id1 = set.add_stationary(mesh1);
        let id2 = set.add_moving(mesh2);

        let transforms = vec![(id2, Iso3::translation(2.5, 0.5, 0.5))];

        let pairs = set.check_all(&transforms, false).unwrap();
        assert_eq!(pairs.len(), 0);
    }
}
