//! Mesh3 edge structure

use super::Mesh3;
use crate::common::hash::{HashMap, HashSet};
use crate::{Point3, Result};
use std::collections::BTreeSet;

type EdgesFacesLoops = (Vec<[u32; 2]>, Vec<[u32; 3]>, Vec<Vec<u32>>);

pub struct MeshEdges<'a> {
    /// The original mesh associated with the edge structure
    mesh: &'a Mesh3,

    /// A list of edges in the mesh. Each edge consists of two indices into the `vertices` list,
    /// which are the two vertices of the edge. The order of the vertices in the edge is not
    /// the same as the order of the same two vertices in the `vertices` list.
    pub edges: Vec<[u32; 2]>,

    /// A list of the lengths of each edge in the mesh. The order of the lengths is the same as the
    /// order of the edges in the `edges` list.
    pub edge_lengths: Vec<f64>,

    /// A list of edges associated with each face. A face at index `i` in `face_edges` corresponds
    /// with the face at index `i` in `faces`. The `faces` list references the three vertices,
    /// while the `face_edges` list references the three edges of the face.
    pub face_edges: Vec<[u32; 3]>,

    /// A list of the different boundaries in the mesh. Each boundary is a list of indices into the
    /// vertices list that form a loop.
    ///
    /// The result is deterministic for a given face list: the loops are ordered by their lowest
    /// vertex index, and each loop ends at its lowest vertex index.
    pub boundary_loops: Vec<Vec<u32>>,
}

impl<'a> MeshEdges<'a> {
    pub fn mesh(&self) -> &Mesh3 {
        self.mesh
    }

    /// Get a reference to the points of the mesh.
    pub fn points(&self) -> &[Point3] {
        self.mesh.shape.vertices()
    }

    /// Get a reference to the face indices of the mesh.
    pub fn faces(&self) -> &[[u32; 3]] {
        self.mesh.shape.indices()
    }

    pub fn new(mesh: &'a Mesh3) -> Result<Self> {
        let (edges, face_edges, boundary_loops) = identify_edges(mesh.faces())?;

        let edge_lengths = edges
            .iter()
            .map(|edge| {
                let v0 = mesh.points()[edge[0] as usize];
                let v1 = mesh.points()[edge[1] as usize];
                (v1 - v0).norm()
            })
            .collect();

        Ok(Self {
            mesh,
            edges,
            edge_lengths,
            face_edges,
            boundary_loops,
        })
    }
}

impl Mesh3 {
    /// Returns `true` if the mesh is closed and consistently wound: every edge is shared by
    /// exactly two faces, which traverse it in opposite directions.
    ///
    /// Equivalently, for every directed edge `(a, b)` in the faces there is exactly one `(b, a)`,
    /// and no directed edge appears twice. A mesh with a hole, a non-manifold edge, or a face
    /// wound against its neighbors returns `false`, as does an empty mesh.
    ///
    /// A closed mesh bounds a volume, which makes it a candidate for `is_solid`. This is a
    /// topological test only: it does not detect self-intersections or faces that are wound
    /// consistently but inward.
    pub fn is_closed(&self) -> bool {
        let faces = self.faces();
        if faces.is_empty() {
            return false;
        }

        let mut directed = HashSet::with_capacity_and_hasher(faces.len() * 3, Default::default());
        for f in faces {
            for (a, b) in [(f[0], f[1]), (f[1], f[2]), (f[2], f[0])] {
                if !directed.insert((a, b)) {
                    return false;
                }
            }
        }

        directed.iter().all(|(a, b)| directed.contains(&(*b, *a)))
    }
}

/// Given an edge, return a key that can be used to identify the vertices that are connected by the
/// edge without regard to the order of the vertices.
pub fn edge_key(edge: &[u32; 2]) -> [u32; 2] {
    let x = edge[0].min(edge[1]);
    let y = edge[0].max(edge[1]);
    [x, y]
}

/// Generates a complete list of edges from the faces of a mesh, naively, and in the order that
/// the faces are presented. The edges are not deduplicated nor their direction normalized. The
/// resulting list will be 3x the length of the original faces. Elements 0-2 will be from face 0,
/// elements 3-5 will be from face 1, and so on.
pub fn naive_edges(faces: &[[u32; 3]]) -> Vec<[u32; 2]> {
    let mut edges = Vec::new();
    for face in faces {
        edges.push([face[1], face[2]]);
        edges.push([face[2], face[0]]);
        edges.push([face[0], face[1]]);
    }
    edges
}

/// Given a reference list of all edges, return a sorted list of unique edges and the number of
/// times each edge appeared in the original list.
pub fn unique_edges(all_edges: &[[u32; 2]]) -> Vec<([u32; 2], usize)> {
    let mut unique = HashMap::default();
    for edge in all_edges {
        let key = edge_key(edge);
        let count = unique.entry(key).or_insert(0);
        *count += 1;
    }

    let mut unique_count: Vec<_> = unique.into_iter().collect();
    unique_count.sort();
    unique_count
}

fn boundary_loops(boundary_map: HashMap<u32, u32>) -> Vec<Vec<u32>> {
    let mut all_loops = Vec::new();
    let mut working = Vec::new();

    // An ordered set, so that each loop starts from the lowest vertex index not yet visited. With a
    // hash set the start vertex and the order of the loops depended on the per-process hash seed,
    // so anything built on the loops (boundary-first flattening, for one) changed between runs.
    let mut queue: BTreeSet<u32> = boundary_map.keys().copied().collect();

    while !queue.is_empty() {
        if let Some(last_id) = working.last() {
            let next_id = boundary_map[last_id];
            queue.remove(&next_id);

            if *working.first().unwrap() == next_id {
                working.reverse();
                all_loops.push(working);
                working = Vec::new();
            } else {
                working.push(next_id);
            }
        } else {
            let start_id = *queue.first().unwrap();
            working.push(start_id);
        }
    }

    all_loops
}

fn identify_edges(faces: &[[u32; 3]]) -> Result<EdgesFacesLoops> {
    // The direct edges are the edges that are directly defined by the faces, kept in the same
    // order as they are defined in the faces.
    let direct_edges = naive_edges(faces);

    // We need to identify the unique edges, and put them into a sorted order where we can still
    // map from an original face's edge to the unique edge
    let unique_edge_count = unique_edges(&direct_edges);

    // Boundary edges are edges that only appear once in the mesh. Non-manifold edges are ones
    // that appear more than twice. Any non-manifold edges will cause this function to return an
    // error
    if unique_edge_count.iter().any(|(_, count)| *count > 2) {
        return Err("Non-manifold edges detected".into());
    }

    // Now we can create a mapping from the original edge to the corresponding unique edge
    let to_unique_index: HashMap<[u32; 2], usize> = unique_edge_count
        .iter()
        .enumerate()
        .map(|(i, (edge, _))| (*edge, i))
        .collect();

    // Let's remap the face edges to the unique edges and build the boundary map at the same time
    let mut boundary_map = HashMap::default();
    let mut face_edges = Vec::new();
    for face_chunk in direct_edges.chunks(3) {
        let i0 = to_unique_index[&edge_key(&face_chunk[0])];
        let i1 = to_unique_index[&edge_key(&face_chunk[1])];
        let i2 = to_unique_index[&edge_key(&face_chunk[2])];
        face_edges.push([i0 as u32, i1 as u32, i2 as u32]);

        if unique_edge_count[i0].1 == 1 {
            boundary_map.insert(face_chunk[0][0], face_chunk[0][1]);
        }
        if unique_edge_count[i1].1 == 1 {
            boundary_map.insert(face_chunk[1][0], face_chunk[1][1]);
        }
        if unique_edge_count[i2].1 == 1 {
            boundary_map.insert(face_chunk[2][0], face_chunk[2][1]);
        }
    }

    let loops = boundary_loops(boundary_map);
    let edges = unique_edge_count.iter().map(|(edge, _)| *edge).collect();

    Ok((edges, face_edges, loops))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::tests::{stanford_bun_2, stanford_bun_4};

    #[test]
    fn boundary_loops_start_at_lowest_vertex_in_order() {
        let faces = [[3, 4, 5], [0, 1, 2]];
        let (_, _, loops) = identify_edges(&faces).unwrap();
        assert_eq!(loops, vec![vec![2, 1, 0], vec![5, 4, 3]]);
    }

    #[test]
    fn boundary_loops_are_repeatable() {
        // Many separate triangles in a scrambled order. Each call builds a fresh set, which with a
        // randomly seeded hash set would produce a different loop order from one call to the next.
        let faces: Vec<[u32; 3]> = (0..40u32)
            .map(|i| (i * 17) % 40)
            .map(|i| [i * 3, i * 3 + 1, i * 3 + 2])
            .collect();

        let (_, _, first) = identify_edges(&faces).unwrap();
        assert_eq!(first.len(), 40);
        for _ in 0..20 {
            let (_, _, again) = identify_edges(&faces).unwrap();
            assert_eq!(again, first);
        }
    }

    fn without_face(mesh: &Mesh3, i: usize) -> Mesh3 {
        let mut faces = mesh.faces().to_vec();
        faces.remove(i);
        Mesh3::new(mesh.points().to_vec(), faces, false)
    }

    #[test]
    fn primitives_are_closed() {
        assert!(Mesh3::create_box(1.0, 2.0, 3.0, false).is_closed());
        assert!(Mesh3::create_sphere(1.0, 0.01).unwrap().is_closed());
    }

    /// The number of undirected edges used by exactly one face.
    fn boundary_edge_count(mesh: &Mesh3) -> usize {
        let keys: Vec<[u32; 2]> = naive_edges(mesh.faces()).iter().map(edge_key).collect();
        unique_edges(&keys).iter().filter(|(_, c)| *c == 1).count()
    }

    #[test]
    fn a_watertight_scan_is_closed() {
        // The engine blade fixture was repaired to be watertight.
        let blade = crate::tests::engine_blade();
        assert_eq!(boundary_edge_count(&blade), 0);
        assert!(blade.is_closed());
        assert!(!without_face(&blade, 1000).is_closed());
    }

    #[test]
    fn the_embedded_bunnies_have_holes() {
        // The Stanford bunny reconstructions are open at the base, so they are not closed.
        for mesh in [stanford_bun_2(), stanford_bun_4()] {
            assert!(boundary_edge_count(&mesh) > 0);
            assert!(!mesh.is_closed());
        }
    }

    #[test]
    fn removing_a_face_opens_the_mesh() {
        let mesh = Mesh3::create_sphere(1.0, 0.01).unwrap();
        assert!(!without_face(&mesh, 0).is_closed());
        assert!(!without_face(&mesh, mesh.faces().len() / 2).is_closed());
    }

    #[test]
    fn a_flipped_face_is_not_consistently_wound() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let mut faces = mesh.faces().to_vec();
        faces[3].swap(0, 1);
        assert!(!Mesh3::new(mesh.points().to_vec(), faces, false).is_closed());
    }

    #[test]
    fn a_duplicated_face_is_not_closed() {
        let mesh = Mesh3::create_box(1.0, 1.0, 1.0, false);
        let mut faces = mesh.faces().to_vec();
        faces.push(faces[0]);
        faces.push([faces[0][1], faces[0][0], faces[0][2]]);
        assert!(!Mesh3::new(mesh.points().to_vec(), faces, false).is_closed());
    }
}
