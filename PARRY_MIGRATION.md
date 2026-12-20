# The parry glam migration: surface inventory and plan

Written 2026-12-18 on branch `parry_glam_prep`, against `parry3d-f64` / `parry2d-f64` 0.25.1.

This is the standing record of what `engeom` depends on in `parry`, which of those dependencies the
glam migration disturbs, and how we intend to cross. It exists to be read before the migration
starts and checked against while it runs. It is not user documentation.

## Why this is not a routine version bump

Parry 0.26.0 replaced nalgebra with glam, through the `glamx` crate, as its public linear algebra
library. Its own changelog calls this "a major breaking change affecting almost all public APIs."
The current release is 0.31.1; 0.31.0 is yanked.

Released since 0.25.1:

| version | headline |
|---|---|
| 0.25.2, 0.25.3 | additive, `encase` feature, `Voxels` speedup |
| **0.26.0** | **nalgebra to glam** |
| 0.26.1 | `Bvh::traverse_indexed`; fixes `Bvh::optimize_incremental` determinism after deserialization |
| 0.27.0 | `glamx 0.2` (`glam 0.32`) |
| 0.28.0 | `CompositeShapeRef::project_local_point` and `..._and_get_feature` now return `Option` and take `max_dist`; `glamx 0.3` (`glam 0.33`); `Bvh::scale` requires non-zero components |
| 0.29.0 | `<Polyline as TypedCompositeShape>::PartNormalConstraints` becomes `SegmentPseudoNormals`; oriented 2D polylines |
| 0.30.0 | `simd-stable` / `simd-nightly` removed; `ContactManifold::subshape_pos1/2` no longer public fields |
| 0.30.1, 0.30.2 | fixes, including point projection on degenerate triangles reporting the point as inside |
| 0.31.0 (yanked) | sub-shape identification rework, including the ray-cast feature change below |
| 0.31.1 | `CompositeShapeRef` queries report the sub-shape index alongside the result instead of overwriting it |

What 0.26.0 removes is the set of nalgebra concepts this library is built on:

- `Point<Real>` is removed. Points and vectors are unified as `Vector`.
- `UnitVector` is removed. Normalization is no longer carried in the type.
- `Isometry` becomes `Pose`; `Rotation` becomes `Rot2` / `Rot3`; `Translation` is removed.
- `Aabb::mins` and `Aabb::maxs` become `Vector` instead of `Point`.
- parry re-exports `glamx` in place of nalgebra, so `parry3d_f64::na` goes away.

`engeom/src/geom3.rs:60-63` and `engeom/src/geom2.rs:26-29` define `Point3`, `Vector3`, `UnitVec3`,
`Iso3` and their 2D peers as nalgebra types reached **through** that re-export, and
`engeom/src/lib.rs:28-30` re-exports `parry2d`, `parry3d`, and `na` publicly. Read naively, the
migration therefore deletes the Point/Vector distinction that `CONVENTIONS.md` is organized around,
and takes `py-engeom` and every downstream consumer with it.

## The decision: nalgebra stays

`engeom` will take `nalgebra` as a direct dependency rather than inheriting it from parry. Every
public alias keeps its current meaning, the Point/Vector distinction survives, and conversion to
glam happens only where we call into parry. The migration becomes an internal refactor with no API
break.

This is not merely the conservative choice. The surface splits unevenly:

- **83 files** reference nalgebra through `na::`. Under this decision, none of them move.
- **40 files** touch parry's own API (`shape`, `query`, `partitioning`, `bounding_volume`,
  `transformation`, `utils`). These are the migration.

So the decision converts roughly two thirds of the apparent problem into no work at all. It also
keeps the numeric code (`DMatrix`, `Dyn`, `RawStorageMut` in the SVD and Levenberg-Marquardt
jacobians) untouched, which glam could not express in any case, having no dynamic matrix type.

The conversion boundary sits at the parry call, not at the type alias. Parry's changelog names
`nalgebra = { version = "0.34", features = ["convert-glam030"] }` with
`glamx = { version = "0.1", features = ["nalgebra"] }` as the bridge, and `.into()` as the
conversion. That pairing is stated for 0.26.0 only; 0.27 moved to glamx 0.2 and 0.28 to glamx 0.3,
and the changelog does not name the matching nalgebra features. Confirm the pairing for whatever
version we target before relying on it.

Two aliases are genuinely parry types rather than nalgebra ones and cannot be preserved this way:

- `Aabb2` (`engeom/src/geom2/aabb2.rs:7`) and `Aabb3` (`engeom/src/geom3.rs:79`), whose `mins` and
  `maxs` change type
- `Ray2` (`engeom/src/geom2.rs`), a public alias of `parry2d_f64::query::Ray`

Both are public. They need either a wrapper of our own or an accepted break.

## The surface

### Shapes

| item | files |
|---|---|
| `TriMesh` (3D) | `geom3/mesh.rs`, `geom3/mesh/section.rs` |
| `TriMesh` (2D) | `geom3/mesh/flat_domain.rs` |
| `TriMeshFlags` | `geom3/mesh.rs` |
| `Polyline` (2D) | `geom2/curve2.rs` (`geom2/polyline2.rs` has since been removed) |
| `Polyline` (3D) | `geom3/curve3.rs` |
| `ConvexPolygon` | `geom2/curve2.rs`, `geom2/hull.rs` |
| `Triangle` | `geom3/mesh/sampling.rs`, `geom3/mesh/voxelize.rs`, `geom3/mesh/algorithms/volumes.rs` |
| `FeatureId` | `geom3/mesh/queries.rs`, `sensors/camera/view_buffer.rs` |
| `TrianglePointLocation` | `geom3/mesh/queries.rs` |

Note that `Mesh3` holds its `TriMesh` internally because `TriMesh::new` unconditionally calls
`rebuild_bvh()`, not because engeom chose that shape. That constraint is recorded in
`geom3/point_cloud.rs`'s module doc and in `engeom/tests/kd_tree_backends.md`.

### Queries

| item | files |
|---|---|
| `Ray` | 10 sites, recounted after the `geom2` cleanup: `geom2.rs` (as the public `Ray2`), `geom3.rs`, `geom3/mesh/queries.rs`, `geom3/mesh/outline.rs`, `io/lptf3/comprehensive.rs`, `sensors/camera.rs`, `sensors/camera/pinhole.rs`, `sensors/camera/view_buffer.rs`, `sensors/laser_profile.rs`, `py-engeom/src/ray_casting.rs`. The original count of 12 listed `geom2/curve2.rs`, `geom2/line2.rs` and `geom2/polyline2.rs`, all three now clear of it, and missed `geom3/mesh/queries.rs` |
| `RayCast`, `RayIntersection` | `geom3/mesh/outline.rs`, `geom3/mesh/queries.rs`, `io/lptf3/comprehensive.rs`, `sensors/camera/view_buffer.rs`, `sensors/laser_profile.rs`, `py-engeom/src/ray_casting.rs` |
| `PointQuery` | `geom3/mesh/queries.rs`, `geom3/mesh/filtering.rs`, `geom3/mesh/voxelize.rs`, `geom3/mesh/flat_domain.rs` |
| `PointQueryWithLocation` | `geom3/mesh/queries.rs`, `geom3/mesh/flat_domain.rs`, `geom3/curve3.rs`, `geom2/curve2/queries.rs` |
| `SplitResult` | `common.rs` (re-exported publicly), `geom3/mesh.rs`, `geom2/curve2/partitioning.rs`, `py-engeom/src/mesh.rs` |
| `closest_points`, `ClosestPoints` | `geom2/curve2/queries.rs` |
| `intersection_test` | `geom3/mesh/collisions.rs` |
| `details::intersection_test_aabb_triangle` | `geom3/mesh/voxelize.rs`, `geom3/mesh/algorithms/volumes.rs` |

`geom2/curve2/partitioning.rs` imports `SplitResult` from **parry3d**, in a 2D module. Harmless
today, since the type is dimension-free, but it will read as a mistake during the migration.

### BVH

| item | files |
|---|---|
| `bvh().traverse` with `TraversalAction` and `leaf_data()` | `geom2/curve2/queries.rs:110`, `geom2/curve2/densities.rs:59`, `geom3/mesh/section.rs:385`, `geom3/mesh/flat_domain.rs:292`, `geom3/mesh/transverse.rs:449`. `geom2/polyline2.rs:120` was the sixth and has been removed |
| `bvh().find_best` with a lower-bound heuristic | `geom3/mesh/queries.rs:135` |

`Qbvh` became `Bvh` back in 0.22.0-beta.0, which also removed the `*Visitor` structures in favour of
`traverse`, `search_best`, `leaves`, and `leaf_pairs`. The changelog does not mention `find_best`,
`leaf_data`, or `TraversalAction` at all after that point, so the names we call may already differ
from the current ones. Check the source, not the changelog, for these.

### Bounding volumes and transformation

| item | files |
|---|---|
| `Aabb` | `geom2/aabb2.rs` and `geom3.rs` as public aliases, plus `geom2/curve2.rs`, `geom3/mesh.rs`, `geom3/mesh/voxelize.rs` |
| `BoundingVolume` | `geom2/boundary2.rs`, `geom2/curve_group2.rs`, `geom3/curve_group3.rs`, `py-engeom/src/bounding.rs` |
| `transformation::convex_hull_idx` (2D) | `geom2/hull.rs` |
| `transformation::convex_hull` (2D) | `geom3/align3/mesh.rs:518` |
| `transformation::convex_hull` (3D) | `geom3/mesh.rs:852` |

### utils, which is the cheapest thing to drop

Seven files import `parry3d_f64::utils::hashmap::HashMap` or `utils::hashset::HashSet`:
`common/voxel_grid.rs`, `geom3/half_edge3/repair.rs`, `geom3/mesh/nav_structure.rs`,
`geom3/mesh/voxelize.rs`, `raster2/raster_mask.rs`, `raster3/marching_cubes.rs`,
`raster3/sparse_grid.rs`.

None is a geometric dependency. With `enhanced-determinism` off, which is our configuration since
`engeom/Cargo.toml:30-31` enables only `serde-serialize`, parry's aliases resolve to:

```rust
pub type HashMap<K, V> = hashbrown::hash_map::HashMap<K, V, foldhash::fast::FixedState>;
pub type HashSet<K>    = hashbrown::hash_set::HashSet<K, foldhash::fast::FixedState>;
```

So we are already using hashbrown; parry is only the path we reach it by. `hashbrown` 0.16.0 and
`foldhash` 0.2.0 are both already in the tree as parry dependencies, and `hashbrown` 0.15.4 arrives
separately through `spade`.

Note which `foldhash` state parry names. `hashbrown`'s own default hasher is **randomly** seeded:
`DefaultHashBuilder` wraps `foldhash::fast::RandomState` (`hashbrown-0.16.0/src/hasher.rs`). Parry
names `FixedState` instead, so standardizing on a bare `hashbrown::HashMap` would quietly drop the
determinism these seven sites have. The hasher has to be named explicitly, which means `foldhash`
becomes a direct dependency rather than something inherited.

The awkwardness shows in how these sites construct the container. Because the hasher type is not
nameable without a `foldhash` dependency of our own, all seven files do
`use faer::prelude::default;` and then `HashMap::with_hasher(default())`. Each is therefore coupled
to both parry and faer to get one hash map.

**What matters in the swap is the hasher, not the container.** `foldhash::fast::FixedState` is a
fixed seed, where `std::collections`' default is randomized per process. Iteration order is
therefore reproducible across runs of a given build, and a naive move to `std::collections` would
expose any site that leans on it.

Auditing the seven:

**Four are safe.** `voxelize.rs:198-199` collects into a `Vec` and `sort_unstable_by_key`.
`sparse_grid.rs:360-362` sorts inside `block_keys()`, whose doc comment states that calling it more
than once retains the result. `marching_cubes.rs:97` consumes that already-sorted output.
`voxel_grid.rs:64` only ever calls `contains_key` and `insert`, and never iterates.

**One is reproducible rather than order-independent.** `repair.rs:439` iterates keys and ranks faces
within each key deterministically, by quality then face index, but cross-key order can still decide
which face is dropped when one face is shared between two non-manifold edges.

**Two depend on hash order for their output.** `nav_structure.rs:266` is described below.
`RasterMask::triangle_structure` (`raster_mask.rs:704-715`) builds its vertices from `iter_true()`,
which is a deterministic raster scan, but then emits faces with `for (p, i) in by_index.iter()`, so
the face order of every mesh it generates comes off hash iteration. Face order is not geometry, so
the mesh is equally correct either way, but it is not reproducible across a hasher change and
nothing documents that.

### `MeshNav::boundary_loops` is nondeterministic, and FixedState is hiding it

`geom3/mesh/nav_structure.rs:255-293` builds

```rust
let mut queue: HashSet<u32> = edge_map.keys().copied().collect();
```

and then picks each loop's start with `let start_id = *queue.iter().next().unwrap();`
(`nav_structure.rs:280`). Both the order of the returned loops and the start vertex of each come
straight off hash iteration.

This is the same defect that the `deterministic_boundary_loops` work fixed in the other
implementation. `MeshEdges::boundary_loops` (`geom3/mesh/edges.rs:139`) now builds

```rust
let mut queue: BTreeSet<u32> = boundary_map.keys().copied().collect();
```

with the comment at `edges.rs:143-146`, "An ordered set, so that each loop starts from the lowest
vertex index not yet visited," and is covered by `boundary_loops_start_at_lowest_vertex_in_order`
and `boundary_loops_are_repeatable` (`edges.rs:224,231`). `MeshNav` never received the fix.

It is masked today: `FixedState` makes the order reproducible for a given build, so the existing
test at `nav_structure.rs:507` passes consistently. It would change under a different `hashbrown`
version, a different `foldhash` version, or any change of hasher, including the one this migration
performs. The fix is `edges.rs`'s: a `BTreeSet`, and a test asserting the documented order.

## The contracts that would break silently

These are behaviors `engeom` reads today without asserting anything about. A change in any of them
compiles and returns wrong geometry. The first five came out of the surface inventory; 6 and 7 were
found later, while writing the coverage, and are noted as such.

### 1. The back face ray encoding

`geom3/mesh/queries.rs:319-326` and `sensors/camera/view_buffer.rs:209-216` both contain the same
comment, "a trimesh reports a back face by offsetting the index by the face count," and both undo
the offset by subtracting the face count.

Parry 0.31.0 changed this. Its changelog: "Query results now report the feature of the sub-shape
they hit rather than one encoding that sub-shape's index: a `TriMesh` ray-cast reports the
triangle's own face, and the triangle itself is the result's `subshape`." `TriMesh::is_backface` and
`TriMesh::triangle_normal` changed with it. The changelog does not give the old or new formula, so
the source is the authority.

Expected consequence, to be confirmed against the source rather than assumed: if the new behavior
never reports an index above the face count, then `feature >= face_count` is never true, the
subtraction never fires, `view_buffer.rs` reports every hit as a front face, and `queries.rs` keeps
returning a correct index by accident. That asymmetry is what makes this worth testing on the mesh
side: the camera path would have a loud symptom and the mesh path none.

Coverage today is uneven. `view_buffer.rs` tests it well
(`view_buffer.rs:719-740, 986, 1245` assert front and back hits and that the reported face stays in
range).

`Mesh3::cast_ray` had two tests, which an earlier draft of this document missed. Both were anchored
on parry rather than on engeom, so the gap was real even though the tests existed:
`cast_rays_agree_with_parry_on_bunny` cast the same rays again through
`mesh.tri_mesh().cast_local_ray` and asserted the two agreed, which checks parry against itself and
says nothing once parry changes, and `cast_ray_from_inside_reports_the_back_face` read
`tri_mesh().triangle(face).center()`. Both are now written against `points()` and `faces()` instead,
alongside front-and-back, six-wall, and batch-agreement tests that check the point a ray reaches at
the reported distance lies on the reported face.

### 2. Location and barycentric conventions

Two conventions, both read positionally out of a tuple.

In 2D and 3D polylines, `project_local_point_and_get_location` returns
`(edge_index, SegmentPointLocation)`, and we take `barycentric_coordinates()[1]` as the fraction
along the edge: `geom2/curve2/queries.rs:20-28`, `geom3/curve3.rs:243,265`.

On a triangle mesh it returns `(tri_id, TrianglePointLocation)`, and we take
`barycentric_coordinates()` as `[u, v, w]` against the face's `a, b, c`:
`geom3/mesh/queries.rs:107`, and `Mesh3::at_barycentric` at `queries.rs:49`.

The changelog never mentions `SegmentPointLocation`, `TrianglePointLocation`, or
`barycentric_coordinates`, which means the migration gets no warning from it either way.

The two halves were not equally exposed. On the mesh side the convention was already covered
without reaching into parry: `surface_closest_to_matches_brute_force_on_bunny` feeds the
barycentric coordinates it reports back through `Mesh3::at_barycentric`, which uses engeom's own
`barycentric_point`, and asserts the same point comes out, so a reordering of the coordinates fails
there. `at_barycentric_matches_face_vertices_and_center` pins `[u, v, w]` against `a, b, c`
directly; its one reach into parry, for the expected face normal, is now a cross product over
`points()` instead, which also pins engeom's winding convention to the normal it expects.

The curve side had nothing. `Curve2::at_closest_to_point` and `Curve3::at_closest_to_point` are now
covered by `at_closest_to_point_measures_its_fraction_from_the_preceding_vertex`, on a curve whose
edges have deliberately different lengths so an index, a fraction and a length cannot be confused,
and by `at_closest_to_point_agrees_with_at_length_around_a_closed_curve`, which round-trips stations
through `at_length` at points chosen to stay off the vertices.

### 3. `is_solid`, which does nothing

Threaded into every `project_local_point_and_get_location` call in `geom3/mesh/queries.rs` and
never tested as a behavior. Parry documents it as controlling
whether a point inside a closed shape projects to itself or to the surface, and it sets
`PointProjection::is_inside`. 0.30.2 fixed "point projection on degenerate triangles reporting the
point as inside," which is evidence this area moves.

**Measured: the flag changes nothing.** On a 2x2x2 box, a point at `(0.1, -0.2, 0.3)` gives
identical answers from `distance_closest_to` (0.7), `point_closest_to`, `face_closest_to`,
`surface_closest_to`, `surface_closest_within` and `surface_closest_facing` whether or not the
mesh was built solid, and the projection reported `is_inside: false` either way. Parry's own
`contains_local_point` returns false at the center of that box.

`is_inside` is no longer observable from engeom: the two bounded projections used to hand out
parry's `PointProjection` and now return a `MeshSurfPoint`, which has no such field because the
field is structurally always false. What the test asserts instead is that the bounded projection
lands on the wall rather than on the point, which says the same thing. When the flag is fixed, the
question "is this point inside" wants a query of its own rather than a field on a projection.

Two independent reasons, both of which have to be fixed for the documented behavior to appear:

1. A `TriMesh` sets `is_inside` only inside `if let Some(..) = self.pseudo_normals_if_oriented()`,
   which needs `TriMeshFlags::ORIENTED`. Engeom never sets it. Note that only
   `Mesh3::new_with_options` builds its shape through `TriMesh::with_flags` at all; `Mesh3::new`,
   `from_trimesh` and `from_data` call `TriMesh::new`, and `from_data` is the path every file
   loader and every `create_*` primitive takes. A fix has to cover all four.
2. Even with the flag set, parry leaves the projection on the surface and only sets `is_inside`.
   The caller is expected to interpret it. `distance_closest_to` computes
   `dist(&point, &projection.point)` and never reads it, so the query layer here needs its own
   change too.

The second reason is why the fix is not a one-line flag. The third consideration is what the flag
would then *mean*. `ORIENTED` is an unvalidated assertion: parry computes pseudo-normals and checks
nothing, and the inside test is `(point - projection).dot(pseudo_normal) <= 0.0`, which asks
whether the point is behind the surface *locally*. On a closed, outward-wound mesh that is
containment. Measured on meshes that are not, with the flag set:

| mesh | query point | `is_inside` |
|---|---|---|
| box, +z wall removed | center | true |
| box, +z wall removed | `(0, 0, 1.1)`, outside, above the hole | true |
| box, +z wall removed | `(3, 0, 0)`, far outside | false |
| one flat square | 0.5 above it | false |
| one flat square | 0.5 below it | true |
| box, winding inverted | center | false |
| box, winding inverted | `(3, 0, 0)` | true |

So on an open mesh it is a half-space test, and a point outside an opening reads as inside. Most of
what engeom is given is scan data, which is open. Deciding what `is_solid` promises on such a mesh
is the substance of the fix, not the flag.

**Nothing here changes in parry 0.31.1.** Checked against the source rather than the changelog,
which does not mention it: `compute_pseudo_normals` differs only in glam syntax, including the
`edges_multiplicity` count that both versions compute and never read, so a boundary edge with one
incident face is still treated like any other; the inside test and its `pseudo_normals_if_oriented`
guard are unchanged; the projection point is still left on the surface; and
`TriMesh::contains_local_point` is identical apart from its signature. Waiting for a newer parry
does not fix this, and migrating does not disturb it.

**Decided: pin the current behavior, fix after the migration.** The suite states what the library
really does, so the migration is measured against the truth rather than against the documentation.
`is_solid_makes_no_difference_to_any_query` compares every query under both settings, and
`a_point_inside_a_solid_mesh_is_reported_at_its_distance_to_the_wall` states what happens instead.
When the fix lands, both tests are expected to change, which is the point of them.

Unrelated but adjacent: parry 0.29.0 gave 2D polylines their own `ORIENTED` flag, and
`Polyline::contains_local_point` now uses the same pseudo-normal test when it is set. `Curve2` is
built on `Polyline`, so a real containment test becomes available in 2D after the migration where
there is none today.

### 4. Convex hull winding

Parry has documented 2D convex hull output as counter-clockwise since 0.8.0, and three sites depend
on it:

- `geom2/hull.rs` calls `convex_hull_idx` and returns indices
- `geom3/align3/mesh.rs:518` calls the 2D `convex_hull` and takes the mean of the returned points
- `geom3/mesh.rs:852` calls the 3D `transformation::convex_hull` and builds a `Mesh3` from the
  vertices and faces it returns

Note that `RasterMask::convex_hull` is a separate function and accounts for most apparent
`convex_hull` hits in the tree; only the three sites above reach parry, and `convex_hull_2d` is a
direct wrapper around `convex_hull_idx` rather than an implementation of its own.

Three consumers read the 2D winding rather than only the set of points. `point_order_direction`
(`geom2/hull.rs:103`) and the copy of its logic inside `Curve2::from_points_ccw`
(`geom2/curve2.rs:338`) both recover a sequence's direction by summing the signs of consecutive
hull index differences, which inverts if the hull comes back the other way round, and
`BallPivotStart::StartOnConvex` (`geom2/hull.rs:178`) rotates the first hull edge by a quarter turn
to get a direction pointing out of the hull. `align3/mesh.rs:518` is the exception: it takes the
mean of the hull's points, so its order does not matter there at all.

Measured by reversing `convex_hull_2d`'s output and running the suite: before this branch, six
tests failed, and only two of them were not about the hull at all,
`airfoil2::geometry::side_orientation_ccw` and `..._cw`. So the 2D winding was guarded, but
indirectly and at a distance from its cause. The 3D winding was not guarded at all: inverting the
face order `Mesh3::convex_hull` builds its mesh from failed nothing in the suite, which is the
inside-out hull this contract is about. It now fails `convex_hull_faces_are_wound_outward`, which
checks each face's winding normal against the direction out of the hull's interior.

### 5. `SplitResult`

Publicly re-exported from `engeom/src/common.rs` and matched on in `geom3/mesh.rs`,
`geom2/curve2/partitioning.rs`, and `py-engeom/src/mesh.rs`. The changelog does not name it after
0.12.1, but 0.28.0 and 0.30.2 both carry fixes to the mesh-plane intersection code behind it,
including `TriMesh::intersection_with_local_plane` looping forever on degenerate adjacency.

Only `Mesh3::split` is exposed to the behavior: `Curve2::partition_by` constructs its own
`SplitResult` from its own crossing counts (`partitioning.rs:335-337`) and takes nothing but the
type from parry. The three variants were already covered on a box; what was missing and is now
tested is what the pieces are made of, that every original vertex survives into the piece its side
names and every other point of either piece lies on the cutting plane, and the case of a plane
lying on a face of the mesh, which comes back whole on the side the rest of the mesh is on rather
than as a pair.

### 6. A non-finite query point stops panicking

Not in the original inventory; found while reading 0.31.1's source for contract 3. In 0.25.1,
`TriMesh::project_local_point_and_get_location` ends in `.unwrap()`. In 0.31.1 it is

```rust
.unwrap_or((
    PointProjection::new(false, point),
    (0, TrianglePointLocation::OnVertex(0)),
))
```

with the comment that there is no candidate when the point or the shape is not finite. So a `NaN`
or infinite point passed to `distance_closest_to`, `face_closest_to`, `point_closest_to` or
`surface_closest_to` panics today and would silently come back as a projection onto face 0 after
the migration. `Polyline` and `Compound` gained the same fallback.

Which behavior engeom wants is a real decision: a panic on a `NaN` coordinate is a loud bug report
from a caller's bad data, and a silent projection onto face 0 is not. Pin the panic now so the
change is caught, and decide then.

Measured on 0.25.1, with both a `NaN` and an infinite coordinate, which behave alike:

| Entry point | Today |
|---|---|
| `Mesh3::distance_closest_to` | panics |
| `Mesh3::point_closest_to` | panics |
| `Mesh3::face_closest_to` | panics |
| `Mesh3::surface_closest_to` | panics |
| `Mesh3::surface_closest_within` | `None` |
| `Mesh3::surface_closest_facing` | `None` |
| `Curve2::dist_to_point`, `Curve2::at_closest_to_point` | panics |
| `Curve3::dist_to_point`, `Curve3::at_closest_to_point` | panics |

The split is the thing to preserve. The two bounded projections go through the distance-limited
search, which already returns an `Option`, so they have somewhere to put the failure and behave
sanely today; whatever is decided for the unbounded four should not disturb them. Pinned.

### 7. `ClosestPoints` has two arms that never fire

Also not in the original inventory; found while writing coverage for `geom2/curve2/queries.rs`.
`Curve2::distance_to_other` asks `closest_points` for the nearest pair with a margin of
`f64::MAX`, then matches three ways:

```rust
match pair {
    ClosestPoints::Disjoint => Ok(f64::MAX),
    ClosestPoints::Intersecting => Ok(0.0),
    ClosestPoints::WithinMargin(a, b) => Ok(dist(&a, &b)),
}
```

Measured on 0.25.1 against a closed unit square: every pair tried comes back as
`WithinMargin`, including a curve clear of it, one wholly inside it, one touching its edge, one
crossing clean through it, one sharing a single vertex, one overlapping along an edge, and the
same curve twice. Neither `Disjoint` nor `Intersecting` was reachable, which is what the margin
means: nothing is ever outside `f64::MAX`.

Two things follow. First, the `Disjoint` arm's `f64::MAX` is the dangerous one, because it is not
an error, it is an absurd distance that a caller would carry forward: if a later parry starts
reporting `Disjoint` under some internal condition, the failure is silent. Second, a crossing pair
comes back near zero rather than at zero (1.1e-16 for the case tested), so the `Intersecting` arm
becoming live would change `distance_to_other` from a small number to a bit-for-bit zero. Only the
first direction hurts.

`distance_to_other` has no callers anywhere in the workspace, so this is a contract on the public
API rather than on anything engeom does with it.

### 8. A defect found on the way, now fixed

Not a parry contract, but found while writing coverage for `geom2/curve2/densities.rs` and
recorded here because it is the kind of thing this exercise is for.

`y_dist`, behind `Curve2::directional_density`, clips each edge of the curve to a vertical band.
It clipped the first endpoint against the band's near wall and the second against its far wall,
whichever side each was actually outside on. For an edge entering the band from beyond the far
wall, that measured a span the edge never covered: a single edge from (1.6, 0) to (0.8, 1) in the
band from x = 0.5 to x = 1.5 reported 0.375 where the answer is 0.875. Each end is now clipped
against the wall it is actually past. `directional_density` has no callers in the workspace, so
nothing downstream moved.

## How the tests are written

Every test added in preparation asserts only on `engeom`'s own API and never names a parry type, a
`TrianglePointLocation`, or a `FeatureId`. A test that reaches into parry is not an oracle, because
the migration will rewrite it along with the code it tests.

Tests live in-module under `#[cfg(test)]`, matching the rest of the crate. Fixtures come from
`engeom/src/lib.rs` (`stanford_bun_2/3/4`, `engine_blade`, `airfoil_curve`) and seeded generators
from `engeom/src/common/random_geometry.rs`.

A small number of existing tests did reach into parry, for instance the two in
`geom3/mesh/queries.rs` matching on `TrianglePointLocation`. They were revisited during the
migration: the two bounded projections stopped returning parry's types, so the face/edge/vertex
distinction those tests asserted is now read off the barycentric coordinates the projection carries,
which is engeom's own data.

## Order of work

Two pieces come out of this branch and land on `develop` first, because neither depends on the
migration and both are worth having whether or not it happens:

1. **Fix `MeshNav::boundary_loops`** (`develop`). A bug today, and the same defect class PR #28
   already fixed in `MeshEdges`. Leaving it on a long-lived branch means `develop` and `main` carry
   it for that whole time.
2. **Standardize every hash container in `engeom/src` on hashbrown** (`develop`), naming
   `foldhash::fast::FixedState` explicitly. 24 files: 17 reach std's types, 6 reach parry's, and
   `raster3/marching_cubes.rs` reaches both. This decouples seven files from parry and from the
   `use faer::prelude::default` idiom, shrinking the migration from 40 files to 33 before it starts.
   Must follow the fix above, so it lands on code whose determinism no longer depends on the hasher.

Then, back on this branch:

3. This document.
4. Contracts 1 through 7 above, each tested in the module that owns it. Done. Contract 3 is
   pinned as it stands rather than fixed, by decision, and is to be revisited after the
   migration.
5. The modules that are both parry-dependent and thinly tested, worst first. Done. What happened
   to each:

   - `geom2/polyline2.rs` turned out to be removable and is gone, along with
     `geom2::intersect_rays`, which it was the last caller of. Its coverage of the bounding volume
     traversal moved to `Curve2::intersections_with_line`, the live replacement.
   - `geom3/curve3.rs`: what the type reads out of its polyline. `Curve3::line`, a parry
     `Polyline` handed out of the public API with no consumers, was removed.
   - `geom2/curve2/queries.rs`: `dist_to_point` and `distance_to_other`, the latter yielding
     contract 7.
   - `geom2/curve2/densities.rs`: the traversal, and a defect in `y_dist`'s clipping that it
     turned up (see below).
   - `geom3/mesh/collisions.rs`: what `intersection_test` counts as a collision. An enclosed mesh
     is not one, which is now stated in the method's own documentation.
   - `geom3/mesh/outline.rs`: which edges are drawn, and the occlusion test. The module had no
     tests of its own, but `geom3/mesh.rs` already held nine covering the perspective path, so
     three of the tests first written here were duplicates and were dropped.
   - The `geom3.rs` / `geom2.rs` aliases and `Aabb`: smaller than the line counts suggest. Five of
     `geom3.rs`'s seven parry lines and five of `geom2.rs`'s six are nalgebra types reached
     through parry's re-export, which do not move under the keep-nalgebra decision. What moves is
     `Aabb3`, `Aabb2`, `Ray2`, `Ray` and the `From<&SurfacePoint3> for Ray` impl.

   Two other parry surfaces were found off the list and covered with it: `Curve2::make_hull`,
   which returns a parry `ConvexPolygon` and is the only such return with a live consumer
   (`py-engeom` unwraps it for `Curve2.make_hull()`), and `geom2::hull::farthest_pair_indices`,
   which took a `ConvexPolygon`, had no consumers at all, and was removed.
6. Only then the version bump, the nalgebra bridge, and the conversion shims.

The branch stays on 0.25.1 through step 5, and is merged from `develop` as that moves.

## What each contract did when it crossed

Written after the bump to 0.31.1 landed, from what the suite actually reported. The whole set
passed with no assertion changed: 2307 engeom lib tests and 235 doctests, the same counts as on
0.25.1.

### 1. The back face ray encoding: changed, as predicted

`RayIntersection` now carries `subshape`, which for a `TriMesh` is the triangle that was struck
from either side, and `feature` reports the triangle's own face: `Face(0)` for the front and
`Face(1)` for the back (`ray_triangle.rs:105`, `fid = if d < 0.0 { 0 } else { 1 }`). Both call
sites lost their face-count arithmetic. The predicted asymmetry was real: `Mesh3::cast_ray` would
have kept returning correct indices by accident, while `view_buffer.rs` would have reported every
hit as a front face.

### 2 through 5: no change

Nothing in the bounding volume traversal, the split, the barycentric reporting or the point query
locations behaved differently. The BVH API survived intact, as the pre-planning reading found.

### 6. The non-finite query point: changed, and the panic was restored

The eight `#[should_panic]` tests were the only failures the bump produced. parry no longer
unwraps, so a `NaN` or infinite query point silently projected onto whichever element the search
reached first. `common::points::finite_query_point` now reads the point at engeom's own entry
points (`Mesh3::distance_closest_to`, `point_closest_to`, `face_closest_to`, `surface_closest_to`,
`Curve2::dist_to_point`, `at_closest_to_point`, and the `Curve3` pair) and panics on a non-finite
coordinate, which keeps the old behavior. Whether a panic is the right long-term answer is a
separate question, deliberately not taken here. The two bounded projections still return `None`.

### 7. `ClosestPoints`: no change

Still the same three variants, and `Disjoint` still carries no distance.

## Other findings from the bump

- **The 2D hull keeps its name.** `convex_hull` / `convex_hull_idx` were not renamed out from
  under us: parry 0.31.1 re-exports `convex_hull2 as convex_hull` under `dim2`
  (`transformation/mod.rs:6`), so `geom3/align3/mesh.rs` needed no change. The planned rename was
  unnecessary.
- **`intersection_test` returns a struct.** It answers `ShapeIntersection { intersecting,
  subshape1, subshape2 }` rather than a bare `bool`. `geom3/mesh/collisions.rs` reads
  `.intersecting` and behaves as before; the two sub-shape ids are new information nothing uses
  yet.
- **The degeneracy threshold for a face normal moved.** `Triangle::normal()` is now
  `scaled_normal().try_normalize()`, where it used to compare the scaled normal's norm against
  `DEFAULT_EPSILON`. glam's `try_normalize` rejects only a zero or non-finite length, so parry now
  accepts normals for triangles it used to reject. Nothing in the suite noticed, because the
  degenerate fixtures are degenerate to the bit. Note that `engeom` separately has
  `compute_face_normal`, whose test is scale-invariant on the sine rather than absolute on the
  norm; the two now disagree in a narrow band. `Mesh3::face_normal` deliberately still delegates to
  parry so that this bump changed no behavior, but which of the two the crate should use is an open
  question.
- **The conversions hid the type change, as intended.** Once the shim had real bodies, the files
  that still failed to compile were the ones the shim had not been routed through, which is a
  direct measure of what increment 2 missed: the `Triangle` accessors in `mesh/filtering.rs`,
  `mesh/sampling.rs` and `mesh/transverse.rs`, which read `tri.a/b/c` and `tri.normal()` and
  type-checked on 0.25.1 because those were nalgebra types. They now go through two new `Mesh3`
  accessors, `face_points` and `face_normal`, which is where they belonged anyway.
- **parry no longer takes query points by reference.** `project_local_point*`,
  `contains_local_point`, `cast_ray`, `scaled` and `local_split` take the glam vector by value, so
  about a dozen call sites lost an `&`. Mechanical, and the compiler finds all of them.
- **`Curve2::make_hull` is the last parry type in the public API.** It still returns a parry
  `ConvexPolygon`, so `py-engeom/src/geom2.rs` and two tests in `geom2/curve2.rs` convert its
  points back through the shim. It wants the same treatment the bounded projections got.
- **Duplicate dependencies.** One nalgebra of ours (0.34.1), but `imageproc 0.25` pulls 0.32.6,
  which predates this work. One bytemuck. Two hashbrowns: ours and parry's are both 0.17.2, but
  parry's own `spade 2.15.1` pulls 0.16.1, which we cannot pin away. Three simbas, none of whose
  types cross the boundary.

## What increment 4 took back

py-engeom was the stated target, but it was not the only consumer reaching past engeom into parry
for a ray cast: `sensors/laser_profile.rs` and `sensors/camera/view_buffer.rs` did the same at five
production sites between them, wanting some mixture of a pose, a normal, which side was struck, and
a bare "is anything in the way" test. `Mesh3::cast_ray` offered only the last of those, locally, as
a `(f64, u32)` tuple.

`Mesh3` now answers a ray with a `MeshRayHit` carrying `t`, `face_index`, `backface` and `normal`,
the same way a projection answers with a `MeshSurfPoint`. Three methods share it: `cast_ray`,
`cast_ray_t` for the cheaper traversal that computes no normal, and the parallel `cast_rays`. All
three take a `Ray3` rather than an origin and a unit direction, because `laser_profile`'s witness
ray uses the direction's length as its scale (anything struck before `t = 1` is between the two
points), which a unit direction cannot express. All three take `Option<&Iso3>`, matching
`surface_closest_facing`.

The normal follows parry's convention, which every one of the five callers already wanted: it is
the normal of the side that was struck, so it opposes the ray, and a back face hit reports the
face's own normal negated.

`Curve2::make_hull` returns `Option<Vec<Point2>>`, the hull's own points wound counter-clockwise.
Nothing used the `ConvexPolygon` it used to return beyond `points()`.

Together these leave **no parry reference anywhere in `py-engeom`**, which no longer depends on
either parry crate, and none in `engeom/src/sensors`.

Two things the increment exposed rather than fixed:

- **`cast_ray_from_inside_reports_the_back_face` could not see a back face.** The old signature
  reported only a distance and a face index, so the test that named the back face had to settle for
  checking that the face was one of the box's `+x` pair. It now asserts `backface` and the
  direction of the reported normal, which is the first direct coverage contract 1 has on the mesh
  side.
- **`Mesh3::tri_mesh()` has no consumers outside the crate.** The plan called it the migration's one
  real public API break, since it now hands out a glam-based `TriMesh`. It could instead become
  `pub(crate)`, trading a silent type change for an explicit removal. That is a deliberate public
  API decision and is left open.

## The benchmark comparison, and why it did not answer the question

glam is SIMD-oriented where the conversion shim is componentwise, so the plan called for measuring
`kd_tree`, `view_buffer` and `mesh_decimate` across the bump rather than assuming the boundary cost
was free. The run does not support a conclusion finer than "no large regression."

`kd_tree` is the control, though not by design: its source and its benchmark are byte-identical
either side of the bump, and nothing in its path converts anything. It therefore cannot have
changed. It reported swings from 28% faster to 37% slower across its fourteen groups, which sets
the noise floor for this machine at roughly that, and invalidates any reading inside that band.
Two unrelated processes were using three cores for the whole run.

What can be said: no benchmark regressed consistently. `view_buffer`, the ray-cast hot path the
backface rework sits in, reported no change on both of its groups. `mesh_decimate` reported no
change or small improvements on all seven, including an 12% improvement on `half_edge_round_trip`
that is as likely to be noise as anything else.

Getting a real number needs a quiet machine and interleaved before-and-after runs rather than two
passes separated in time. Worth doing before anyone claims the shim is free; not worth blocking the
migration on.

## What else 0.31 is carrying: a survey of the parts engeom does not use

Taken after increment 4, against the unpacked 0.31.1 sources in both dimensions rather than the
changelog, and asking one question: now that the version is current, which parts of `engeom` could
parry do instead? For reference, what the crate imports today is a narrow slice. `TriMesh`,
`Polyline`, `ConvexPolygon`, `Triangle`, the point and ray query traits, `intersection_test`,
`closest_points`, `SplitResult`, `convex_hull` and the `Bvh` traversal, and nothing else.

### Six things parry could replace, worst value last

**`query::distance` for `Curve2::distance_to_other`** (`geom2/curve2/queries.rs:140`). That call
goes through `closest_points` with a margin of `f64::MAX` and matches three arms, answering
`f64::MAX` on `Disjoint`. 0.31 has `query::distance`, which answers
`ShapeDistance { distance, subshape1, subshape2 }`: one number, no sentinel, and the two segments
the distance was measured between. This dissolves contract 7 and the `f64::MAX` arm instead of
deciding them, which makes it the cheapest thing on the increment 5 list.

**`RayCullingMode` for the camera's backface handling** (`sensors/camera/view_buffer.rs:435`). New
in 0.31: `TriMesh::cast_ray_with_culling(pose, ray, max_t, IgnoreBackfaces | IgnoreFrontfaces)`,
which skips the unwanted side inside the BVH traversal rather than filtering the result afterward.
`ViewBuffer::face_mask_usable(.., allow_backface: false)` records whatever the nearest hit was and
then drops the pixel if it was a back face, so a front face standing behind it is never seen.
Culling would return that front face instead. That is a change in what the query means rather than
an optimization, so it is a decision and not a cleanup, but it is the first release in which parry
has offered the choice at all. `sensors/laser_profile.rs` is in the same position.

**2D containment, where engeom has none.** Nothing in the crate answers whether a point is inside a
closed `Curve2`: `CurvePartitioner2::is_pos` is implemented for `Aabb2`, `Line2` and `Circle2` only.
0.31 offers three paths. `PolylineFlags::ORIENTED` plus `contains_local_point` is pseudo-normal
based and runs through the BVH, needing closed and consistently oriented input.
`project_local_point_assuming_solid_interior_ccw` assumes a counter-clockwise closed loop, which
`Curve2::from_points_ccw` already arranges. `utils::point_in_poly2d` is a linear crossing test with
no preconditions at all. `Curve2` already owns a `Polyline`, so the first path is a change to its
constructor. The recommendation, when increment 5 reaches this: the `ORIENTED` flag, with
`point_in_poly2d` as the fallback for a curve that fails its preconditions.

**`ShapeIntersection`'s subshapes for `MeshCollisionSet`** (`geom3/mesh/collisions.rs`). The bump
already forced reading `.intersecting` off that struct. It also carries `subshape1` and
`subshape2`, so a collision could report the two triangles that touched rather than only the pair
of mesh ids. Separately, `Bvh::from_leaves` is now usable as a standalone broad phase over the
all-pairs loop in `check_all`, and 0.31 added BVH-against-BVH traversal for pair finding. The sets
this type is built for are small, so that second part wants a measurement before it wants code.

**`TriMesh::update_vertices` for `Mesh3::offset_points_copy`** (`geom3/mesh.rs:880`). That method
goes through `Mesh3::new`, which copies the face buffer and rebuilds the BVH for an operation that
only moves vertices. `update_vertices` refits the tree in place and recomputes the pseudo-normals.
`transform_in_place` already takes the equivalent path through `transform_vertices`, so this is the
one vertex-moving method on `Mesh3` that does not.

**The reason `section.rs` exists is now stale.** Its module doc says it avoids parry's own
implementation "because that implementation can become stuck in an infinite loop under certain
conditions." Diffed against 0.25.1, the loop in `intersection_with_local_plane` gained an explicit
guard that breaks the walk when it reaches an already-visited index. `section.rs` should stay: it
produces a per-face `TriIntr` record, chained `CurveGroup3` output and a `PlanarMap`, where parry
answers with a bare `Polyline`. But the justification in the doc is no longer true and should be
rewritten as the capability argument it actually is.

### Capabilities parry has that engeom lacks

These displace nothing. They are recorded because the survey is also an inventory of what the
dependency is now carrying for free.

- **`MassProperties::from_trimesh`**: volume, center of mass and inertia tensor. The crate computes
  no mesh volume at all today; the only `volume()` methods are the analytic ones on `Cone3` and
  `Cylinder3`.
- **`intersect_meshes`**: mesh booleans, requiring `ORIENTED | HALF_EDGE_TOPOLOGY` and
  non-self-intersecting input. Note that `half_edge3/difference.rs` is a brute-force, test-only
  difference *metric* and not an operation, so nothing there is displaced either.
- **`polygons_intersection`**: boolean intersection of non-convex 2D polygons, reporting a
  `PolylinePointLocation` per vertex. The crate has no 2D boolean machinery.
- **`volume_mesh` and `MeshEnclosure`**: tetrahedral fill of a closed boundary, plus a `Crust` mode
  that covers the surface of an open and unoriented mesh. Simulation-facing, but `Crust` is a
  notable way to give an open scan mesh a defined interior.
- **`transformation::voxelization` with `FillMode::FloodFill { detect_cavities }`, and the `Voxels`
  shape** with its own point and ray queries. Worth holding on to for contract 3: a voxel fill can
  answer inside and outside for an open mesh, which pseudo-normals cannot.
- **`HeightField2/3`**: point and ray queries straight against a grid, with O(1) cell lookup instead
  of a BVH descent. `ScalarRaster::build_depth_mesh` is an export path with no internal consumers,
  so this only matters if querying a raster directly becomes a use case.
- Present and unused: `cast_shapes` (shape sweeps), `hertel_mehlhorn` 2D convex decomposition,
  `vhacd`, `TriMeshConnectedComponents`, and `TriMeshFlags::FIX_INTERNAL_EDGES_TWO_SIDED`.

One caveat covering `intersect_meshes` and `volume_mesh`: both sit behind parry's `spade` feature
and use hash containers internally. Stages A and B were spent making this crate's own iteration
deterministic, so whether these are deterministic is a question to settle before anything in the
library depends on them.

### Where engeom's own implementation stays, and why

Each of these looked like duplication and is not. Recorded so the next survey does not re-derive it.

- **`utils::obb`** is a PCA plus an extent sweep, and documents itself as not the smallest enclosing
  box. `SvdBasis` already provides the PCA part, with weights, rank and a tolerance.
- **`point_cloud_bounding_sphere`** is the centroid plus the maximum radius from it.
  `common/min_ball.rs` is exact Welzl with a final pass that guarantees containment. Taking parry's
  would be a regression against the accuracy-first priority order in `CLAUDE.md`.
- **The `TriMeshFlags` cleanup flags** (`MERGE_DUPLICATE_VERTICES`, `DELETE_DEGENERATE_TRIANGLES`,
  `DELETE_BAD_TOPOLOGY_TRIANGLES`) delete silently. `half_edge3/repair.rs` runs six ordered passes
  and records every change into a `RepairReport`, on the stated grounds that a metrology library
  which quietly deletes measured faces is worse than one which refuses to load them. The two are
  not interchangeable.
- **`TriMeshConnectedComponents`** has no mask, no per-patch statistics and no boundary loops,
  against `MeshNav` plus `PatchLabels`.
- **`Triangle::barycentric_coordinates`** is 3D only and returns an `Option`, against the
  dimension-generic family in `common/barycentric.rs`.
- **`utils::{median, center, cov}` and `SymmetricEigen2/3`**: nalgebra supplies all of these
  directly now that it is a direct dependency.
- **`Bvh` against `common/kd_tree.rs`**: parry's tree is over AABBs and kiddo's is over points.
  Different problem.

### What this adds to increment 5

Three items are small and self-contained: `query::distance`, the `section.rs` doc correction, and
the `offset_points_copy` refit. 2D containment is increment 5 as already planned, now with a
recommended path through it. Ray culling is the only item that changes what a query means, so it
wants a decision before it wants code.

### What became of the survey's six

The three small ones landed together: `query::distance`, the `section.rs` correction, and the
`offset_points_copy` refit, with the measurement behind the refit in its comment.

Ray culling landed next, as an option rather than a behavior. `FaceSide::{Either, Front, Back}`
is a parameter on `Mesh3::cast_ray`, `cast_ray_t` and `cast_rays`; `LaserProfile` carries one as a
field defaulting to `Front`, and `ViewBuffer::render` and `render_scene` take one, which the Python
binding defaults to `"front"`. The reason it is an option is that culling helps in one case and
hurts in the other: where the nearest hit is a back face, either the sensor sits inside a closed
solid, in which case reporting the inner wall is wrong, or the target is a single open sheet seen
from behind, in which case reporting it is right, because a thin sheet is visible from both sides.

Two things the work turned up. The laser profile's `angle_limit` could not have caught a back face:
the hit's normal always opposes the emitted ray, so the angle it tests is below a right angle
whatever side was struck, and a surface measured through its back arrived looking like any other.
And a degenerate face is struck by no ray under any side, because the triangle's own ray test
rejects a zero normal before culling is consulted; the first draft of the `FaceSide` doc claimed
otherwise and was corrected against parry's source.

Culling is also not a cost. A third arm in the `view_buffer` benchmark renders the same scene front
faces only, in the same run as the two-sided arm: 13.9 ms against 14.6 ms on a closed mesh, because
the sign of a cross product's dot with the ray rejects a back-facing triangle before the full
triangle test runs.

Still open: 2D containment, which is increment 5 as planned, and `ShapeIntersection`'s subshapes
for `MeshCollisionSet`.
