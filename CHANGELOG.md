# Changelog

This file covers `engeom`, its Python bindings, and `engeom-utils`, which share the workspace
version and release together under `vX.Y.Z` tags. `tol-compress` releases on its own cadence and
keeps its own changelog in `tol-compress/CHANGELOG.md`.

Versions below 1.0 follow Cargo's convention that the minor position carries breaking changes, so
`0.5` and `0.6` are not compatible and Cargo will not substitute one for the other.

The file starts with the first release after 0.5.0. For anything earlier, the git history and the
pull requests it names are the record.

## Unreleased

### The 2D curve types are renamed, and there are no aliases

A concrete type was wearing the name of the category it is one member of, and another was named for
what it gets used for rather than for what it is. Both are fixed, following the taxonomy of
ISO 10303-42, where `curve` is the supertype and `polyline` and `composite_curve` are two of its
siblings. `CURVE_TAXONOMY.md` carries the reasoning and the record of what the work found.

| Was | Is now |
|---|---|
| `Curve2` (a polyline) | `Polyline2` |
| `Curve3` (a polyline) | `Polyline3` |
| `Boundary2` | `CompositeCurve2` |
| `Curve2Iterator`, `Curve3Iterator` | `Polyline2Iterator`, `Polyline3Iterator` |
| `ExtrudedBoundary3`, `RevolvedBoundary3` | `ExtrudedProfile3`, `RevolvedProfile3` |
| `curve2!` | `polyline2!` |

In Python the same three classes are renamed: `engeom.geom2.Curve2` is `Polyline2`,
`engeom.geom3.Curve3` is `Polyline3`, and `engeom.geom2.Boundary2` is `CompositeCurve2`. No alias
is kept for any of them, so an import or an `isinstance` check against an old name fails loudly
rather than silently resolving to something else.

Several things deliberately keep their names. `CurveStation2`, `CurveStation3`, `CurveGroup2`,
`CurveGroup3` and `CurvePartitioner2` are named for the category and are correct as they stand. The
`.tccurve2` and `.tccurve3` file formats, and every function that reads or writes one, are named
for the category as well. The editing and fitting family around a composite curve (`BoundaryData2`,
`BoundaryEditor`, `BoundaryFit` and their peers) still says `Boundary`; those move together or not
at all, and the word is wanted for a region type with an area, whose boundary is the loops that
enclose it.

### `Curve2` is now the trait for the curve category

`engeom::geom2::Curve2` is a trait implemented by `Segment2`, `Arc2`, `Circle2`, `Polyline2` and
`CompositeCurve2`: the length of the curve, a position at a length along it, the closest position
to a test point, a bounding box, and points to a tolerance. `BoundaryElement2` is deleted, since it
was this trait at the scale of a single element, and a `CompositeCurve2` now holds
`Box<dyn Curve2>` elements, which means a polyline or another composite can serve as one.

Consequences for a Rust caller:

- `CompositeCurve2` gave up its inherent `length`, `at_length`, `is_closed`, `aabb`, `at_start`,
  `at_end` and `to_points`. They are all on the trait, so code holding one needs
  `use engeom::geom2::Curve2;` in scope.
- `CompositeCurve2::to_points` no longer returns a `Result`. Its body was infallible.
- `CompositeCurve2::at_closest_to_point` is `at_closest_to_point_with_id` when the element id is
  wanted. The trait's method of the original name answers the position alone, which is what most
  call sites were already discarding the id to get.
- `BoundaryElement2::closest_to_point` is `Curve2::at_closest_to_point`, matching the `at_*` family
  the sequences already used.
- `Curve2::at_length` answers `None` outside `[0, length()]` for every implementor, where the
  element form used to extrapolate. `Arc2::pos_at_length` is the extrapolating form, and
  `Segment2::at_t` already was.
- `Circle2::at_closest_to_point` reports its length in the circle's own domain, `[0, 2*pi*r)`. It
  used to come straight from `angle_of_point`, in `(-pi, pi]`, which put half of every perimeter at
  a negative length.
- Every curve is now usable as the stationary target of a 2D alignment, through one blanket
  implementation of `SurfaceTarget2` over the trait. `Segment2`, `Arc2` and `Circle2` gained that
  for free; `CurveGroup2` keeps its own implementation, because it judges a match against the
  member curve that owns it.

Python is unaffected by all of the above beyond the class names: the bindings call through the
trait on the Rust side and expose the methods they always did.

### `draw_curve` draws either kind of 2D curve, and `draw_boundary` is gone

The matplotlib helper had `draw_curve` for a polyline and `draw_boundary` for a composite, so a
caller holding one of each made two calls to draw one picture, and took two colors from the axes'
cycle doing it. `AxesHelper.draw_curve` and `fill_curve` now accept both kinds in any mixture, and
take a `tol` which flattens the arcs of a composite and is ignored by a polyline, the same way
`Curve2::to_points` is on the Rust side. `draw_boundary` is removed rather than kept as an alias.
`draw_normals` already took both and is unchanged.

Either kind is also refused the same way: an argument that is not a curve raises `TypeError`
naming both types, where passing a non-curve to `draw_curve` used to raise `AttributeError` from
inside the helper.

### parry 0.31.1, and engeom's own types at the boundary

The parry dependency moves from 0.25.1 to 0.31.1, which internally replaced nalgebra with glam.
`engeom`'s own math stays nalgebra: `Point2/3`, `Vector2/3` and the isometries are unchanged, and
conversion happens at the parry boundary. `PARRY_MIGRATION.md` is the record.

What changed in the public API:

- `Aabb2`, `Aabb3`, `Ray2` and `Ray3` are `engeom`'s own types rather than aliases of parry's.
- `Mesh3::cast_ray`, `cast_ray_t` and `cast_rays` answer a `MeshRayHit`, carrying `t`,
  `face_index`, `backface` and `normal`, and take a `Ray3` with an optional transform rather than
  an origin and a unit direction. The ray's direction length is its scale, so a witness ray between
  two points is expressible.
- Projections answer a `MeshSurfPoint`.
- All three casts take a `FaceSide`, which prunes a side inside the BVH traversal rather than
  filtering afterwards. The two are not the same: a ray restricted to one side carries on through
  the faces it may not strike and reports what lies behind them.
- `Mesh3::face_points` and `face_normal` are new, and `Polyline2::make_hull` returns the hull's
  points rather than a parry `ConvexPolygon`. Between them, `py-engeom` no longer depends on either
  parry crate, and neither does `engeom::sensors`.
- A ray cast from inside a mesh reports the face it struck correctly. The old back-face encoding
  was derived from face-count arithmetic, which `Mesh3::cast_ray` happened to get right and the
  camera's view buffer did not: it reported every hit as a front face.

One deliberate behavior change in Python: `ViewBuffer` renders front faces only by default, so
`is_backface` and `allow_backface` have nothing left to reject unless `face_side="either"` is
passed. `RayBundle3.intersect_mesh` gained the same keyword and defaults to `"either"`, so nothing
changes there.

### Hash iteration no longer decides geometry

Every hash container in the crate now goes through `engeom::common::hash`, which names a fixed-seed
hasher, where some modules drew from `std::collections` with its per-process seed and others from
parry's aliases. Several call sites build geometry from the order a map or set iterates, so which
of the two a module happened to import decided whether its output repeated between runs.

- `MeshNav::boundary_loops` returns its loops in a deterministic order, each starting from the
  lowest vertex index not yet visited, matching the guarantee `MeshEdges::boundary_loops` already
  made. `boundary_edges` and `nonmanifold_boundary_vertices` are sorted.
- `MeshNav::edge_to_faces` was a public field typed with parry's hash alias. It is now private,
  behind an accessor of the same name.
- `Mesh3` outline segment order is reproducible for a given build but is still not ordered, and
  `RasterMask::triangle_structure` takes its face order off hash iteration. Neither is fixed here,
  and the docs now say so rather than leaving it to be discovered.

### Fixes

- `Mesh3` closest-point queries project onto the closest face that has a normal.
  `surface_closest_to` used to unwrap the normal of whatever face parry returned and panic on a
  zero-area or sliver face, which real scan and CAD meshes contain; `project_with_tol`, and with it
  `find_points_in_tol`, rejected the point instead, even with a real surface in range. A mesh with
  no face that has a normal still panics, and now says so.
- `Alignment::residual_mean` and `residual_mean_std_dev` answer `Option`. No residuals is a normal
  outcome, since in a multi-body adjustment a body that only serves as a reference has none, and
  the two used to disagree about it: one panicked and the other returned `NaN`. In Python this made
  `repr()` of such an `Align2`/`Align3` raise, so printing a multi-body outcome failed.
- The comprehensive `lptf3` loader constrains its normals to face the sensor. The normals come from
  a smoothed query mesh, which on surfaces seen nearly edge-on tips a small fraction of them past
  what the emitter could light and the detector could see. `load_lptf3_comprehensive` takes the
  sensor geometry and an optional occlusion offset as `sensor: Option<(&LaserProfileGeom,
  Option<f64>)>`; without it the normals are left as estimated.
