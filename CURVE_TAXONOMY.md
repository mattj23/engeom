# The 1-manifold types in `geom2` and `geom3`: what they are and what they could be

Written 2026-12-18. A design note, not user documentation and not a commitment. It records what the
curve, boundary, and manifold-position types currently are, where they fail to be complements, and
a target shape to move toward if and when the cost is worth paying.

Nothing here is scheduled. The sequencing section at the end says why, and what would have to be
true first.

## The two stacks

`geom2` contains two independent representations of "a connected 1-dimensional thing in the plane
that you can measure along", built at different times, with no shared interface and no conversion
between them.

| role | polyline stack | boundary stack |
|---|---|---|
| the sequence | `Curve2` (`geom2/curve2.rs:252`) | `Boundary2` (`geom2/boundary2.rs:119`) |
| the element | implicit: the segment from vertex *i* to *i+1* | `BoundaryElement2` (`boundary2.rs:57`), implemented by `Segment2` (`segment2.rs:126`) and `Arc2` (`arc2.rs:316`) |
| a position on it | `CurveStation2` (`curve2.rs:46`) | `Manifold1Pos2` (`geom2.rs:68`) |
| the editing handle | none; `Curve2::from_points` | `BoundaryData2` (`boundary2/data.rs:50`) plus `BCursor` |
| the group | `CurveGroup2` (`curve_group2.rs:28`) | none |
| file format | `.tccurve2` via `io::tol_compress` | none |
| 3D peer | `Curve3`, `CurveStation3`, `CurveGroup3` | none, though `Manifold1Pos3` exists (`geom3/manifold.rs:11`) |

A `Curve2` is a vertex list, a cumulative arclength table, a closure flag, and a merge tolerance.
A `Boundary2` is a vector of boxed `dyn BoundaryElement2`, their ids, a cumulative arclength table,
and a closure flag. Only the element representation differs: one assumes every element is a
straight segment between consecutive vertices, the other stores heterogeneous elements that know
their own geometry.

The boundary stack is a port of the design in [LaserCut](https://github.com/mattj23/LaserCut), where
`IBoundaryElement` declares `Length`, `AtLength`, `AtStart`, `AtEnd`, `Closest` and `Bounds`, and
`Position` plays the part `Manifold1Pos2` plays here. That project also has the same split, with
`PointLoop` for straight-only geometry and `BoundaryLoop` for mixed, as separate hierarchies with no
common interface. So this shape has been arrived at twice, independently, which argues it comes from
the problem rather than from an accident of either codebase.

## The convergence that already happened

The two stacks have grown the same interface without either being written against the other:

| concept | `Curve2` | `Boundary2` |
|---|---|---|
| total length | `length()` (`curve2.rs:532`) | `length()` (`boundary2.rs:240`) |
| position at an arclength | `at_length()` (`curve2.rs:489`) | `at_length()` (`boundary2.rs:204`) |
| position at the start | `at_front()` (`curve2.rs:472`) | `at_start()` (`boundary2.rs:230`) |
| position at the end | `at_back()` (`curve2.rs:477`) | `at_end()` (`boundary2.rs:234`) |
| closest position to a point | `at_closest_to_point()` (`curve2/queries.rs:18`) | `at_closest_to_point()` (`boundary2.rs:184`) |
| bounding box | `aabb()` (`curve2.rs:275`), returning `Aabb` | `aabb()` (`boundary2.rs:244`), returning `Aabb2` |
| discrete points | `points()` (`curve2.rs:265`) | `to_points(tol)` (`boundary2.rs:174`) |
| closure | `is_closed()` (`curve2.rs:527`) | `is_closed()` (`boundary2.rs:162`) |

Seven of the eight line up. `Aabb` and `Aabb2` are the same type reached by two spellings, one
through the parry import and one through the local alias. Two names drifted (`at_front`/`at_back` against `at_start`/`at_end`),
and `CONVENTIONS.md:184` already carries `Curve2/3.at_front`, `at_back`, `Boundary2.at_start`,
`at_end` in a single row as a known exception, so the collision is recorded in the conventions
without its cause being named.

`to_points(tol)` against `points()` is a real difference rather than drift: a boundary has to
flatten its arcs to a chord tolerance, while a polyline already is its points. Any shared interface
has to take `to_points(tol)` as the general form, with the polyline ignoring the argument.

## The two position types

`Manifold1Pos2` (`geom2.rs:68`) holds `{l, point, direction, normal}`.

`CurveStation2` (`curve2.rs:46`) holds `{point, direction, index, fraction, &curve}`, with
`length_along()` computing `l` from the curve's table (`curve2.rs:187`) and `normal()` producing the
same quantity `Manifold1Pos2` stores, by rotating the direction -90 degrees (`curve2.rs:167`). Both
follow the convention that the normal lies to the right of the direction under counter-clockwise
winding, and both can yield a `SurfacePoint2`.

So the data is the same. The difference that matters is binding: `Manifold1Pos2` is a free value,
while `CurveStation2` holds a reference to its curve and can walk along it (`previous`, `next`,
`traverse`, `at_index`, `at_next_index`). That traversal is the only part of `CurveStation2` which
is not a second spelling of `Manifold1Pos2`, and it is vertex-indexed, so it belongs to the polyline
rather than to the general category.

One asymmetry is correct and should survive any unification: `Manifold1Pos2` carries a normal and
`Manifold1Pos3` does not, because a 1-manifold divides the plane and does not divide space. The two
types are right to disagree.

## Where the incoherence is

1. **Two types for one concept.** `CurveStation2` and `Manifold1Pos2` answer the same question with
   the same data and do not convert between each other. Anyone using both halves of the library
   learns the idea twice.
2. **No interface over the sequences,** although the method sets above already match. A function
   that measures along "a 1-manifold in the plane" cannot be written once and handed either.
3. **A polyline cannot be a boundary element.** `BoundaryElement2` is implemented only by `Segment2`
   and `Arc2`. A polyline is the obvious third, and in ISO 10303-42 `polyline` and `composite_curve`
   are siblings under `bounded_curve`: these two stacks are those two siblings with no parent.
4. **Three naming registers for one family.** `Boundary` names a role (the edge of a region),
   `Curve` names a geometric category, `Manifold1Pos` names the mathematics. The mathematical one is
   the outlier.

## What "curve" means in this domain

Relevant because the fix involves deciding what the word is for.

The geometry standards make `curve` the general category and a polyline one of its kinds. In ISO
10303-42 the supertype is `curve`, below it `bounded_curve`, and below that `polyline`,
`b_spline_curve`, `composite_curve` and `trimmed_curve` as siblings. OGC Simple Features does the
same: GDAL's `OGRCurve` is the abstract base for `OGRLineString`, `OGRCircularString` and
`OGRCompoundCurve`, and the NGA and TerraLib implementations describe `Curve` the same way.

The modeling kernels use the narrower sense, where `curve` implies analytic or parametric geometry
and the discrete form is named separately: Open CASCADE splits `Geom_Curve` from the `Poly_`
package, and SVG has `<polyline>` against `<path>`. Inspection software is looser and closer to the
standards: PC-DMIS calls cross sections "section cut curves" and draws them as polylines, and GOM
Inspect has section curves you can run a curve-length check on.

So a practitioner in this field is not misled by a curve being piecewise linear. What the word
promises them, by the standards, is **generality**: a type that could also be an arc, a spline, or a
composite. `Curve2` does not keep that promise, and `CONVENTIONS.md:22` already records unease about
the name:

> An example of where I _failed_ at this was the `Curve2`/`Curve3` entities, which should probably
> have names that reference that they are polylines, not curves.

The diagnosis in that line is close but not quite right. The problem is not that "curve" suggests
smoothness. It is that `Curve2` is a concrete type wearing the category's name, while the category
itself has no name and is implemented twice.

## A target shape

Four layers. Most of the pieces exist; what is missing is the second one.

1. **Position.** One value type per dimension: `{l, point, direction}` in 3D and
   `{l, point, direction, normal}` in 2D. This is `Manifold1Pos2/3` as it stands, in a name drawn
   from the same register as the rest of the library.
2. **The category, as a trait:** `length`, `at_length`, `at_closest_to_point`, `aabb`,
   `to_points(tol)`, `is_closed`. This is the interface both stacks already implement
   independently. It is the name `Curve2` should hold.
3. **Concrete curves implementing it:** `Segment2`, `Arc2`, `CubicSpline2`, the polyline (today's
   `Curve2`), and the heterogeneous composite (today's `Boundary2`).
4. **Collections and roles:** `CurveGroup2`, and a region or body type (one outer loop plus zero or
   more inner loops, as LaserCut's `Body` does) if that need arrives. This is where the word
   `Boundary` belongs, since it names the role rather than the shape.

Traversal stays on the polyline. `CurveStation2` becomes a cursor over a polyline that holds a
position, rather than a parallel definition of one.

Under this shape the earlier question answers itself: the polyline is `Polyline2` not because
"curve" implies smoothness, but because the abstraction being introduced is the one that should
carry the category name.

## What this would cost

- **Unifying the position types** touches every producer and consumer of `CurveStation2`
  (`geom2`, `geom3`, `airfoil2`, `metrology`, the Python bindings and their stubs). Breaking, and
  the Python half is checked only at runtime in user code.
- **Adding the trait** is additive. Nothing breaks. It can land on its own and be judged on whether
  it reads well before anything is renamed.
- **Renaming `Curve2` to `Polyline2`** is roughly 700 references across the Rust crates and 250 in
  the Python stubs and tests, plus user code. `CurveStation2`, `CurveGroup2`, `CurvePartitioner2`,
  `draw_curve` and `fill_curve` keep their names under the category reading, which is most of the
  cascade avoided. `.tccurve2` and `.tccurve3` keep theirs on the same reading, which is defensible
  rather than clean.
- **Documentation is part of the work, not after it.** LaserCut paid for this rename once: its code
  says `BoundaryLoop`, `BoundaryPoint`, `BoundaryLine`, `BoundaryArc`, while its doc comments still
  say "A `Contour` is a loop of entities", "The base entity is the `ContourPoint`", and "A newly
  created `Contour` object". The identifiers were renamed and the prose was not.

## Sequencing

Not during the parry glam migration. A change across `geom2` would fight `parry_glam_prep` for the
same files, and that branch is the long-lived one. See `PARRY_MIGRATION.md`.

The order that risks least:

1. Unify the position types.
2. Add the trait, additively, and implement it for `Segment2`, `Arc2`, the polyline and `Boundary2`.
   Fix the `at_front`/`at_start` drift here. This is the step that tests whether the abstraction
   holds, in code rather than in argument, and it is reversible.
3. Rename the polyline, if step 2 earned it.
4. Leave `Boundary2` named as it is.

Step 2 is worth doing whatever is decided about names.

## Open questions

- Does a `Boundary3` ever make sense? In 3D a 1-manifold bounds nothing, so the name would not
  survive the trip. If a 3D composite of segments and arcs is wanted, it needs the category name,
  not the role name.
- Should the polyline be a `BoundaryElement2`, letting a boundary contain a sampled run alongside
  its arcs? STEP allows the equivalent through `composite_curve`.
- Does `Curve2`'s merge tolerance belong on the category or on the polyline alone? It is used for
  vertex de-duplication and closure (`curve2.rs:282`), not as a chord tolerance, so it is a property
  of how the polyline was built rather than of the curve it represents.
- `CurveGroup2` has no boundary peer. Is the group a collection of curves, or is the region (outer
  plus inners) the concept that was wanted all along?
