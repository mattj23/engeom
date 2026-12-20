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

Four layers. Three of the four largely exist; see the correction below on the second.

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

### The trait already exists, twice

Added 2026-12-20, after reading the code rather than the table above. The second layer is not
missing. It is present twice, at two scales, with neither copy aware of the other.

`BoundaryElement2` (`boundary2.rs:56`) is the category trait, with six of the six methods the layer
calls for:

```rust
pub trait BoundaryElement2 {
    fn length(&self) -> f64;
    fn at_length(&self, length: f64) -> Manifold1Pos2;
    fn closest_to_point(&self, point: &dyn PCoords<2>) -> Manifold1Pos2;
    fn aabb(&self) -> Aabb2;
    fn to_points(&self, tol: f64) -> Vec<Point2>;
    fn at_start(&self) -> Manifold1Pos2 { self.at_length(0.0) }
    fn at_end(&self) -> Manifold1Pos2 { self.at_length(self.length()) }
}
```

It lacks only `is_closed`, which an element has no use for, and it is implemented by `Segment2` and
`Arc2` alone.

`SurfaceTarget2` (`align2/target.rs:109`) is a one-method slice of the same category, implemented
for `Curve2`, `CurveGroup2` **and** `Boundary2`. Both stacks therefore already sit under a single
interface for one role, and its doc comment has already settled the object-safety constraint the
full trait meets:

> This takes `&Point2` rather than `&impl PCoords<2>` so that the trait remains object-safe

So the abstraction is not a proposal to be justified. What is missing is the recognition that these
are one trait at two scales, which is also the standards' position: in ISO 10303-42
`composite_curve` is itself a `bounded_curve`, so a composite should be usable as an element of
another composite.

### The trait as it would be written

```rust
pub trait Curve2: Send + Sync {
    fn length(&self) -> f64;
    fn at_length(&self, l: f64) -> Option<Manifold1Pos2>;
    fn at_closest_to_point(&self, point: &dyn PCoords<2>) -> Manifold1Pos2;
    fn aabb(&self) -> Aabb2;
    fn to_points(&self, tol: f64) -> Vec<Point2>;

    fn is_closed(&self) -> bool { false }
    fn at_start(&self) -> Manifold1Pos2 { /* at_length(0.0) */ }
    fn at_end(&self) -> Manifold1Pos2 { /* at_length(length()) */ }
}
```

Implemented by `Segment2`, `Arc2`, `Circle2` (which already answers
`at_closest_to_point -> Manifold1Pos2`), `Polyline2`, and `CompositeCurve2`. Object-safe, with no
generic associated types, so the composite keeps its `Vec<Box<dyn ...>>` and gains the ability to
hold a polyline or another composite as an element. `BoundaryElement2` ceases to exist: under this
shape an element is just a curve.

## The four contracts the trait forces

The value of writing the trait is that four disagreements between the stacks stop being matters of
opinion and become compile errors. Each needs a decision, and the trait cannot be written without
taking them.

1. **`at_length` outside the domain.** The element form is infallible and deliberately extrapolates
   past both ends (`boundary2.rs:75`); `Curve2::at_length` (`curve2.rs:489`) and
   `Boundary2::at_length` (`boundary2.rs:203`) both return `Option` and answer `None` outside
   `[0, length]`. Two of the three vote for `Option`, and the sequences are the forms a caller is
   more likely to hold, so the trait takes `Option`. Extrapolation stays as an inherent method on
   `Segment2` and `Arc2`, where an unbounded extension of the underlying geometry is a real object
   rather than a shrug. This is the one conflict that touches existing element call sites.

2. **Which position type the trait hands back, and why this lets the trait precede the merge.** The
   trait answers `Manifold1Pos2` for every implementor. `Curve2::at_closest_to_point` answers
   `CurveStation2<'_>`, and cannot satisfy that signature. It should not: the station is the
   cursor, not the position. So in the trait increment the polyline implements the trait with a
   value-returning method and keeps its cursor reachable under its own name, and the 111 combined
   `CurveStation2` / `Manifold1Pos2` sites are not touched at all. The abstraction gets tested
   before the breaking change is paid for, and the merge of the position types afterwards is a
   deletion of a duplicate rather than a migration toward a guess.

   The cost is one increment during which a polyline answers the same question two ways. That is
   the right price for doing the reversible step before the irreversible one.

3. **Three spellings of the closest-point query.** The element says `closest_to_point`, both
   sequences say `at_closest_to_point`. The trait takes `at_closest_to_point`, matching the `at_*`
   family. The same increment settles the `at_front`/`at_back` against `at_start`/`at_end` drift
   that `CONVENTIONS.md:184` already carries as a known exception.

4. **`to_points` return type and cost.** `Boundary2::to_points` returns `Result` but its body is
   infallible and ends in `Ok(points)` (`boundary2.rs:173`); the element form returns a bare `Vec`.
   The `Result` goes. Separately, the polyline's implementation has to clone, where `points()` is a
   borrow of the vertex buffer today, so `points()` stays inherent and no hot path moves onto the
   trait.

## The test the trait increment should be judged on

If the category holds, `SurfaceTarget2`'s three hand-written implementations should collapse toward
one blanket implementation over the trait, since the `is_on` rule is expressible generically as
`is_closed() || (0 < pos.l < length())`. The outcome either way is informative: three
implementations become one and `Circle2` and `Arc2` become alignment targets for free, or something
resists and names the place the category is wrong. This belongs inside the increment, not after it.

## What the trait increment found (2026-12-20)

Written after the fact, against the four contracts above.

**The collapse held, and further than it was supposed to.** A single
`impl<T: Curve2> SurfaceTarget2 for T` compiles alongside the hand-written implementation for
`CurveGroup2`, because `CurveGroup2` is a local type which does not implement `Curve2` and no
other crate can make it, so the compiler can prove the two do not overlap. Three hand-written
implementations became one. `Segment2`, `Arc2` and `Circle2` became alignment targets with no code
of their own at all, which is tested. `CurveGroup2` keeps its own because it judges a match against
the member curve that owns it rather than against itself, which is a property of a collection and
not of a curve.

**The generic `is_on` rule rests on exact floating-point comparisons, so it was measured rather
than assumed.** The rule reads `is_closed() || (0 < l < length())`, which only replaces the
polyline's old edge-index test if a clamped projection reports a length that is bit-for-bit `0.0`
or `length()`. It does: `stress_the_length_rule_agrees_with_the_index_rule_on_an_open_end` puts
four thousand probes against randomly shaped open polylines and the two rules never disagree. The
reason is that each cumulative length is built as `fl(previous + edge)`, and for `b = fl(a + e)`
the difference `b - a` is exactly representable, so the interpolation at a fraction of `1.0`
returns `b` and not a neighbour of it. A defensive branch in `length_along` was written first,
then deleted once the measurement said it was guarding nothing.

**Contract 1 gave up half of itself.** No call site in the workspace asks an element for a position
outside its own domain, so the plan to keep the extrapolating form on both elements was more than
the evidence supported. `Segment2` needed nothing: `at_t` already extrapolates. `Arc2` keeps the
form as `pos_at_length`, under a new name because an inherent `at_length` would have silently
shadowed the trait's.

**Two contracts the note did not see.** `Boundary2::at_closest_to_point` returned
`(u32, Manifold1Pos2)`, the element id along with the position, which as an inherent method would
have shadowed the trait's method of the same name and quietly won wherever the receiver's type was
known. It is now `at_closest_to_point_with_id`, and most of its call sites wanted only the position
and became shorter. Separately, `Circle2::at_closest_to_point` reported its length from
`angle_of_point`, which answers in `(-pi, pi]`, so half of every circle's perimeter sat at a
negative length and no circle could honour a domain of `[0, length()]`. It now wraps into the
domain; nothing in the workspace was reading that length.

**Contract 3 was half wrong.** `CONVENTIONS.md:184` is a Python property-against-method decision,
not a record of the `at_front`/`at_start` drift, and it still stands. The drift itself turned out
to be worth keeping rather than fixing: the polyline's `at_front` and `at_back` answer cursors
while the trait's `at_start` and `at_end` answer positions, so collapsing the two spellings would
have created exactly the shadowing that the rest of this increment went out of its way to avoid.

**What it cost a Rust caller.** `CompositeCurve2` gave up its inherent `length`, `at_length`,
`is_closed`, `aabb`, `at_start`, `at_end` and `to_points`, all of which the trait now provides, so
code holding one needs `use engeom::geom2::Curve2;` in scope. Python is untouched, since the
bindings call through the trait on the Rust side and expose the same methods they always did.

## The names

If the polyline takes its own name, the composite has to take one too, and the reason is the same in
both cases: these types are currently named for what they are used for rather than for what they
are.

`Boundary2` names a role, and the codebase already uses the type in two unrelated roles. It is the
stationary entity of a 2D alignment (`align2/target.rs`), and it is the profile swept into a 3D
surface by `ExtrudedBoundary3` and `RevolvedBoundary3` (`geom3/swept_boundary3.rs`). Those two
surfaces are 2-manifolds that inherited the word "boundary" from their source curve, where they
bound nothing themselves. One shape, two roles, and the role word has leaked into the name of a
type in another dimension.

The shape is a heterogeneous sequence of curve elements joined end to end, which the standards name
and which this note already cites: ISO 10303-42 `composite_curve`, OGC and GDAL `OGRCompoundCurve`,
Open CASCADE `TopoDS_Wire`, SVG `<path>`. So:

| today | proposed | why |
|---|---|---|
| `Curve2` (the struct) | `Polyline2` | ISO 10303-42 `polyline`; the concrete kind |
| `Boundary2` | `CompositeCurve2` | ISO 10303-42 `composite_curve`; the sibling kind |
| `BoundaryElement2` | deleted | an element is just a curve |
| the trait (new) | `Curve2` | the supertype both siblings sit under |

The three together are the standard's own triple, which makes the taxonomy citable rather than
invented, and it is the reason to prefer `CompositeCurve2` over the shorter candidates. `Path2` is
out regardless of taste: `std::path::Path` is already imported in `curve2.rs:16`. `Wire2` carries
Open CASCADE's BRep topology layer, which this is not. `Contour2`, which LaserCut used before its
own rename, is another role word and would repeat the mistake.

The word `Boundary` is then freed, and it has an intended holder. The longer-term plan is to port,
fix and extend the part of LaserCut that uses contours to build actual region boundaries, with
boolean operations and offsetting. That is the role layer the note's fourth tier describes, and it
is where the word belongs: a region is a thing with an area, and its boundary is the loop or loops
that enclose it. Under the rename the two concepts stop competing for one name. A
`CompositeCurve2` is a shape, closed or open, with no claim about an interior; a `Boundary2` in
that future sense is one outer loop plus zero or more inner loops, a region's edge, and the natural
home for `union`, `intersection`, `difference` and `offset`.

This also explains why the current type is the wrong holder. The boolean operations belong to the
region, not to the curve: intersecting two closed composites is only meaningful once something says
which side is inside, which is precisely what the role layer adds and what
`CurvePartitioner2::is_pos` reaches for today without a general implementation. So the sequencing
note is not that the name is freed and waiting, but that the rename is a prerequisite for the
region work rather than a detour around it.

Nothing about the region type is scheduled here, and the trait increment does not depend on it.
What it changes is the reading of step 3: the rename is not only tidying, it clears the name the
next feature needs.

The cascade on the composite side is larger than the table suggests: `BoundaryData2` (104
references) and its `BCursor`, `BoundaryEditor`, `BoundaryFit`, `BoundaryFitOptions`,
`BoundaryFitResult`, `BoundaryFittable`, `BoundaryToPoints`, `BoundaryToSurfacePoints`,
`BoundaryAddData`, plus `ExtrudedBoundary3` and `RevolvedBoundary3`. Not all of these have to move
in the same step, and the editing stack in particular could keep its names for a while without
reading as a contradiction.

## What this would cost

Measured 2026-12-20, by reference count rather than estimate.

- **Adding the trait** is additive apart from contract 1 above. It can land on its own and be
  judged on whether it reads well and on whether `SurfaceTarget2` collapses, before anything is
  renamed. A few hundred lines.
- **Unifying the position types** is 59 `CurveStation2` references and 55 `Manifold1Pos2`
  references in Rust, concentrated in `geom2`, with `airfoil2` at 6 and `metrology` at 2, plus 9
  and 9 in the Python stubs and tests. Smaller than this note first implied. The real hazard is not
  the count: both are `#[pyclass]` types, so the Python half breaks in user code at runtime rather
  than at compile time.
- **Renaming the polyline** is 378 `Curve2` references across the Rust crates and 100 in the Python
  stubs and tests, plus 59 of the `curve2` module path and 4 of `Curve2Iterator`, plus user code.
  The 3D peer is a further 128 and 51. (This note first estimated 700 and 250; the counts here were
  measured 2026-12-20 with word-boundary greps and supersede that.) `CurveStation2`, `CurveGroup2`,
  `CurvePartitioner2`, `draw_curve` and `fill_curve` keep their names under the category reading,
  which is most of the cascade avoided. `.tccurve2` and `.tccurve3` keep theirs on the same
  reading, which is defensible rather than clean.

  One collision to plan for, found 2026-12-20: **`Polyline2` and `Polyline3` already exist**, in
  the `tol-compress` crate (`tol-compress/src/lib.rs:135`), and `io/tol_compress/curve.rs:34`
  imports them unqualified while converting to and from `Curve2`. After the rename that one file
  holds two different types spelled `Polyline2` and needs an alias or a qualified path. Renaming
  them upstream is not on the table: `tol-compress` is separately published with its own release
  cadence, and the name is right for what it holds there. The collision is a half-hour of work in
  one file, and it is also independent evidence for the choice, since a crate written for this
  codebase reached for `polyline` to describe what `Curve2` stores.
- **Renaming the composite** is 56 `Boundary2` references in Rust and 18 in Python, plus 11 of the
  `boundary2` module path, plus the cascade listed above, of which `BoundaryData2` at 104 Rust and
  15 Python is the bulk. `BoundaryElement2`'s 14 are deletions rather than renames.
- **Documentation is part of the work, not after it.** LaserCut paid for this rename once: its code
  says `BoundaryLoop`, `BoundaryPoint`, `BoundaryLine`, `BoundaryArc`, while its doc comments still
  say "A `Contour` is a loop of entities", "The base entity is the `ContourPoint`", and "A newly
  created `Contour` object". The identifiers were renamed and the prose was not.

## Sequencing

Not during the parry glam migration. A change across `geom2` would fight the migration branch for
the same files, and the branch diff confirms the overlap: `geom2.rs`, `curve2.rs`,
`curve2/queries.rs`, `curve_group2.rs` and `boundary2.rs` are all in it. See `PARRY_MIGRATION.md`.

The order below reverses the one this note carried originally, which put the position merge first.
The trait is the reversible step and the position merge is the breaking one, so the trait goes
first: it is what tells you whether the category is real, and it can be abandoned for the price of
one commit.

1. **Add the trait, additively**, and implement it for `Segment2`, `Arc2`, `Circle2`, the polyline
   and the composite. Take the four contracts above. Fix the `at_front`/`at_start` drift here. Judge
   it on whether `SurfaceTarget2` collapses.
2. **Unify the position types**, if step 1 held. This is now a deletion rather than a migration.
3. **Rename**, if steps 1 and 2 earned it: the polyline to `Polyline2`, the composite to
   `CompositeCurve2`, the trait into the freed name `Curve2`, with the doc prose swept in the same
   commits as the identifiers.
4. **Leave the editing stack** (`BoundaryData2` and friends) for a later pass, or never.

Step 1 is worth doing whatever is decided about names.

**Dimension.** All of the above is 2D only. The 3D side has one curve implementor (`Curve3`), no
element stack, and a `Manifold1Pos3` that correctly lacks the normal. One implementor is not an
abstraction. The 3D peer arrives when a second 3D curve kind does.

## Open questions

- Does `Curve2`'s merge tolerance belong on the category or on the polyline alone? It is used for
  vertex de-duplication and closure (`curve2.rs:282`), not as a chord tolerance, so it is a property
  of how the polyline was built rather than of the curve it represents. Current reading: the
  polyline alone.
- `CurveGroup2` has no composite peer. Is the group a collection of curves, or is the region (outer
  plus inners) the concept that was wanted all along? The LaserCut port argues the region is, in
  which case `CurveGroup2` stays what it is (an unordered collection used for alignment and I/O)
  and the region arrives beside it rather than replacing it.
- Does the region layer want the composite trait or the concrete `CompositeCurve2`? LaserCut's
  booleans are written against straight-and-arc geometry; admitting a polyline loop into a region
  means the boolean has to handle sampled geometry, which is a different numerical problem. This
  is the first question the region work has to answer, and the trait increment is what will make it
  askable in code.
- Should `ExtrudedBoundary3` and `RevolvedBoundary3` become `ExtrudedProfile3` and
  `RevolvedProfile3`, or take the swept curve's new name? They are 2-manifolds carrying a 1-manifold
  role word from another dimension, which is the clearest single instance of the naming problem in
  the codebase.

Two questions this note previously left open are now answered. A polyline should be usable as an
element of a composite: yes, and under the unified trait it is automatic rather than an addition.
And a `Boundary3` does not make sense, because the word is a role that does not survive the trip to
3D, which is the same reason the 2D type should not carry it either.
