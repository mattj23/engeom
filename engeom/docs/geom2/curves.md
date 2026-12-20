# Curves (2D)

A *curve*, in `engeom` as in ISO 10303-42, is a continuous 1-manifold embedded in space. In 2D that means an entity with
a length along which it can be parameterized, a position in the plane at every length along it, a direction tangent to
itself at that position, and, because a 1-manifold in 2D divides the local space in half, a surface normal.

This is a category rather than a single type, and `geom2` has five members of it:

| Type | What it is |
|---|---|
| `Segment2` | a straight piece between two end points |
| `Arc2` | a circular piece, with a center, a radius, a start angle and a sweep |
| `Circle2` | the one closed analytic curve, whose domain wraps rather than ending |
| `Polyline2` | the sampled form: a sequence of points and the segments between them |
| `CompositeCurve2` | a sequence of other curves joined end to end |

The first three are analytic, which is to say they carry the parameters of their own geometry and can answer a position
on themselves to the precision of the arithmetic. `Polyline2` approximates whatever it was sampled from, and the
approximation is as good as the sampling. `CompositeCurve2` is a sequence, and holds whatever it was given.

## The `Curve2` trait

The operations shared by all five live on the `Curve2` trait:

```rust
use engeom::geom2::Curve2;

fn describe(curve: &dyn Curve2) {
    let total = curve.length();
    let middle = curve.at_length(total / 2.0).unwrap();
    let closest = curve.at_closest_to_point(&engeom::Point2::new(1.0, 2.0));

    println!("{} long, middle at {:?}, closest at {}", total, middle.point, closest.l);
}
```

A curve's length domain is `[0, length()]`, and `at_length` answers `None` outside it rather than extrapolating. A
closed curve, which is one that wraps back onto itself, reports `is_closed()` as true and has no ends for a projection
to clamp to; an open one clamps a projection past either end to that end, landing at a length of exactly `0.0` or
exactly `length()`.

The trait is object-safe, which is why a `CompositeCurve2` can hold `Box<dyn Curve2>` elements, and why a
`Vec<Box<dyn Curve2>>` of mixed kinds is possible at all.

Because every curve can report a closest position on itself, every curve is also usable as the stationary target of a
2D alignment. See [Alignments](alignment.md).

## Positions and cursors

Every `Curve2` query answers a `Manifold1Pos2`, which is a plain value: a length, a point, a direction and a normal.

`Polyline2` additionally offers a `CurveStation2`, which is a cursor. It borrows the curve, knows which edge it sits on
and how far along that edge it is, and can walk forward and backward along the vertices. That extra ability depends on
the vertex structure, which is something only a polyline has, so it is not part of the category.

The consequence worth knowing is that `Polyline2`'s inherent methods answer the cursor while the trait's methods of the
same names answer the position. The inherent method wins wherever the receiver is known to be a `Polyline2`, so
ordinary code keeps getting the cursor; generic code, or an explicit `Curve2::at_length(&curve, l)`, gets the position.

## Composite curves

A `CompositeCurve2` is a sequence of curves joined end to end, and is itself a curve, so one composite can serve as an
element of another. Its elements each carry an id, and `at_closest_to_point_with_id` reports which element a closest
position landed on, which is how a caller recovers the structure the plain trait method hides.

Composites are built through `BoundaryData2` and its editing cursor, `BCursor`, which enforce the continuity constraint
as geometry is added rather than checking for it afterwards. `BoundaryData2::try_to_boundary` turns the editable form
into the queryable one. There is also a fitting stack, `fit_boundary_to_points` and its companions, for recovering a
composite's parameters from measured points.

!!! Note

    Those editing and fitting types still carry `Boundary` in their names, from when the queryable type was called
    `Boundary2`. They are a family and will be renamed together rather than piecemeal. `CURVE_TAXONOMY.md` in the
    repository root records why the word is being freed, which is that a boundary is the edge of a region with an area,
    not a shape in its own right.

## Choosing between a polyline and a composite

A polyline is the right answer for measured geometry, which arrives as points anyway, and for anything that has to be
simplified, resampled, trimmed or intersected: those tools are all on `Polyline2`.

A composite is the right answer for nominal or designed geometry, where the arcs are arcs rather than many short
chords. It represents curved regions to the precision of its parameters instead of to the density of its sampling,
which also makes it smaller: a full circle is one element rather than several hundred points.
