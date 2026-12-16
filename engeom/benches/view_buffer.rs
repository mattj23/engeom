//! Rendering benchmarks for `ViewBuffer`, sized like a simulated depth image of a small scene: a
//! 640 x 480 sensor looking at six copies of the embedded Stanford bunny (about 98,000 triangles
//! total).
//!
//! The same geometry is rendered two ways: as a multi-mesh scene with per-mesh poses, and as a
//! single mesh with the copies merged, so the cost of casting against several separate meshes can
//! be compared with one combined acceleration structure.

use criterion::{Criterion, criterion_group, criterion_main};
use engeom::sensors::camera::{Camera, Sensor, ThinLens, ViewBuffer, look_at};
use engeom::{Iso3, Mesh3, Point3, Vector3};
use std::hint::black_box;

fn scene() -> (Camera, Iso3, Mesh3, Vec<Iso3>) {
    let bunny = Mesh3::stanford_bunny_res2();
    let aabb = bunny.aabb();
    let centered = bunny.transform_copy(&Iso3::translation(
        -aabb.center().x,
        -aabb.center().y,
        -aabb.center().z,
    ));
    let size = aabb.extents().max();

    // Three across, two down, nearly touching.
    let poses: Vec<Iso3> = (0..6)
        .map(|i| {
            let col = (i % 3) as f64 - 1.0;
            let row = (i / 3) as f64 - 0.5;
            Iso3::translation(col * 1.1 * size, row * 1.1 * size, 0.0)
        })
        .collect();

    let camera = Camera::new(
        Sensor::new(640, 480, 0.005).unwrap(),
        ThinLens::new(16.0, 4.0, 1000.0).unwrap(),
    );

    // Back off far enough that the grid fills the width of the frame.
    let half_width = 1.8 * size;
    let distance = half_width / (camera.horizontal_fov() / 2.0).tan();
    let iso = look_at(
        &Point3::new(0.0, -0.2 * distance, distance),
        &Point3::origin(),
        &Vector3::y(),
    )
    .unwrap();

    (camera, iso, centered, poses)
}

fn render(c: &mut Criterion) {
    let (camera, iso, bunny, poses) = scene();

    let items: Vec<(&Mesh3, Iso3)> = poses.iter().map(|p| (&bunny, *p)).collect();

    let mut merged = bunny.transform_copy(&poses[0]);
    for p in poses.iter().skip(1) {
        merged.append_in_place(&bunny.transform_copy(p)).unwrap();
    }

    let check = ViewBuffer::render_scene(&camera, &iso, &items);
    println!(
        "scene: {} faces, {:.1}% of pixels hit",
        merged.faces().len(),
        100.0 * check.hit_fraction()
    );

    let mut group = c.benchmark_group("view_buffer 640x480");
    group.sample_size(10);

    group.bench_function("render_scene 6 meshes", |b| {
        b.iter(|| ViewBuffer::render_scene(black_box(&camera), &iso, black_box(&items)))
    });

    group.bench_function("render merged mesh", |b| {
        b.iter(|| ViewBuffer::render(black_box(&camera), &iso, black_box(&merged), None))
    });

    group.finish();
}

criterion_group!(benches, render);
criterion_main!(benches);
