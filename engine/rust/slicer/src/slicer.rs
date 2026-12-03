//! Main Slicer Interface

//!

//! Provides the top-level slicing API that converts 3D meshes into

//! slice layers with contours, infill, and perimeters.



use crate::ex_polygon::ExPolygon;

use crate::infill::{generate_infill, InfillPattern};

use crate::layer::{SliceLayer, SliceStack};

use crate::polygon::Polygon;

use drape_geometry::{scale, Point2d};

use drape_geometry::Point3;

use drape_mesh::TriangleMesh;




/// Slicing configuration

#[derive(Clone, Debug)]

pub struct SliceConfig {

    pub layer_height: f64,

    pub first_layer_height: f64,

    pub perimeter_count: usize,

    pub infill_density: f64, // 0.0 to 1.0

    pub infill_pattern: InfillPattern,

    pub infill_line_spacing: f64,

    pub support_enabled: bool,

    pub support_threshold: f64,

}



impl Default for SliceConfig {

    fn default() -> Self {

        Self {

            layer_height: 0.2,

            first_layer_height: 0.2,

            perimeter_count: 3,

            infill_density: 0.2,

            infill_pattern: InfillPattern::Rectilinear,

            infill_line_spacing: 2.0,

            support_enabled: true,

            support_threshold: 60.0, // degrees

        }

    }

}



/// The main slicer that converts a triangle mesh into slice layers

pub struct Slicer {

    config: SliceConfig,

}



impl Slicer {

    pub fn new(config: SliceConfig) -> Self {

        Self { config }

    }



    pub fn with_defaults() -> Self {

        Self::new(SliceConfig::default())

    }



    /// Slice a triangle mesh into layers

    pub fn slice(&self, mesh: &TriangleMesh) -> SliceStack {

        let mut stack = SliceStack::new(self.config.layer_height);



        if mesh.vertex_count() == 0 || mesh.triangle_count() == 0 {

            return stack;

        }



        // Compute the Z range of the mesh

        let min_z = mesh

            .vertices

            .iter()

            .map(|v| v.z)

            .fold(f64::INFINITY, f64::min);

        let max_z = mesh

            .vertices

            .iter()

            .map(|v| v.z)

            .fold(f64::NEG_INFINITY, f64::max);



        let mut z = min_z;

        let layer_height = self.config.layer_height;



        // Generate layers at regular Z intervals

        while z <= max_z {

            let layer = self.slice_at_z(mesh, z);

            if !layer.is_empty() {

                stack.add_layer(layer);

            }

            z += layer_height;

        }



        stack

    }



    /// Slice the mesh at a specific Z height

    fn slice_at_z(&self, mesh: &TriangleMesh, z: f64) -> SliceLayer {

        let mut layer = SliceLayer::new(z, self.config.layer_height);



        // For each triangle, compute intersection with the Z plane

        // Build up 2D contours from the intersection segments

        let mut segments: Vec<(Point3, Point3)> = Vec::new();



        for tri in &mesh.triangles {

            let v0 = mesh.vertices[tri.v0 as usize];

            let v1 = mesh.vertices[tri.v1 as usize];

            let v2 = mesh.vertices[tri.v2 as usize];



            // Check if the Z plane intersects this triangle

            let z0 = v0.z;

            let z1 = v1.z;

            let z2 = v2.z;



            // Find edges that cross the Z plane

            let mut intersection_points = Vec::new();



            // Edge v0-v1

            if (z0 - z).abs() < 1e-6 {

                intersection_points.push(v0);

            } else if (z1 - z).abs() < 1e-6 {

                intersection_points.push(v1);

            } else if (z0 < z && z1 > z) || (z0 > z && z1 < z) {

                let t = (z - z0) / (z1 - z0);

                let p = Point3::new(

                    v0.x + t * (v1.x - v0.x),

                    v0.y + t * (v1.y - v0.y),

                    z,

                );

                intersection_points.push(p);

            }



            // Edge v1-v2

            if (z1 - z).abs() < 1e-6 {

                intersection_points.push(v1);

            } else if (z2 - z).abs() < 1e-6 {

                intersection_points.push(v2);

            } else if (z1 < z && z2 > z) || (z1 > z && z2 < z) {

                let t = (z - z1) / (z2 - z1);

                let p = Point3::new(

                    v1.x + t * (v2.x - v1.x),

                    v1.y + t * (v2.y - v1.y),

                    z,

                );

                intersection_points.push(p);

            }



            // Edge v2-v0

            if (z2 - z).abs() < 1e-6 {

                intersection_points.push(v2);

            } else if (z0 - z).abs() < 1e-6 {

                intersection_points.push(v0);

            } else if (z2 < z && z0 > z) || (z2 > z && z0 < z) {

                let t = (z - z2) / (z0 - z2);

                let p = Point3::new(

                    v2.x + t * (v0.x - v2.x),

                    v2.y + t * (v0.y - v2.y),

                    z,

                );

                intersection_points.push(p);

            }



            // If we have exactly 2 intersection points, this triangle contributes a segment

            if intersection_points.len() == 2 {

                segments.push((intersection_points[0], intersection_points[1]));

            }

        }



        // Connect the intersection segments into closed loops, then sort those loops into
        // outer contours and holes. A segment comes from one triangle crossing the plane, so
        // a watertight mesh yields loops where each endpoint is shared by exactly two
        // segments; following that chain is the whole algorithm.
        //
        // Endpoints are snapped to the scaled integer grid first, which is what makes the
        // joins exact: the same point computed from two adjacent triangles can differ in the
        // last bits as f64, but lands on the same integer.
        for expoly in contours_from_segments(&segments) {
            layer.add_polygon(expoly);
        }
        layer

    }

    /// Generate infill for all layers in a stack

    pub fn generate_infill_for_stack(&self, stack: &mut SliceStack) {

        for layer in &mut stack.layers {

            if layer.is_empty() {

                continue;

            }



            let infill_polys = generate_infill(

                &layer.polygons,

                self.config.infill_pattern,

                self.config.infill_line_spacing,

                0.5, // inset

            );



            for infill_poly in infill_polys {

                layer.add_infill_polygon(infill_poly);

            }

        }

    }



    /// Generate support structures for overhanging regions

    pub fn generate_support(&self, stack: &mut SliceStack, _mesh: &TriangleMesh) {

        if !self.config.support_enabled {

            return;

        }



        // Simple support generation: for each layer, detect regions where

        // the layer above has material but this layer doesn't

        // This is a simplified version - full support generation uses

        // ray casting and overhang angle analysis



        // Collect support polygons first to avoid borrow checker issues

        let mut support_polys: Vec<(usize, ExPolygon)> = Vec::new();



        for i in 1..stack.layer_count() {

            let layer = &stack.layers[i];

            // For simplicity, generate support under all polygons in this layer

            // that don't have support from below

            // (Full implementation would check overhang angles and ray cast upward)

            for expoly in &layer.polygons {

                // Create a simple support polygon (rectangular pillar)

                let support_poly = expoly.contour.clone();

                let support_expoly = ExPolygon::with_contour(support_poly);

                support_polys.push((i, support_expoly));

            }

        }



        // Apply support polygons

        for (layer_idx, support_expoly) in support_polys {

            stack.layers[layer_idx].add_support_polygon(support_expoly);

        }

    }



    /// Get the slicing configuration

    pub fn config(&self) -> &SliceConfig {

        &self.config

    }



    /// Update the slicing configuration

    pub fn set_config(&mut self, config: SliceConfig) {

        self.config = config;

    }

}



impl Default for Slicer {

    fn default() -> Self {

        Self::with_defaults()

    }

}

/// How far apart two endpoints may be and still be treated as the same point, in scaled
/// units. One micrometre: far below any printable feature, far above the rounding error of
/// interpolating the same edge from two different triangles.
const JOIN_TOLERANCE: i64 = 1_000;

/// Removes vertices that lie exactly on the line between their neighbours.
///
/// Every flat face of a mesh is at least two triangles, so a straight wall arrives as
/// several collinear segments: a plain box would otherwise carry eight vertices per layer
/// instead of four. The test is an exact integer cross product, so this only ever drops a
/// point that changes nothing about the shape.
fn drop_collinear(ring: &mut Polygon) {
    if ring.len() < 3 {
        return;
    }
    let mut kept: Vec<Point2d> = Vec::with_capacity(ring.points.len());
    let n = ring.points.len();
    for i in 0..n {
        let prev = *kept.last().unwrap_or(&ring.points[(i + n - 1) % n]);
        let cur = ring.points[i];
        let next = ring.points[(i + 1) % n];
        let cross = (cur.x as i64 - prev.x as i64) * (next.y as i64 - prev.y as i64)
            - (cur.y as i64 - prev.y as i64) * (next.x as i64 - prev.x as i64);
        if cross != 0 {
            kept.push(cur);
        }
    }
    // Closing the ring can leave the first vertex collinear with its new neighbours.
    while kept.len() >= 3 {
        let n = kept.len();
        let (prev, cur, next) = (kept[n - 1], kept[0], kept[1]);
        let cross = (cur.x as i64 - prev.x as i64) * (next.y as i64 - prev.y as i64)
            - (cur.y as i64 - prev.y as i64) * (next.x as i64 - prev.x as i64);
        if cross != 0 {
            break;
        }
        kept.remove(0);
    }
    if kept.len() >= 3 {
        ring.points = kept;
    }
}

/// Turn triangle/plane intersection segments into outer contours with their holes.
fn contours_from_segments(segments: &[(Point3, Point3)]) -> Vec<ExPolygon> {
    use std::collections::HashMap;

    let mut segs: Vec<(Point2d, Point2d)> = Vec::with_capacity(segments.len());
    for (a, b) in segments {
        let pa = Point2d::new(scale(a.x), scale(a.y));
        let pb = Point2d::new(scale(b.x), scale(b.y));
        if pa != pb {
            segs.push((pa, pb));
        }
    }
    if segs.is_empty() {
        return Vec::new();
    }

    let mut by_start: HashMap<(i32, i32), Vec<usize>> = HashMap::new();
    for (i, (a, _)) in segs.iter().enumerate() {
        by_start.entry((a.x, a.y)).or_default().push(i);
    }

    let near = |used: &[bool], p: Point2d| -> Option<usize> {
        let mut best: Option<(i64, usize)> = None;
        for (i, (a, _)) in segs.iter().enumerate() {
            if used[i] {
                continue;
            }
            let dx = (a.x as i64) - (p.x as i64);
            let dy = (a.y as i64) - (p.y as i64);
            let d = dx * dx + dy * dy;
            if d <= JOIN_TOLERANCE * JOIN_TOLERANCE && best.map_or(true, |(bd, _)| d < bd) {
                best = Some((d, i));
            }
        }
        best.map(|(_, i)| i)
    };

    let mut used = vec![false; segs.len()];
    let mut rings: Vec<Polygon> = Vec::new();
    for seed in 0..segs.len() {
        if used[seed] {
            continue;
        }
        let first = segs[seed].0;
        let mut points: Vec<Point2d> = Vec::new();
        let mut cur = seed;
        loop {
            used[cur] = true;
            points.push(segs[cur].0);
            let end = segs[cur].1;
            if end == first {
                break;
            }
            let next = by_start
                .get(&(end.x, end.y))
                .and_then(|v| v.iter().copied().find(|&i| !used[i]))
                .or_else(|| near(&used, end));
            match next {
                Some(i) => cur = i,
                None => {
                    // An open chain: the mesh is not watertight at this height, or the plane
                    // grazed an edge. Close it and let the area test below discard it if it
                    // is a sliver.
                    points.push(end);
                    break;
                }
            }
        }
        let mut ring = Polygon::with_points(points);
        ring.remove_duplicates();
        drop_collinear(&mut ring);
        if ring.len() >= 3 && ring.area().abs() > 0.0 {
            rings.push(ring);
        }
    }
    if rings.is_empty() {
        return Vec::new();
    }

    // A ring enclosed by an odd number of other rings is a hole. Loops from one plane do not
    // share vertices, so any vertex serves as a probe for containment.
    let probes: Vec<Point2d> = rings.iter().map(|r| r.first_point().unwrap()).collect();
    let depth: Vec<usize> = (0..rings.len())
        .map(|i| {
            (0..rings.len())
                .filter(|&j| j != i && rings[j].contains_point(probes[i]))
                .count()
        })
        .collect();

    let mut out: Vec<ExPolygon> = Vec::new();
    let mut slot: Vec<Option<usize>> = vec![None; rings.len()];
    for i in 0..rings.len() {
        if depth[i] % 2 == 0 {
            let mut contour = rings[i].clone();
            contour.make_counter_clockwise();
            slot[i] = Some(out.len());
            out.push(ExPolygon::with_contour(contour));
        }
    }
    for i in 0..rings.len() {
        if depth[i] % 2 != 1 {
            continue;
        }
        // Its parent is the smallest outer ring that contains it.
        let parent = (0..rings.len())
            .filter(|&j| j != i && depth[j] % 2 == 0 && rings[j].contains_point(probes[i]))
            .min_by(|&a, &b| {
                rings[a]
                    .area()
                    .abs()
                    .partial_cmp(&rings[b].area().abs())
                    .unwrap_or(std::cmp::Ordering::Equal)
            });
        if let Some(j) = parent {
            if let Some(k) = slot[j] {
                let mut hole = rings[i].clone();
                hole.make_clockwise();
                out[k].add_hole(hole);
            }
        }
    }
    out
}
