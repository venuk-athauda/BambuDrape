//! Triangle mesh data structure
//!
//! Mirrors the C++ TriangleMesh class from libslic3r/TriangleMesh.cpp/.hpp

use drape_geometry::{Point3, Vector3};

/// A single triangle with three vertex indices and a normal
#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct Triangle {
    pub v0: u32,
    pub v1: u32,
    pub v2: u32,
    pub normal: Vector3,
}

impl Triangle {
    pub fn new(v0: u32, v1: u32, v2: u32) -> Self {
        Self {
            v0,
            v1,
            v2,
            normal: Vector3::new(0.0, 0.0, 0.0),
        }
    }

    pub fn with_normal(v0: u32, v1: u32, v2: u32, normal: Vector3) -> Self {
        Self { v0, v1, v2, normal }
    }

    /// Compute the normal from vertex positions
    pub fn compute_normal(&self, vertices: &[Point3]) -> Vector3 {
        let a = vertices[self.v0 as usize];
        let b = vertices[self.v1 as usize];
        let c = vertices[self.v2 as usize];
        let ab = Vector3::from(b - a);
        let ac = Vector3::from(c - a);
        ab.cross(&ac).normalized()
    }
}

/// Axis-aligned bounding box
#[derive(Clone, Copy, Debug, Default)]
#[repr(C)]
pub struct Aabb {
    pub min: Point3,
    pub max: Point3,
}

impl Aabb {
    pub fn new(min: Point3, max: Point3) -> Self {
        Self { min, max }
    }

    pub fn empty() -> Self {
        Self {
            min: Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY),
            max: Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY),
        }
    }

    pub fn merge_point(&mut self, p: Point3) {
        self.min.x = self.min.x.min(p.x);
        self.min.y = self.min.y.min(p.y);
        self.min.z = self.min.z.min(p.z);
        self.max.x = self.max.x.max(p.x);
        self.max.y = self.max.y.max(p.y);
        self.max.z = self.max.z.max(p.z);
    }

    pub fn merge_aabb(&mut self, other: &Aabb) {
        self.merge_point(other.min);
        self.merge_point(other.max);
    }

    pub fn is_empty(&self) -> bool {
        self.min.x > self.max.x || self.min.y > self.max.y || self.min.z > self.max.z
    }

    pub fn center(&self) -> Point3 {
        Point3::new(
            (self.min.x + self.max.x) * 0.5,
            (self.min.y + self.max.y) * 0.5,
            (self.min.z + self.max.z) * 0.5,
        )
    }

    pub fn diagonal(&self) -> Vector3 {
        Vector3::from(self.max - self.min)
    }

    pub fn volume(&self) -> f64 {
        let d = self.diagonal();
        d.x * d.y * d.z
    }

    pub fn contains_point(&self, p: Point3) -> bool {
        p.x >= self.min.x && p.x <= self.max.x
            && p.y >= self.min.y && p.y <= self.max.y
            && p.z >= self.min.z && p.z <= self.max.z
    }

    pub fn intersects_aabb(&self, other: &Aabb) -> bool {
        self.min.x <= other.max.x && self.max.x >= other.min.x
            && self.min.y <= other.max.y && self.max.y >= other.min.y
            && self.min.z <= other.max.z && self.max.z >= other.min.z
    }
}

/// Triangle mesh data structure
#[derive(Clone, Debug)]
pub struct TriangleMesh {
    pub vertices: Vec<Point3>,
    pub triangles: Vec<Triangle>,
    pub normals: Vec<Vector3>, // per-vertex normals
    pub aabb: Aabb,
}

impl TriangleMesh {
    pub fn new() -> Self {
        Self {
            vertices: Vec::new(),
            triangles: Vec::new(),
            normals: Vec::new(),
            aabb: Aabb::empty(),
        }
    }

    pub fn with_capacity(vertex_count: usize, triangle_count: usize) -> Self {
        Self {
            vertices: Vec::with_capacity(vertex_count),
            triangles: Vec::with_capacity(triangle_count),
            normals: Vec::with_capacity(vertex_count),
            aabb: Aabb::empty(),
        }
    }

    pub fn vertex_count(&self) -> usize {
        self.vertices.len()
    }

    pub fn triangle_count(&self) -> usize {
        self.triangles.len()
    }

    pub fn add_vertex(&mut self, p: Point3) -> u32 {
        let idx = self.vertices.len() as u32;
        self.vertices.push(p);
        self.normals.push(Vector3::new(0.0, 0.0, 0.0));
        self.aabb.merge_point(p);
        idx
    }

    pub fn add_triangle(&mut self, v0: u32, v1: u32, v2: u32) -> usize {
        let tri = Triangle::new(v0, v1, v2);
        let tri_normal = tri.compute_normal(&self.vertices);
        let tri_with_normal = Triangle::with_normal(v0, v1, v2, tri_normal);
        let idx = self.triangles.len();
        self.triangles.push(tri_with_normal);
        idx
    }

    pub fn compute_bounding_box(&mut self) {
        let mut aabb = Aabb::empty();
        for p in &self.vertices {
            aabb.merge_point(*p);
        }
        self.aabb = aabb;
    }

    pub fn compute_vertex_normals(&mut self) {
        // Reset normals
        for n in &mut self.normals {
            *n = Vector3::new(0.0, 0.0, 0.0);
        }

        // Accumulate face normals weighted by area
        for tri in &self.triangles {
            let a = self.vertices[tri.v0 as usize];
            let b = self.vertices[tri.v1 as usize];
            let c = self.vertices[tri.v2 as usize];
            let ab = Vector3::from(b - a);
            let ac = Vector3::from(c - a);
            let normal = ab.cross(&ac);

            self.normals[tri.v0 as usize] = self.normals[tri.v0 as usize] + normal;
            self.normals[tri.v1 as usize] = self.normals[tri.v1 as usize] + normal;
            self.normals[tri.v2 as usize] = self.normals[tri.v2 as usize] + normal;
        }

        // Normalize
        for n in &mut self.normals {
            *n = n.normalized();
        }
    }

    pub fn get_triangle_normal(&self, tri_idx: usize) -> Option<Vector3> {
        self.triangles.get(tri_idx).map(|t| t.normal)
    }

    pub fn is_valid(&self) -> bool {
        for tri in &self.triangles {
            if tri.v0 as usize >= self.vertices.len()
                || tri.v1 as usize >= self.vertices.len()
                || tri.v2 as usize >= self.vertices.len()
            {
                return false;
            }
        }
        true
    }

    pub fn clear(&mut self) {
        self.vertices.clear();
        self.triangles.clear();
        self.normals.clear();
        self.aabb = Aabb::empty();
    }
}

impl Default for TriangleMesh {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_triangle_mesh_add_vertex() {
        let mut mesh = TriangleMesh::new();
        let idx = mesh.add_vertex(Point3::new(0.0, 0.0, 0.0));
        assert_eq!(idx, 0);
        assert_eq!(mesh.vertex_count(), 1);
    }

    #[test]
    fn test_triangle_mesh_add_triangle() {
        let mut mesh = TriangleMesh::new();
        let v0 = mesh.add_vertex(Point3::new(0.0, 0.0, 0.0));
        let v1 = mesh.add_vertex(Point3::new(1.0, 0.0, 0.0));
        let v2 = mesh.add_vertex(Point3::new(0.0, 1.0, 0.0));
        let tri_idx = mesh.add_triangle(v0, v1, v2);
        assert_eq!(tri_idx, 0);
        assert_eq!(mesh.triangle_count(), 1);
    }

    #[test]
    fn test_aabb_merge() {
        let mut aabb = Aabb::empty();
        aabb.merge_point(Point3::new(0.0, 0.0, 0.0));
        aabb.merge_point(Point3::new(1.0, 1.0, 1.0));
        assert!(!aabb.is_empty());
        assert!(aabb.contains_point(Point3::new(0.5, 0.5, 0.5)));
        assert!(!aabb.contains_point(Point3::new(2.0, 2.0, 2.0)));
    }

    #[test]
    fn test_triangle_normal() {
        let mut mesh = TriangleMesh::new();
        let v0 = mesh.add_vertex(Point3::new(0.0, 0.0, 0.0));
        let v1 = mesh.add_vertex(Point3::new(1.0, 0.0, 0.0));
        let v2 = mesh.add_vertex(Point3::new(0.0, 1.0, 0.0));
        mesh.add_triangle(v0, v1, v2);
        let normal = mesh.get_triangle_normal(0).unwrap();
        assert!((normal.z - 1.0).abs() < 1e-6);
    }
}