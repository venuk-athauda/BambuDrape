//! AABB tree for spatial queries on triangle meshes
//!
//! Mirrors the C++ AABBTreeLines from libslic3r/AABBTreeLines.hpp

use crate::{TriangleMesh, Triangle, Aabb};
use drape_geometry::{Point3, Vector3};
use drape_geometry::constants::EPSILON;

/// A node in the AABB tree
#[derive(Clone, Debug)]
enum AabbTreeNode {
    Leaf {
        aabb: Aabb,
        triangle_indices: Vec<usize>,
    },
    Internal {
        aabb: Aabb,
        left: Box<AabbTreeNode>,
        right: Box<AabbTreeNode>,
    },
}

/// AABB tree for fast spatial queries
#[derive(Clone, Debug)]
pub struct AabbTree {
    root: Option<Box<AabbTreeNode>>,
    triangles: Vec<Triangle>,
    vertices: Vec<Point3>,
}

impl AabbTree {
    pub fn new() -> Self {
        Self {
            root: None,
            triangles: Vec::new(),
            vertices: Vec::new(),
        }
    }

    pub fn from_mesh(mesh: &TriangleMesh) -> Self {
        let mut tree = Self {
            root: None,
            triangles: mesh.triangles.clone(),
            vertices: mesh.vertices.clone(),
        };

        let triangle_indices: Vec<usize> = (0..mesh.triangles.len()).collect();
        tree.root = tree.build_recursive(&triangle_indices, 0);
        tree
    }

    fn build_recursive(&mut self, indices: &[usize], depth: usize) -> Option<Box<AabbTreeNode>> {
        if indices.is_empty() {
            return None;
        }

        let mut aabb = Aabb::empty();
        for &idx in indices {
            let tri = &self.triangles[idx];
            for &vi in &[tri.v0, tri.v1, tri.v2] {
                let p = self.vertices[vi as usize];
                aabb.merge_point(p);
            }
        }

        if indices.len() <= 8 || depth >= 32 {
            return Some(Box::new(AabbTreeNode::Leaf {
                aabb,
                triangle_indices: indices.to_vec(),
            }));
        }

        let diag = aabb.diagonal();
        let axis = if diag.x >= diag.y && diag.x >= diag.z {
            0
        } else if diag.y >= diag.z {
            1
        } else {
            2
        };

        let centroid = aabb.center();
        let mid = match axis {
            0 => centroid.x,
            1 => centroid.y,
            _ => centroid.z,
        };

        let mut left_indices: Vec<usize> = Vec::new();
        let mut right_indices: Vec<usize> = Vec::new();

        for &idx in indices {
            let tri = &self.triangles[idx];
            let tri_center = Point3::new(
                (self.vertices[tri.v0 as usize].x
                    + self.vertices[tri.v1 as usize].x
                    + self.vertices[tri.v2 as usize].x)
                    / 3.0,
                (self.vertices[tri.v0 as usize].y
                    + self.vertices[tri.v1 as usize].y
                    + self.vertices[tri.v2 as usize].y)
                    / 3.0,
                (self.vertices[tri.v0 as usize].z
                    + self.vertices[tri.v1 as usize].z
                    + self.vertices[tri.v2 as usize].z)
                    / 3.0,
            );
            let tc = match axis {
                0 => tri_center.x,
                1 => tri_center.y,
                _ => tri_center.z,
            };
            if tc <= mid {
                left_indices.push(idx);
            } else {
                right_indices.push(idx);
            }
        }

        if left_indices.is_empty() || right_indices.is_empty() {
            return Some(Box::new(AabbTreeNode::Leaf {
                aabb,
                triangle_indices: indices.to_vec(),
            }));
        }

        let left = self.build_recursive(&left_indices, depth + 1);
        let right = self.build_recursive(&right_indices, depth + 1);

        match (left, right) {
            (Some(l), Some(r)) => Some(Box::new(AabbTreeNode::Internal {
                aabb,
                left: l,
                right: r,
            })),
            (Some(l), None) => Some(l),
            (None, Some(r)) => Some(r),
            (None, None) => None,
        }
    }

    /// Find all triangles whose AABB intersects the given AABB
    pub fn query_aabb(&self, query_aabb: &Aabb) -> Vec<usize> {
        let mut results = Vec::new();
        self.query_aabb_recursive(self.root.as_deref(), query_aabb, &mut results);
        results
    }

    fn query_aabb_recursive(
        &self,
        node: Option<&AabbTreeNode>,
        query_aabb: &Aabb,
        results: &mut Vec<usize>,
    ) {
        let Some(node) = node else { return };

        match node {
            AabbTreeNode::Leaf { aabb, triangle_indices } => {
                if aabb.intersects_aabb(query_aabb) {
                    for &idx in triangle_indices {
                        results.push(idx);
                    }
                }
            }
            AabbTreeNode::Internal { aabb, left, right } => {
                if !aabb.intersects_aabb(query_aabb) {
                    return;
                }
                self.query_aabb_recursive(Some(left.as_ref()), query_aabb, results);
                self.query_aabb_recursive(Some(right.as_ref()), query_aabb, results);
            }
        }
    }

    /// Find all triangles whose AABB contains the given point
    pub fn query_point(&self, p: Point3) -> Vec<usize> {
        let mut results = Vec::new();
        self.query_point_recursive(self.root.as_deref(), p, &mut results);
        results
    }

    fn query_point_recursive(
        &self,
        node: Option<&AabbTreeNode>,
        p: Point3,
        results: &mut Vec<usize>,
    ) {
        let Some(node) = node else { return };

        match node {
            AabbTreeNode::Leaf { aabb, triangle_indices } => {
                if aabb.contains_point(p) {
                    for &idx in triangle_indices {
                        results.push(idx);
                    }
                }
            }
            AabbTreeNode::Internal { aabb, left, right } => {
                if !aabb.contains_point(p) {
                    return;
                }
                self.query_point_recursive(Some(left.as_ref()), p, results);
                self.query_point_recursive(Some(right.as_ref()), p, results);
            }
        }
    }

    /// Ray-triangle intersection query (simplified - returns triangle indices whose AABB the ray passes through)
    pub fn query_ray(&self, origin: Point3, direction: Vector3) -> Vec<usize> {
        let dir = direction.normalized();
        let inv_dir = Vector3::new(
            if dir.x.abs() < EPSILON { f64::INFINITY } else { 1.0 / dir.x },
            if dir.y.abs() < EPSILON { f64::INFINITY } else { 1.0 / dir.y },
            if dir.z.abs() < EPSILON { f64::INFINITY } else { 1.0 / dir.z },
        );

        let mut results = Vec::new();
        self.query_ray_recursive(self.root.as_deref(), origin, dir, inv_dir, &mut results);
        results
    }

    fn query_ray_recursive(
        &self,
        node: Option<&AabbTreeNode>,
        origin: Point3,
        dir: Vector3,
        inv_dir: Vector3,
        results: &mut Vec<usize>,
    ) {
        let Some(node) = node else { return };

        match node {
            AabbTreeNode::Leaf { aabb, triangle_indices } => {
                if Self::ray_aabb_intersect(origin, dir, inv_dir, aabb) {
                    for &idx in triangle_indices {
                        results.push(idx);
                    }
                }
            }
            AabbTreeNode::Internal { aabb, left, right } => {
                if !Self::ray_aabb_intersect(origin, dir, inv_dir, aabb) {
                    return;
                }
                self.query_ray_recursive(Some(left.as_ref()), origin, dir, inv_dir, results);
                self.query_ray_recursive(Some(right.as_ref()), origin, dir, inv_dir, results);
            }
        }
    }

    fn ray_aabb_intersect(origin: Point3, _dir: Vector3, inv_dir: Vector3, aabb: &Aabb) -> bool {
        let mut t_min = (aabb.min.x - origin.x) * inv_dir.x;
        let mut t_max = (aabb.max.x - origin.x) * inv_dir.x;
        if inv_dir.x < 0.0 {
            std::mem::swap(&mut t_min, &mut t_max);
        }

        let mut t_min_y = (aabb.min.y - origin.y) * inv_dir.y;
        let mut t_max_y = (aabb.max.y - origin.y) * inv_dir.y;
        if inv_dir.y < 0.0 {
            std::mem::swap(&mut t_min_y, &mut t_max_y);
        }

        if t_min > t_max_y || t_min_y > t_max {
            return false;
        }
        if t_min_y > t_min {
            t_min = t_min_y;
        }
        if t_max_y < t_max {
            t_max = t_max_y;
        }

        let mut t_min_z = (aabb.min.z - origin.z) * inv_dir.z;
        let mut t_max_z = (aabb.max.z - origin.z) * inv_dir.z;
        if inv_dir.z < 0.0 {
            std::mem::swap(&mut t_min_z, &mut t_max_z);
        }

        if t_min > t_max_z || t_min_z > t_max {
            return false;
        }

        t_max >= 0.0
    }
}

impl Default for AabbTree {
    fn default() -> Self {
        Self::new()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_aabb_tree_from_mesh() {
        let mut mesh = TriangleMesh::new();
        let v0 = mesh.add_vertex(Point3::new(0.0, 0.0, 0.0));
        let v1 = mesh.add_vertex(Point3::new(10.0, 0.0, 0.0));
        let v2 = mesh.add_vertex(Point3::new(0.0, 10.0, 0.0));
        let v3 = mesh.add_vertex(Point3::new(100.0, 100.0, 0.0));
        let v4 = mesh.add_vertex(Point3::new(110.0, 100.0, 0.0));
        let v5 = mesh.add_vertex(Point3::new(100.0, 110.0, 0.0));
        let v6 = mesh.add_vertex(Point3::new(200.0, 200.0, 0.0));
        let v7 = mesh.add_vertex(Point3::new(210.0, 200.0, 0.0));
        let v8 = mesh.add_vertex(Point3::new(200.0, 210.0, 0.0));
        let v9 = mesh.add_vertex(Point3::new(300.0, 300.0, 0.0));
        let v10 = mesh.add_vertex(Point3::new(310.0, 300.0, 0.0));
        let v11 = mesh.add_vertex(Point3::new(300.0, 310.0, 0.0));
        mesh.add_triangle(v0, v1, v2);
        mesh.add_triangle(v3, v4, v5);
        mesh.add_triangle(v6, v7, v8);
        mesh.add_triangle(v9, v10, v11);

        let tree = AabbTree::from_mesh(&mesh);

        // Query near first triangle - triangle 0 should be in results
        let results = tree.query_aabb(&Aabb::new(
            Point3::new(-1.0, -1.0, -1.0),
            Point3::new(11.0, 11.0, 1.0),
        ));
        assert!(results.contains(&0), "Triangle 0 should be in query results");

        // Query near second triangle - triangle 1 should be in results
        let results = tree.query_aabb(&Aabb::new(
            Point3::new(99.0, 99.0, -1.0),
            Point3::new(111.0, 111.0, 1.0),
        ));
        assert!(results.contains(&1), "Triangle 1 should be in query results");

        // Query far from all triangles - should be empty
        let results = tree.query_aabb(&Aabb::new(
            Point3::new(-500.0, -500.0, -1.0),
            Point3::new(-490.0, -490.0, 1.0),
        ));
        assert!(results.is_empty(), "Far query should return no results");
    }

    #[test]
    fn test_aabb_tree_query_point() {
        let mut mesh = TriangleMesh::new();
        let v0 = mesh.add_vertex(Point3::new(0.0, 0.0, 0.0));
        let v1 = mesh.add_vertex(Point3::new(10.0, 0.0, 0.0));
        let v2 = mesh.add_vertex(Point3::new(0.0, 10.0, 0.0));
        mesh.add_triangle(v0, v1, v2);

        let tree = AabbTree::from_mesh(&mesh);
        let results = tree.query_point(Point3::new(5.0, 5.0, 0.0));
        assert!(results.contains(&0));
    }
}