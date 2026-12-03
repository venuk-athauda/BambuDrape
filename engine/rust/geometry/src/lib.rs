//! Drape Geometry - Core geometric types for 3D printing slicing engine
//! 
//! This module provides fundamental geometric primitives used throughout the
//! BambuDrape slicing engine. It includes point, vector, matrix, and color types
//! optimized for 3D operations.

pub mod point;
pub mod vector3;
pub mod matrix4;
pub mod color;

// Re-export common types for convenience
pub use point::Point3;
pub use point::Point2d;
pub use point::Point2f;
pub use point::Point;
pub use vector3::Vector3;
pub use matrix4::Matrix4x4;
pub use color::Color;

// Constants used throughout the engine
pub mod constants {
    pub const PI: f64 = 3.141592653589793238;
    pub const EPSILON: f64 = 1e-6;
    pub const DEG_TO_RAD: f64 = PI / 180.0;
    pub const RAD_TO_DEG: f64 = 180.0 / PI;

    /// Millimetres per scaled integer unit, matching the C++ engine's SCALING_FACTOR.
    ///
    /// Every Point2d in this workspace is in these units. Mixing scaled and unscaled
    /// values is the one mistake that produces geometry which looks plausible and is
    /// wrong by a factor of a million, so convert at the boundary with scale()/unscale()
    /// and never with a literal.
    ///
    /// Point2d holds i32, which at this factor spans about +/-2147 mm. That is wider than
    /// any consumer printer but narrower than the C++ coord_t, which is i64 and switches
    /// to a coarser factor above a 2147 mm bed.
    pub const SCALING_FACTOR: f64 = 0.000001;

    /// Scaled units per millimetre: the reciprocal of SCALING_FACTOR.
    pub const SCALE: f64 = 1.0 / SCALING_FACTOR;
}

/// Millimetres to scaled integer coordinates, saturating rather than wrapping.
#[inline]
pub fn scale(mm: f64) -> i32 {
    let v = mm * constants::SCALE;
    if v >= i32::MAX as f64 {
        i32::MAX
    } else if v <= i32::MIN as f64 {
        i32::MIN
    } else {
        v.round() as i32
    }
}

/// Scaled integer coordinates back to millimetres.
#[inline]
pub fn unscale(c: i32) -> f64 {
    c as f64 * constants::SCALING_FACTOR
}

// Utility functions for geometry operations
pub mod utils {
    use super::{Point3, Vector3};

    /// Calculate distance between two points
    pub fn distance(a: &Point3, b: &Point3) -> f64 {
        let diff = Vector3::new(
            a.x - b.x,
            a.y - b.y,
            a.z - b.z,
        );
        diff.norm()
    }

    /// Calculate squared distance (faster, no sqrt)
    pub fn distance_squared(a: &Point3, b: &Point3) -> f64 {
        let diff = Vector3::new(
            a.x - b.x,
            a.y - b.y,
            a.z - b.z,
        );
        diff.norm_squared()
    }

    /// Calculate the dot product of two vectors
    pub fn dot(a: &Vector3, b: &Vector3) -> f64 {
        a.x * b.x + a.y * b.y + a.z * b.z
    }

    /// Calculate the cross product of two vectors
    pub fn cross(a: &Vector3, b: &Vector3) -> Vector3 {
        Vector3::new(
            a.y * b.z - a.z * b.y,
            a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x,
        )
    }

    /// Project point onto line (returns closest point on infinite line)
    pub fn project_point_to_line(p: &Point3, a: &Point3, b: &Point3) -> Point3 {
        let ab = Vector3::new(b.x - a.x, b.y - a.y, b.z - a.z);
        let ap = Vector3::new(p.x - a.x, p.y - a.y, p.z - a.z);
        let t = dot(&ab, &ap) / (dot(&ab, &ab).max(1e-12));
        Point3::new(a.x + t * ab.x, a.y + t * ab.y, a.z + t * ab.z)
    }

    /// Calculate normal of triangle from three vertices
    pub fn triangle_normal(a: &Point3, b: &Point3, c: &Point3) -> Vector3 {
        let ab = Vector3::new(b.x - a.x, b.y - a.y, b.z - a.z);
        let ac = Vector3::new(c.x - a.x, c.y - a.y, c.z - a.z);
        let cross = cross(&ab, &ac);
        
        // Normalize and ensure consistent winding (positive normal)
        let len = cross.norm();
        if len < 1e-12 {
            Vector3::new(0.0, 0.0, 1.0) // Default up
        } else {
            Vector3::new(cross.x / len, cross.y / len, cross.z / len)
        }
    }

    /// Check if point is inside triangle (2D projection)
    pub fn point_in_triangle_2d(px: f64, py: f64, ax: f64, ay: f64, bx: f64, by: f64, cx: f64, cy: f64) -> bool {
        // Barycentric coordinate method
        let denom = (cy - ay) * (bx - ax) - (cx - ax) * (by - ay);
        if denom.abs() < 1e-12 {
            return false; // Collinear points
        }
        
        let v0x = bx - ax;
        let v0y = by - ay;
        let v1x = cx - ax;
        let v1y = cy - ay;
        let v2x = px - ax;
        let v2y = py - ay;

        let dot00 = v0x * v0x + v0y * v0y;
        let dot01 = v0x * v1x + v0y * v1y;
        let dot02 = v0x * v2x + v0y * v2y;
        let dot11 = v1x * v1x + v1y * v1y;
        let dot12 = v1x * v2x + v1y * v2y;
        let _dot22 = v2x * v2x + v2y * v2y;

        let inv_denom = 1.0 / denom;
        let u = (dot11 * dot02 - dot01 * dot12) * inv_denom;
        let v = (dot00 * dot12 - dot01 * dot02) * inv_denom;

        u >= 0.0 && v >= 0.0 && u + v <= 1.0
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use super::utils::{distance, dot, cross};

    #[test]
    fn test_distance() {
        let p1 = Point3::new(0.0, 0.0, 0.0);
        let p2 = Point3::new(3.0, 4.0, 0.0);
        assert!((distance(&p1, &p2) - 5.0).abs() < 1e-6);
    }

    #[test]
    fn test_dot_product() {
        let a = Vector3::new(1.0, 2.0, 3.0);
        let b = Vector3::new(4.0, 5.0, 6.0);
        let result = dot(&a, &b);
        assert!((result - 32.0).abs() < 1e-6);
    }

    #[test]
    fn test_cross_product() {
        let a = Vector3::new(1.0, 0.0, 0.0);
        let b = Vector3::new(0.0, 1.0, 0.0);
        let result = cross(&a, &b);
        assert!((result.z - 1.0).abs() < 1e-6);
        assert!((result.x).abs() < 1e-6);
        assert!((result.y).abs() < 1e-6);
    }
}