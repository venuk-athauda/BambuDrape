//! Distance and intersection utility functions
//!
//! Mirrors utility functions from libslic3r/utils.cpp

use drape_geometry::{Point3, Point2f, Point2d, Vector3};
use drape_geometry::constants::EPSILON;

/// Calculate Euclidean distance between two 3D points
pub fn distance_3d(a: &Point3, b: &Point3) -> f64 {
    let dx = a.x - b.x;
    let dy = a.y - b.y;
    let dz = a.z - b.z;
    (dx * dx + dy * dy + dz * dz).sqrt()
}

/// Calculate squared Euclidean distance between two 3D points (faster, no sqrt)
pub fn distance_squared_3d(a: &Point3, b: &Point3) -> f64 {
    let dx = a.x - b.x;
    let dy = a.y - b.y;
    let dz = a.z - b.z;
    dx * dx + dy * dy + dz * dz
}

/// Calculate Euclidean distance between two 2D points (float)
pub fn distance_2f(a: &Point2f, b: &Point2f) -> f64 {
    let dx = a.x - b.x;
    let dy = a.y - b.y;
    (dx * dx + dy * dy).sqrt()
}

/// Calculate squared Euclidean distance between two 2D points (float)
pub fn distance_squared_2f(a: &Point2f, b: &Point2f) -> f64 {
    let dx = a.x - b.x;
    let dy = a.y - b.y;
    dx * dx + dy * dy
}

/// Calculate Euclidean distance between two 2D points (integer)
pub fn distance_2d(a: &Point2d, b: &Point2d) -> f64 {
    let dx = (a.x - b.x) as f64;
    let dy = (a.y - b.y) as f64;
    (dx * dx + dy * dy).sqrt()
}

/// Calculate squared Euclidean distance between two 2D points (integer)
pub fn distance_squared_2d(a: &Point2d, b: &Point2d) -> f64 {
    let dx = (a.x - b.x) as f64;
    let dy = (a.y - b.y) as f64;
    dx * dx + dy * dy
}

/// Distance from a point to a line segment (3D)
/// Returns the distance and the closest point on the segment
pub fn point_to_segment_distance_3d(p: &Point3, a: &Point3, b: &Point3) -> (f64, Point3) {
    let ab = Vector3::from(*b - *a);
    let ap = Vector3::from(*p - *a);
    let l2 = ab.norm_squared();

    if l2 < EPSILON {
        return (distance_3d(p, a), *a);
    }

    let mut t = ap.dot(&ab) / l2;
    t = t.clamp(0.0, 1.0);

    let closest = Point3::new(
        a.x + t * ab.x,
        a.y + t * ab.y,
        a.z + t * ab.z,
    );

    (distance_3d(p, &closest), closest)
}

/// Distance from a point to an infinite line (3D)
pub fn point_to_line_distance_3d(p: &Point3, a: &Point3, b: &Point3) -> f64 {
    let ab = Vector3::from(*b - *a);
    let ap = Vector3::from(*p - *a);
    let cross = ab.cross(&ap);
    cross.norm() / ab.norm()
}

/// Distance from a point to a line segment (2D float)
pub fn point_to_segment_distance_2f(p: &Point2f, a: &Point2f, b: &Point2f) -> f64 {
    let ab_x = b.x - a.x;
    let ab_y = b.y - a.y;
    let ap_x = p.x - a.x;
    let ap_y = p.y - a.y;
    let l2 = ab_x * ab_x + ab_y * ab_y;

    if l2 < EPSILON {
        return distance_2f(p, a);
    }

    let mut t = (ap_x * ab_x + ap_y * ab_y) / l2;
    t = t.clamp(0.0, 1.0);

    let closest_x = a.x + t * ab_x;
    let closest_y = a.y + t * ab_y;

    distance_2f(p, &Point2f::new(closest_x, closest_y))
}

/// Compute the normal of a triangle given three vertices
pub fn triangle_normal(a: &Point3, b: &Point3, c: &Point3) -> Vector3 {
    let ab = Vector3::from(*b - *a);
    let ac = Vector3::from(*c - *a);
    ab.cross(&ac).normalized()
}

/// Compute the area of a triangle given three vertices (3D)
pub fn triangle_area_3d(a: &Point3, b: &Point3, c: &Point3) -> f64 {
    let ab = Vector3::from(*b - *a);
    let ac = Vector3::from(*c - *a);
    ab.cross(&ac).norm() * 0.5
}

/// Compute the area of a triangle given three vertices (2D)
pub fn triangle_area_2d(a: &Point2f, b: &Point2f, c: &Point2f) -> f64 {
    0.5 * ((b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y)).abs()
}

/// Check if three points are collinear (within tolerance)
pub fn are_collinear(a: &Point2f, b: &Point2f, c: &Point2f) -> bool {
    triangle_area_2d(a, b, c) < EPSILON
}

/// Check if a point is inside a triangle (2D, using barycentric coordinates)
pub fn point_in_triangle_2d(p: &Point2f, a: &Point2f, b: &Point2f, c: &Point2f) -> bool {
    let denom = (c.y - a.y) * (b.x - a.x) - (c.x - a.x) * (b.y - a.y);
    if denom.abs() < EPSILON {
        return false;
    }

    let v0x = b.x - a.x;
    let v0y = b.y - a.y;
    let v1x = c.x - a.x;
    let v1y = c.y - a.y;
    let v2x = p.x - a.x;
    let v2y = p.y - a.y;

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

/// Project a 3D point onto a line defined by two points (returns closest point on infinite line)
pub fn project_point_to_line(p: &Point3, a: &Point3, b: &Point3) -> Point3 {
    let ab = Vector3::from(*b - *a);
    let ap = Vector3::from(*p - *a);
    let t = ap.dot(&ab) / (ab.dot(&ab).max(1e-12));
    Point3::new(a.x + t * ab.x, a.y + t * ab.y, a.z + t * ab.z)
}

/// Sign of the area of triangle (a, b, c) - used for winding order
pub fn signed_area_2d(a: &Point2f, b: &Point2f, c: &Point2f) -> f64 {
    (b.x - a.x) * (c.y - a.y) - (c.x - a.x) * (b.y - a.y)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_distance_3d() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(3.0, 4.0, 0.0);
        assert!((distance_3d(&a, &b) - 5.0).abs() < 1e-6);
    }

    #[test]
    fn test_point_to_segment_distance() {
        let p = Point3::new(1.0, 1.0, 0.0);
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(2.0, 0.0, 0.0);
        let (dist, closest) = point_to_segment_distance_3d(&p, &a, &b);
        assert!((dist - 1.0).abs() < 1e-6);
        assert!((closest.x - 1.0).abs() < 1e-6);
        assert!((closest.y).abs() < 1e-6);
    }

    #[test]
    fn test_point_in_triangle() {
        let p = Point2f::new(0.25, 0.25);
        let a = Point2f::new(0.0, 0.0);
        let b = Point2f::new(1.0, 0.0);
        let c = Point2f::new(0.0, 1.0);
        assert!(point_in_triangle_2d(&p, &a, &b, &c));

        let p_out = Point2f::new(2.0, 2.0);
        assert!(!point_in_triangle_2d(&p_out, &a, &b, &c));
    }

    #[test]
    fn test_triangle_area() {
        let a = Point3::new(0.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        let c = Point3::new(0.0, 1.0, 0.0);
        assert!((triangle_area_3d(&a, &b, &c) - 0.5).abs() < 1e-6);
    }

    #[test]
    fn test_signed_area() {
        let a = Point2f::new(0.0, 0.0);
        let b = Point2f::new(1.0, 0.0);
        let c = Point2f::new(0.0, 1.0);
        assert!((signed_area_2d(&a, &b, &c) - 1.0).abs() < 1e-6);

        // Clockwise
        let c2 = Point2f::new(0.0, -1.0);
        assert!((signed_area_2d(&a, &b, &c2) + 1.0).abs() < 1e-6);
    }
}