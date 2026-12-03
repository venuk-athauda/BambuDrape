//! 2D Polygon type for slicing operations
//!
//! Mirrors the C++ Polygon class from libslic3r/Polygon.hpp
//! Uses Point2d (i32 coordinates) matching C++ coord_t for precision.

use drape_geometry::Point2d;
use drape_geometry::constants::EPSILON;
use drape_mesh::Aabb;

/// A 2D polygon defined by a closed ring of points
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Polygon {
    pub points: Vec<Point2d>,
}

impl Polygon {
    pub fn new() -> Self {
        Self { points: Vec::new() }
    }

    pub fn with_points(points: Vec<Point2d>) -> Self {
        Self { points }
    }

    pub fn len(&self) -> usize {
        self.points.len()
    }

    pub fn is_empty(&self) -> bool {
        self.points.is_empty()
    }

    pub fn is_valid(&self) -> bool {
        self.points.len() >= 3
    }

    pub fn first_point(&self) -> Option<Point2d> {
        self.points.first().copied()
    }

    pub fn last_point(&self) -> Option<Point2d> {
        self.points.last().copied()
    }
    /// Calculate the signed area of the polygon (shoelace formula)
    /// Positive area = counter-clockwise winding
    pub fn area(&self) -> f64 {
        if self.points.len() < 3 {
            return 0.0;
        }
        let mut area = 0.0;
        let n = self.points.len();
        for i in 0..n {
            let j = (i + 1) % n;
            area += (self.points[i].x as f64) * (self.points[j].y as f64)
                - (self.points[j].x as f64) * (self.points[i].y as f64);
        }
        area * 0.5
    }

    /// Check if polygon has counter-clockwise winding
    pub fn is_counter_clockwise(&self) -> bool {
        self.area() > 0.0
    }

    /// Check if polygon has clockwise winding
    pub fn is_clockwise(&self) -> bool {
        self.area() < 0.0
    }

    /// Make the polygon counter-clockwise
    pub fn make_counter_clockwise(&mut self) {
        if self.is_clockwise() {
            self.points.reverse();
        }
    }

    /// Make the polygon clockwise
    pub fn make_clockwise(&mut self) {
        if self.is_counter_clockwise() {
            self.points.reverse();
        }
    }

    /// Compute the bounding box of the polygon
    pub fn bounding_box(&self) -> Aabb {
        let mut aabb = Aabb::empty();
        for p in &self.points {
            aabb.merge_point(drape_geometry::Point3::new(p.x as f64, p.y as f64, 0.0));
        }
        aabb
    }

    /// Check if a point is inside the polygon (ray casting algorithm)
    pub fn contains_point(&self, p: Point2d) -> bool {
        if self.points.len() < 3 {
            return false;
        }

        let mut inside = false;
        let n = self.points.len();
        let mut j = n - 1;

        for i in 0..n {
            let pi = self.points[i];
            let pj = self.points[j];
            if ((pi.y > p.y) != (pj.y > p.y))
                && ((p.x as f64) < (pj.x - pi.x) as f64 * (p.y - pi.y) as f64 / (pj.y - pi.y) as f64 + pi.x as f64)
            {
                inside = !inside;
            }
            j = i;
        }
        inside
    }

    /// Reverse the point order
    pub fn reverse(&mut self) {
        self.points.reverse();
    }

    /// Scale the polygon by a factor
    pub fn scale(&mut self, factor: f64) {
        for p in &mut self.points {
            p.x = (p.x as f64 * factor) as i32;
            p.y = (p.y as f64 * factor) as i32;
        }
    }

    /// Translate the polygon by a vector
    pub fn translate(&mut self, dx: i32, dy: i32) {
        for p in &mut self.points {
            p.x += dx;
            p.y += dy;
        }
    }

    /// Rotate the polygon around the origin by angle (radians)
    pub fn rotate(&mut self, angle_rad: f64) {
        let cos_a = angle_rad.cos();
        let sin_a = angle_rad.sin();
        for p in &mut self.points {
            let x = p.x as f64;
            let y = p.y as f64;
            p.x = (x * cos_a - y * sin_a) as i32;
            p.y = (x * sin_a + y * cos_a) as i32;
        }
    }

    /// Get the lines/edges of the polygon
    pub fn lines(&self) -> Vec<(Point2d, Point2d)> {
        let mut lines = Vec::new();
        let n = self.points.len();
        if n < 2 {
            return lines;
        }
        for i in 0..n {
            let j = (i + 1) % n;
            lines.push((self.points[i], self.points[j]));
        }
        lines
    }

    /// Add a point to the polygon
    pub fn push(&mut self, p: Point2d) {
        self.points.push(p);
    }

    /// Remove duplicate consecutive points
    pub fn remove_duplicates(&mut self) {
        if self.points.len() < 2 {
            return;
        }
        self.points.dedup();
        // Also check if first and last are the same
        if self.points.len() > 1 && self.points.first() == self.points.last() {
            self.points.pop();
        }
    }

    /// Douglas-Peucker line simplification
    pub fn douglas_peucker(&mut self, tolerance: f64) {
        if self.points.len() < 3 {
            return;
        }
        // Keep first point, simplify, keep last point
        let first = self.points[0];
        let last = *self.points.last().unwrap();
        let simplified = douglas_peucker_simplify(&self.points, tolerance);
        self.points = simplified;
        // Ensure first and last are preserved
        if self.points.first() != Some(&first) {
            self.points.insert(0, first);
        }
        if self.points.last() != Some(&last) {
            self.points.push(last);
        }
    }
}

/// Douglas-Peucker algorithm for line simplification
fn douglas_peucker_simplify(points: &[Point2d], tolerance: f64) -> Vec<Point2d> {
    if points.len() < 3 {
        return points.to_vec();
    }

    let mut result = Vec::new();
    douglas_peucker_recursive(points, 0, points.len() - 1, tolerance, &mut result);

    // Remove consecutive duplicates
    result.dedup();
    result
}

fn douglas_peucker_recursive(
    points: &[Point2d],
    start: usize,
    end: usize,
    tolerance: f64,
    result: &mut Vec<Point2d>,
) {
    if end - start < 1 {
        return;
    }

    // Find the point with maximum distance from the line segment
    let start_pt = points[start];
    let end_pt = points[end];
    let mut max_dist = 0.0;
    let mut max_idx = start;

    for i in (start + 1)..end {
        let dist = point_to_segment_distance_2d(&points[i], &start_pt, &end_pt);
        if dist > max_dist {
            max_dist = dist;
            max_idx = i;
        }
    }

    if max_dist > tolerance {
        douglas_peucker_recursive(points, start, max_idx, tolerance, result);
        douglas_peucker_recursive(points, max_idx, end, tolerance, result);
    } else {
        if result.is_empty() || result.last() != Some(&start_pt) {
            result.push(start_pt);
        }
        result.push(end_pt);
    }
}

fn point_to_segment_distance_2d(p: &Point2d, a: &Point2d, b: &Point2d) -> f64 {
    let ab_x = (b.x - a.x) as f64;
    let ab_y = (b.y - a.y) as f64;
    let ap_x = (p.x - a.x) as f64;
    let ap_y = (p.y - a.y) as f64;
    let l2 = ab_x * ab_x + ab_y * ab_y;

    if l2 < EPSILON {
        return ((ap_x * ap_x + ap_y * ap_y) as f64).sqrt();
    }

    let mut t = (ap_x * ab_x + ap_y * ab_y) / l2;
    t = t.clamp(0.0, 1.0);

    let closest_x = a.x as f64 + t * ab_x;
    let closest_y = a.y as f64 + t * ab_y;

    let dx = p.x as f64 - closest_x;
    let dy = p.y as f64 - closest_y;
    (dx * dx + dy * dy).sqrt()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_polygon_area() {
        // Square: (0,0), (10,0), (10,10), (0,10) - CCW, area = 100
        let poly = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        assert!((poly.area() - 100.0).abs() < 1e-6);
        assert!(poly.is_counter_clockwise());
    }

    #[test]
    fn test_polygon_clockwise() {
        // Square: (0,0), (0,10), (10,10), (10,0) - CW, area = -100
        let poly = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(0, 10),
            Point2d::new(10, 10),
            Point2d::new(10, 0),
        ]);
        assert!((poly.area() - (-100.0)).abs() < 1e-6);
        assert!(poly.is_clockwise());
    }

    #[test]
    fn test_polygon_contains() {
        let poly = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        assert!(poly.contains_point(Point2d::new(5, 5)));
        assert!(!poly.contains_point(Point2d::new(15, 5)));
    }

    #[test]
    fn test_polygon_reverse() {
        let mut poly = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        assert!(poly.is_counter_clockwise());
        poly.reverse();
        assert!(poly.is_clockwise());
    }

    #[test]
    fn test_polygon_bounding_box() {
        let poly = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        let bbox = poly.bounding_box();
        assert!(bbox.contains_point(drape_geometry::Point3::new(5.0, 5.0, 0.0)));
        assert!(!bbox.contains_point(drape_geometry::Point3::new(15.0, 5.0, 0.0)));
    }
}