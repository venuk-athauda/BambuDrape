//! Extruded Polygon - Polygon with holes
//!
//! Mirrors the C++ ExPolygon class from libslic3r/ExPolygon.hpp

use crate::polygon::Polygon;
use drape_geometry::Point2d;
use drape_mesh::Aabb;

/// An ExPolygon consists of an outer contour and optional holes
#[derive(Clone, Debug, Default, PartialEq)]
pub struct ExPolygon {
    pub contour: Polygon,
    pub holes: Vec<Polygon>,
}

impl ExPolygon {
    pub fn new() -> Self {
        Self {
            contour: Polygon::new(),
            holes: Vec::new(),
        }
    }

    pub fn with_contour(contour: Polygon) -> Self {
        Self {
            contour,
            holes: Vec::new(),
        }
    }

    pub fn with_contour_and_holes(contour: Polygon, holes: Vec<Polygon>) -> Self {
        Self { contour, holes }
    }

    pub fn add_hole(&mut self, hole: Polygon) {
        self.holes.push(hole);
    }

    pub fn len(&self) -> usize {
        self.holes.len() + 1
    }

    pub fn is_empty(&self) -> bool {
        self.contour.is_empty()
    }

    pub fn is_valid(&self) -> bool {
        if !self.contour.is_valid() || !self.contour.is_counter_clockwise() {
            return false;
        }
        for hole in &self.holes {
            if !hole.is_valid() || hole.is_counter_clockwise() {
                return false;
            }
        }
        true
    }

    /// Calculate the area (contour area minus hole areas)
    pub fn area(&self) -> f64 {
        let mut area = self.contour.area();
        for hole in &self.holes {
            area -= hole.area().abs();  // Use absolute value of hole area
        }
        area
    }

    /// Compute the bounding box
    pub fn bounding_box(&self) -> Aabb {
        let mut aabb = self.contour.bounding_box();
        for hole in &self.holes {
            aabb.merge_aabb(&hole.bounding_box());
        }
        aabb
    }

    /// Check if a point is inside the ExPolygon (inside contour, not in holes)
    pub fn contains_point(&self, p: Point2d) -> bool {
        if !self.contour.contains_point(p) {
            return false;
        }
        for hole in &self.holes {
            if hole.contains_point(p) {
                return false;
            }
        }
        true
    }

    /// Scale the ExPolygon by a factor
    pub fn scale(&mut self, factor: f64) {
        self.contour.scale(factor);
        for hole in &mut self.holes {
            hole.scale(factor);
        }
    }

    /// Translate the ExPolygon
    pub fn translate(&mut self, dx: i32, dy: i32) {
        self.contour.translate(dx, dy);
        for hole in &mut self.holes {
            hole.translate(dx, dy);
        }
    }

    /// Get the number of contours (1 + number of holes)
    pub fn num_contours(&self) -> usize {
        self.holes.len() + 1
    }

    /// Get a contour or hole by index (0 = outer contour, 1+ = holes)
    pub fn contour_or_hole(&self, idx: usize) -> Option<&Polygon> {
        if idx == 0 {
            Some(&self.contour)
        } else if idx <= self.holes.len() {
            Some(&self.holes[idx - 1])
        } else {
            None
        }
    }

    /// Clear all points
    pub fn clear(&mut self) {
        self.contour.points.clear();
        self.holes.clear();
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_ex_polygon_area() {
        // Square with a square hole
        let contour = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        let hole = Polygon::with_points(vec![
            Point2d::new(3, 3),
            Point2d::new(3, 7),
            Point2d::new(7, 7),
            Point2d::new(7, 3),
        ]);
        // Make hole CW
        let mut hole_cw = hole.clone();
        hole_cw.make_clockwise();

        let expoly = ExPolygon::with_contour_and_holes(contour, vec![hole_cw]);
        // Area = 100 - 16 = 84
        assert!((expoly.area() - 84.0).abs() < 1e-6);
    }

    #[test]
    fn test_ex_polygon_contains() {
        let contour = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        let hole = Polygon::with_points(vec![
            Point2d::new(3, 3),
            Point2d::new(3, 7),
            Point2d::new(7, 7),
            Point2d::new(7, 3),
        ]);
        let mut hole_cw = hole.clone();
        hole_cw.make_clockwise();

        let expoly = ExPolygon::with_contour_and_holes(contour, vec![hole_cw]);

        // Point outside contour
        assert!(!expoly.contains_point(Point2d::new(15, 5)));
        // Point inside contour, outside hole
        assert!(expoly.contains_point(Point2d::new(1, 1)));
        // Point inside hole
        assert!(!expoly.contains_point(Point2d::new(5, 5)));
    }

    #[test]
    fn test_ex_polygon_is_valid() {
        let contour = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        let expoly = ExPolygon::with_contour(contour.clone());
        assert!(expoly.is_valid());

        // Make contour clockwise (invalid for outer)
        let mut bad_contour = contour.clone();
        bad_contour.make_clockwise();
        let bad_expoly = ExPolygon::with_contour(bad_contour);
        assert!(!bad_expoly.is_valid());
    }
}