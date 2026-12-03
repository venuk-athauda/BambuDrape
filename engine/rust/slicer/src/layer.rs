//! Slice Layer - Represents a single layer in the sliced model
//!
//! Mirrors the C++ Layer class from libslic3r

use crate::ex_polygon::ExPolygon;
use drape_mesh::Aabb;

/// A single slice layer at a specific Z height
#[derive(Clone, Debug, Default)]
pub struct SliceLayer {
    pub z: f64,                    // Layer height in mm
    pub layer_height: f64,         // Thickness of this layer
    pub print_z: f64,              // Absolute Z position for printing
    pub polygons: Vec<ExPolygon>,  // 2D polygons at this layer
    pub support_polygons: Vec<ExPolygon>, // Support structure polygons
    pub infill_polygons: Vec<ExPolygon>,  // Infill polygons
}

impl SliceLayer {
    pub fn new(z: f64, layer_height: f64) -> Self {
        Self {
            z,
            layer_height,
            print_z: z,
            polygons: Vec::new(),
            support_polygons: Vec::new(),
            infill_polygons: Vec::new(),
        }
    }

    pub fn add_polygon(&mut self, expoly: ExPolygon) {
        self.polygons.push(expoly);
    }

    pub fn add_support_polygon(&mut self, expoly: ExPolygon) {
        self.support_polygons.push(expoly);
    }

    pub fn add_infill_polygon(&mut self, expoly: ExPolygon) {
        self.infill_polygons.push(expoly);
    }

    /// Compute the bounding box of all polygons in this layer
    pub fn bounding_box(&self) -> Aabb {
        let mut aabb = Aabb::empty();
        for expoly in &self.polygons {
            aabb.merge_aabb(&expoly.bounding_box());
        }
        aabb
    }

    /// Get the total area of all polygons in this layer
    pub fn total_area(&self) -> f64 {
        self.polygons.iter().map(|p| p.area()).sum()
    }

    /// Get the number of polygons in this layer
    pub fn polygon_count(&self) -> usize {
        self.polygons.len()
    }

    /// Check if the layer is empty
    pub fn is_empty(&self) -> bool {
        self.polygons.is_empty()
    }

    /// Clear all polygons
    pub fn clear(&mut self) {
        self.polygons.clear();
        self.support_polygons.clear();
        self.infill_polygons.clear();
    }
}

/// A collection of slice layers forming a complete sliced model
#[derive(Clone, Debug, Default)]
pub struct SliceStack {
    pub layers: Vec<SliceLayer>,
    pub layer_height: f64,
}

impl SliceStack {
    pub fn new(layer_height: f64) -> Self {
        Self {
            layers: Vec::new(),
            layer_height,
        }
    }

    pub fn add_layer(&mut self, layer: SliceLayer) {
        self.layers.push(layer);
    }

    pub fn layer_count(&self) -> usize {
        self.layers.len()
    }

    pub fn get_layer(&self, idx: usize) -> Option<&SliceLayer> {
        self.layers.get(idx)
    }

    pub fn get_layer_mut(&mut self, idx: usize) -> Option<&mut SliceLayer> {
        self.layers.get_mut(idx)
    }

    /// Get the total height of the stack
    pub fn total_height(&self) -> f64 {
        if self.layers.is_empty() {
            0.0
        } else {
            self.layers.last().unwrap().z + self.layers.last().unwrap().layer_height
        }
    }

    /// Find the layer at or below a given Z height
    pub fn find_layer_at(&self, z: f64) -> Option<usize> {
        self.layers.iter().position(|l| l.z > z).map(|i| i.saturating_sub(1))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::polygon::Polygon;
    use drape_geometry::Point2d;

    #[test]
    fn test_slice_layer_creation() {
        let layer = SliceLayer::new(0.2, 0.2);
        assert!((layer.z - 0.2).abs() < 1e-6);
        assert!((layer.layer_height - 0.2).abs() < 1e-6);
        assert!(layer.is_empty());
    }

    #[test]
    fn test_slice_layer_add_polygon() {
        let mut layer = SliceLayer::new(0.2, 0.2);
        let contour = Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(10, 0),
            Point2d::new(10, 10),
            Point2d::new(0, 10),
        ]);
        let expoly = ExPolygon::with_contour(contour);
        layer.add_polygon(expoly);
        assert!(!layer.is_empty());
        assert_eq!(layer.polygon_count(), 1);
    }

    #[test]
    fn test_slice_stack() {
        let mut stack = SliceStack::new(0.2);
        stack.add_layer(SliceLayer::new(0.0, 0.2));
        stack.add_layer(SliceLayer::new(0.2, 0.2));
        stack.add_layer(SliceLayer::new(0.4, 0.2));
        assert_eq!(stack.layer_count(), 3);
        assert!((stack.total_height() - 0.6).abs() < 1e-6);
    }
}