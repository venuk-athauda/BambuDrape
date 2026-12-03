//! Infill Patterns - Generate infill toolpaths within polygons
//!
//! Mirrors the C++ Fill classes from libslic3r/Fill/

use crate::ex_polygon::ExPolygon;
use crate::polygon::Polygon;
use drape_geometry::{scale, Point2d};

/// Infill pattern types
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum InfillPattern {
    Rectilinear,
    Concentric,
    Honeycomb,
    Lightning,
    Gyroid,
}

/// Generate infill for a set of polygons
/// Returns the infill polygons (offset inward from the perimeter)
pub fn generate_infill(
    polygons: &[ExPolygon],
    pattern: InfillPattern,
    line_spacing: f64,
    inset: f64,
) -> Vec<ExPolygon> {
    match pattern {
        InfillPattern::Rectilinear => generate_rectilinear_infill(polygons, line_spacing, inset),
        InfillPattern::Concentric => generate_concentric_infill(polygons, line_spacing, inset),
        InfillPattern::Honeycomb => generate_honeycomb_infill(polygons, line_spacing, inset),
        InfillPattern::Lightning => generate_lightning_infill(polygons, line_spacing, inset),
        InfillPattern::Gyroid => generate_gyroid_infill(polygons, line_spacing, inset),
    }
}

/// Rectilinear infill - parallel lines in alternating directions
fn generate_rectilinear_infill(
    polygons: &[ExPolygon],
    line_spacing: f64,
    inset: f64,
) -> Vec<ExPolygon> {
    let mut result = Vec::new();

    for expoly in polygons {
        let bbox = expoly.bounding_box();
        let min_x = bbox.min.x as i32;
        let min_y = bbox.min.y as i32;
        let max_x = bbox.max.x as i32;
        let max_y = bbox.max.y as i32;

        let line_spacing_scaled = scale(line_spacing).max(1);
        let inset_scaled = scale(inset).max(1);

        // Generate horizontal offset contours
        let mut y = min_y + inset_scaled;
        while y <= max_y - inset_scaled {
            // Create a rectangular contour at this Y position
            // with thickness equal to line_spacing
            let thickness = line_spacing_scaled / 2;
            let rect = Polygon::with_points(vec![
                Point2d::new(min_x + inset_scaled, y),
                Point2d::new(max_x - inset_scaled, y),
                Point2d::new(max_x - inset_scaled, y + thickness),
                Point2d::new(min_x + inset_scaled, y + thickness),
            ]);
            if rect.is_valid() {
                result.push(ExPolygon::with_contour(rect));
            }
            y += line_spacing_scaled;
        }

        // Also generate vertical contours (perpendicular to horizontal)
        let mut x = min_x + inset_scaled;
        while x <= max_x - inset_scaled {
            let thickness = line_spacing_scaled / 2;
            let rect = Polygon::with_points(vec![
                Point2d::new(x, min_y + inset_scaled),
                Point2d::new(x + thickness, min_y + inset_scaled),
                Point2d::new(x + thickness, max_y - inset_scaled),
                Point2d::new(x, max_y - inset_scaled),
            ]);
            if rect.is_valid() {
                result.push(ExPolygon::with_contour(rect));
            }
            x += line_spacing_scaled;
        }
    }

    result
}
/// Concentric infill - concentric offsets from the perimeter
fn generate_concentric_infill(
    polygons: &[ExPolygon],
    line_spacing: f64,
    inset: f64,
) -> Vec<ExPolygon> {
    let mut result = Vec::new();

    for expoly in polygons {
        // Start with the inset contour
        let mut current = expoly.contour.clone();
        // Use a safe scaling factor based on bounding box size
        let bbox_diag = current.bounding_box().diagonal().x.max(1.0);
        let scale_factor = 1.0 - (inset * 2.0 / bbox_diag);
        current.scale(scale_factor.max(0.01)); // Minimum scale

        let spacing = scale(line_spacing).max(1);
        let mut offset = spacing;

        // Generate concentric rings by shrinking
        while current.area().abs() > 100.0 {
            let mut ring = current.clone();
            // Safe scale factor - ensure we don't go below minimum size
            let diag = ring.bounding_box().diagonal().x.max(1.0);
            let new_scale = (diag - offset as f64).max(1.0) / diag;
            ring.scale(new_scale.max(0.01));
            if ring.is_valid() && ring.area().abs() > 10.0 {
                result.push(ExPolygon::with_contour(ring));
            }
            // Prevent infinite loop - stop if offset would make ring too small
            if offset > (bbox_diag * 0.8) as i32 {
                break;
            }
            offset += spacing;
        }
    }

    result
}

/// Honeycomb infill - hexagonal pattern
fn generate_honeycomb_infill(
    polygons: &[ExPolygon],
    line_spacing: f64,
    inset: f64,
) -> Vec<ExPolygon> {
    // Simplified honeycomb - generates a grid of hexagon-like cells
    let mut result = Vec::new();

    for expoly in polygons {
        let bbox = expoly.bounding_box();
        let spacing = scale(line_spacing).max(1);
        let row_spacing = (spacing as f64 * 0.866) as i32; // sin(60°) * spacing

        let inset_scaled = scale(inset).max(0);
        let mut y = (bbox.min.y as i32) + row_spacing + inset_scaled;
        while y <= (bbox.max.y as i32) - row_spacing - inset_scaled {
            let mut x = (bbox.min.x as i32) + spacing / 2 + inset_scaled;
            while x <= (bbox.max.x as i32) - spacing / 2 - inset_scaled {
                let pt = Point2d::new(x, y);
                if expoly.contains_point(pt) {
                    // Create a small hexagon around this point
                    let r = spacing / 4;
                    let hex = Polygon::with_points(vec![
                        Point2d::new(x, y - r),
                        Point2d::new(x + r * 3 / 4, y - r / 2),
                        Point2d::new(x + r * 3 / 4, y + r / 2),
                        Point2d::new(x, y + r),
                        Point2d::new(x - r * 3 / 4, y + r / 2),
                        Point2d::new(x - r * 3 / 4, y - r / 2),
                    ]);
                    if hex.is_valid() {
                        result.push(ExPolygon::with_contour(hex));
                    }
                }
                x += spacing * 3 / 2;
            }
            y += row_spacing;
        }
    }

    result
}

/// Lightning infill - adaptive infill that follows geometry
fn generate_lightning_infill(
    polygons: &[ExPolygon],
    line_spacing: f64,
    inset: f64,
) -> Vec<ExPolygon> {
    // Simplified lightning infill - generates lines that connect nearby features
    // The full implementation uses a distance field and spanning tree
    generate_rectilinear_infill(polygons, line_spacing, inset)
}

/// Gyroid infill - triply periodic minimal surface
fn generate_gyroid_infill(
    polygons: &[ExPolygon],
    line_spacing: f64,
    inset: f64,
) -> Vec<ExPolygon> {
    // Simplified gyroid - generates a grid pattern
    // The full gyroid uses implicit surface equations
    generate_rectilinear_infill(polygons, line_spacing, inset)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ex_polygon::ExPolygon;
    use crate::polygon::Polygon;
    use drape_geometry::{scale, Point2d};

    /// A square of the given size in millimetres, in scaled coordinates.
    ///
    /// Tests must build geometry at a real size: a bare 1000 is a micron under this
    /// workspace's scale, not a part, and asserting only that infill is non-empty hides a
    /// spacing that is wrong by a factor of a million. Assert a plausible count instead.
    fn square_mm(size: f64) -> ExPolygon {
        let s = scale(size);
        ExPolygon::with_contour(Polygon::with_points(vec![
            Point2d::new(0, 0),
            Point2d::new(s, 0),
            Point2d::new(s, s),
            Point2d::new(0, s),
        ]))
    }

    #[test]
    fn test_rectilinear_infill() {
        // 20 mm square, 2 mm spacing, 0.4 mm inset: about nine lines each way.
        let infill = generate_infill(&[square_mm(20.0)], InfillPattern::Rectilinear, 2.0, 0.4);
        assert!(
            infill.len() >= 12 && infill.len() <= 30,
            "expected roughly 2 x 9 lines across a 20 mm square at 2 mm spacing, got {}",
            infill.len()
        );
        for polygon in &infill {
            assert!(polygon.area().abs() > 0.0, "infill region should have area");
        }
    }

    #[test]
    fn test_concentric_infill() {
        let infill = generate_infill(&[square_mm(20.0)], InfillPattern::Concentric, 2.0, 0.4);
        assert!(
            !infill.is_empty() && infill.len() < 100,
            "expected a handful of concentric rings, got {}",
            infill.len()
        );
    }

    #[test]
    fn test_honeycomb_infill() {
        let infill = generate_infill(&[square_mm(20.0)], InfillPattern::Honeycomb, 2.0, 0.4);
        assert!(
            infill.len() >= 4,
            "expected several hexagons across a 20 mm square at 2 mm spacing, got {}",
            infill.len()
        );
    }

    #[test]
    fn test_lightning_infill() {
        let infill = generate_infill(&[square_mm(20.0)], InfillPattern::Lightning, 2.0, 0.4);
        assert!(!infill.is_empty(), "lightning infill should generate regions");
    }
}
