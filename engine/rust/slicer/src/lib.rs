//! Drape Slicer - Core slicing engine for 3D printing
//!
//! This module provides the core slicing algorithms: layer generation,
//! contour generation, infill patterns, and perimeter generation.

pub mod polygon;
pub mod ex_polygon;
pub mod layer;
pub mod infill;
pub mod slicer;

// Re-export common types
pub use polygon::Polygon;
pub use ex_polygon::ExPolygon;
pub use layer::SliceLayer;
pub use slicer::Slicer;
pub use layer::SliceStack;
pub use slicer::SliceConfig;