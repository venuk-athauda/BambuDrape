//! Drape Mesh - Mesh data structures for 3D printing slicing engine
//!
//! This module provides triangle mesh structures, AABB trees, and related
//! data structures used throughout the BambuDrape slicing engine.

pub mod triangle_mesh;
pub mod aabb_tree;

// Re-export common types
pub use triangle_mesh::{TriangleMesh, Triangle, Aabb};
pub use aabb_tree::AabbTree;