# BambuDrape Rust Port - Implementation Plan

## Overview
This document outlines the strategy for porting BambuDrape from C++/Go to Rust incrementally.

## Current Architecture
- **engine/** - C++ engine with partial Rust port (`drape-core`)
  - libslic3r/ - Core slicing engine (C++)
  - rust/drape-core/ - Rust port of drape core functions
- **server/** - Go backend (206 files)
  - API server, printer communication, library management
- **web/** - TypeScript/React frontend

## Porting Strategy: Incremental with Fallback (6-12 months)
Keep C++/Go as fallback during transition. Only drop them once Rust version is production-ready.

---

## Phase 1: Core Geometry & Mesh Structures (Weeks 1-4)
**Goal:** Port fundamental geometric types and mesh structures

### Components to Port:
1. **Basic Types** (`utils.cpp`, `CommonDefs.hpp`)
   - Point, Vector3, Matrix4x4
   - Color types (RGBA)
   - Enums (LayerIndex, PrintMethod, etc.)

2. **Geometry Primitives** (`Circle.cpp`, `Line.cpp`)
   - Circle, Line segment representations

3. **Mesh Structures** (`TriangleMesh.cpp`, `AABBTreeLines.hpp`)
   - Triangle mesh data structures
   - AABB tree for spatial queries

4. **Utility Functions** (`utils.cpp`)
   - Distance calculations
   - Intersection tests
   - Normal computation

### Rust Implementation:
```
engine/rust/
├── drape-core/          # Existing - keep as is
│   ├── bead.rs
│   ├── load.rs
│   └── ffi.rs
├── geometry/           # NEW - Core geometry module
│   ├── point.rs
│   ├── vector3.rs
│   ├── matrix4.rs
│   ├── color.rs
│   └── lib.rs
├── mesh/               # NEW - Mesh structures
│   ├── triangle_mesh.rs
│   ├── aabb_tree.rs
│   └── lib.rs
└── utils/              # NEW - Utility functions
    ├── distance.rs
    └── lib.rs
```

### Recommended Crates:
- `nalgebra` - Linear algebra, matrices, vectors
- `parry3d` - 2D geometry (AABB tree, collision detection)

---

## Phase 2: Slicing Core (Weeks 5-10)
**Goal:** Port the core slicing algorithm

### Components to Port:
1. **Layer Generation** (`Slice.cpp`, `SlicesToTriangleMesh.cpp`)
   - Slice model into layers
   - Triangle-to-contour conversion

2. **Contour Generation** (`ContourZ.cpp`)
   - Generate closed contours from triangles

3. **Infill Patterns** (`Fill/Lightning/`)
   - Lightning infill algorithm

4. **Perimeter Generation** (`BeltGCode.cpp`)
   - Outer wall generation

### Rust Implementation:
```
engine/rust/
└── slicer/            # NEW - Core slicing engine
    ├── layer.rs       # Layer data structures
    ├── contour.rs     # Contour generation
    ├── infill.rs      # Infill patterns
    └── lib.rs
```

### Recommended Crates:
- `parry3d` - Polygon clipping, ray casting
- Custom algorithms for infill patterns

---

## Phase 3: Support & Overhangs (Weeks 11-16)
**Goal:** Port support generation and overhang detection

### Components to Port:
1. **Support Generation** (`Support/`)
   - Support structure generation

2. **Overhang Detection** (`WaveOverhangs/`)
   - Detect overhang regions

3. **Bridge Detection** (`BridgeDetector.cpp`)
   - Identify bridge segments

### Rust Implementation:
```
engine/rust/
└── slicer/
    ├── support.rs     # Support generation
    └── overhangs.rs   # Overhang detection
```

---

## Phase 4: GCode Generation (Weeks 17-20)
**Goal:** Port GCode generation

### Components to Port:
1. **GCode Generation** (`BeltGCode.cpp`)
   - Generate GCode from contours

2. **Tool Path Optimization** (`Optimize/`)
   - Optimize tool paths

### Rust Implementation:
```
engine/rust/
└── slicer/
    └── gcode.rs       # GCode generation
```

---

## Phase 5: Library Management (Weeks 21-30)
**Goal:** Port library parsing and management

### Components to Port:
1. **Library Parsing** (`library_io.go`, `resolve/`)
   - Parse library files (JSON, ZIP)

2. **Profile Management** (`profile_*.go`)
   - Profile validation and management

3. **Printer Catalog** (`printer_catalog.go`)
   - Printer configuration

### Rust Implementation:
```
server/
└── rust/              # NEW - Server in Rust
    ├── library.rs     # Library management
    ├── profiles.rs    # Profile management
    └── printers.rs    # Printer catalog
```

### Recommended Crates:
- `tokio` - Async runtime
- `reqwest` - HTTP client
- `serde_json` - JSON parsing
- `zip-rs` - ZIP file handling

---

## Phase 6: Printer Communication (Weeks 31-40)
**Goal:** Port printer communication adapters

### Components to Port:
1. **Printhost Adapters** (`printhost_*.go`)
   - Bambu, Duet, Elegoo, Flashforge, Repetier

2. **Device Management** (`bambu_devices.go`)
   - Device discovery and management

### Rust Implementation:
```
server/
└── rust/
    └── printhost/     # Printer adapters
        ├── bambu.rs
        ├── duet.rs
        └── ...
```

### Recommended Crates:
- `tokio` - Async runtime
- `reqwest` - HTTP client
- `serialport` - Serial communication

---

## Build System Migration

### Current:
- CMake for C++ engine
- Go modules for server
- npm/pnpm for web

### Target:
- `cargo` for Rust engine and server
- Keep CMake as fallback during transition

### Build Script:
```bash
#!/bin/bash
# build.sh - Unified build script

case "$1" in
    cpp)
        cmake -B build-native -DCMAKE_BUILD_TYPE=Release
        cmake --build build-native --config Release
        ;;
    rust)
        cargo build --release
        # Link Rust engine with C++ fallback if needed
        ;;
    all)
        # Build both and create wrapper
        cargo build --release
        cmake -B build-native -DCMAKE_BUILD_TYPE=Release
        # Create executable that chooses at runtime
        ;;
esac
```

---

## Testing Strategy

### Unit Tests:
- Geometry primitives (point, vector, matrix)
- Mesh operations (triangulation, AABB tree)
- Slicing algorithms

### Integration Tests:
- Full slice generation from STL/OBJ
- GCode output validation

### Fallback Tests:
- Compare Rust vs C++ output for same input
- Ensure numerical precision is within tolerance

---

## Migration Timeline

| Phase | Duration | Components | Risk Level |
|-------|----------|------------|-----------|
| 1 | Weeks 1-4 | Geometry, Mesh | Low |
| 2 | Weeks 5-10 | Slicing Core | Medium |
| 3 | Weeks 11-16 | Support, Overhangs | Medium-High |
| 4 | Weeks 17-20 | GCode Generation | Medium |
| 5 | Weeks 21-30 | Library Management | High |
| 6 | Weeks 31-40 | Printer Communication | High |

**Total: ~40 weeks (8-10 months)**

---

## Risk Mitigation

### Numerical Precision:
- Use `f64` for critical calculations
- Implement tolerance checks against C++ output

### Performance:
- Use `rayon` for parallel operations
- Profile and optimize hot paths

### Memory Safety:
- Rust's ownership model prevents many C++ bugs
- Use `Box`, `Rc` only when necessary

### Fallback Strategy:
```rust
// Pseudo-code for hybrid execution
fn slice_model(model: &Model) -> Result<GCode, Error> {
    match std::env::var("USE_RUST_ENGINE") == Ok("1") {
        true => rust_slice(model),
        false => cxx_slice(model),  // Fallback to C++
    }
}
```

---

## Next Steps

1. ✅ Review existing Rust code in `drape-core/`
2. ✅ Port geometry primitives (Phase 1) - COMPLETE
   - `engine/rust/geometry/` - Point2d, Point2f, Point3d, Vector3, Matrix4x4, Color
   - `engine/rust/utils/` - Distance, intersection, triangle utilities
3. ✅ Port mesh structures (Phase 1) - COMPLETE
   - `engine/rust/mesh/` - TriangleMesh, Aabb, AabbTree
4. ⏳ Test each component against C++ reference - 14 unit tests passing
5. ⏳ Continue with Phase 2 (Slicing Core)

---

## Notes

- Keep C++ code in `engine/src/` for fallback
- Add Rust code to `engine/rust/`
- Use CMake to build both and create unified executable
- Document API changes between C++ and Rust versions

- `spatial` - Spatial data structures
