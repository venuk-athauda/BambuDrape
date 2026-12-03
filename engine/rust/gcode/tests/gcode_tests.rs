//! GCode generation tests
//! Tests for the BambuDrape Rust port GCode module

use drape_gcode::*;
use drape_geometry::Point2d;

/// A square of the given size in millimetres, in the scaled integer coordinates that every
/// contour in this workspace uses. A bare 20 would be twenty micrometres.
fn square_mm(size: f64) -> Vec<Point2d> {
    let s = drape_geometry::scale(size);
    vec![
        Point2d::new(0, 0),
        Point2d::new(s, 0),
        Point2d::new(s, s),
        Point2d::new(0, s),
    ]
}

#[test]
fn test_gcode_flavor_default() {
    let flavor = GCodeFlavor::Marlin;
    // Just verify the enum variants exist
    match flavor {
        GCodeFlavor::Marlin => {},
        GCodeFlavor::Klipper => {},
        GCodeFlavor::Duet => {},
        GCodeFlavor::Smoothie => {},
        GCodeFlavor::Generic => {},
        GCodeFlavor::Custom { .. } => {},
    }
}

#[test]
fn test_gcode_line_display() {
    let line = GCodeLine::new(
        GCodeCommand::Move { x: Some(10.0), y: Some(20.0), z: Some(0.2), e: None, f: Some(1800.0) },
        Some(0),
        Some(0.2),
    );
    let display = line.to_string();
    assert!(display.contains("X10"));
    assert!(display.contains("Y20"));
    assert!(display.contains("Z0.2"));
}

#[test]
fn test_gcode_config_defaults() {
    let config = GCodeConfig::default();
    assert_eq!(config.layer_height, 0.2);
    assert_eq!(config.print_speed, 60.0);
    assert_eq!(config.flavor, GCodeFlavor::Marlin);
}

#[test]
fn test_gcode_layer_creation() {
    let layer = GCodeLayer::new(0.2, 0);
    assert_eq!(layer.z_height, 0.2);
    assert_eq!(layer.layer_index, 0);
    assert!(layer.polygons.is_empty());
    assert!(layer.infill_polygons.is_empty());
    assert!(layer.support_polygons.is_empty());
}

#[test]
fn test_gcode_generate_from_empty_stack() {
    let stack = drape_slicer::SliceStack::new(0.2);
    let config = GCodeConfig::default();
    let gcode = generate_gcode_from_stack(&stack, &config);
    // Should have start and end markers
    assert!(gcode.contains("; Start GCode"));
    assert!(gcode.contains("; End GCode"));
}

#[test]
fn test_is_clockwise() {
    // Shoelace convention, matching Polygon::is_clockwise: positive area is
    // counter-clockwise. These two rings were the wrong way round originally.
    let ccw = vec![
        Point2d::new(0, 0),
        Point2d::new(10, 0),
        Point2d::new(10, 10),
        Point2d::new(0, 10),
    ];
    assert!(!is_clockwise(&ccw), "this ring has a positive area, so it is counter-clockwise");

    let cw = vec![
        Point2d::new(0, 0),
        Point2d::new(0, 10),
        Point2d::new(10, 10),
        Point2d::new(10, 0),
    ];
    assert!(is_clockwise(&cw), "this ring has a negative area, so it is clockwise");
}

#[test]
fn test_rectilinear_infill_basic() {
    let contour = square_mm(20.0);
    
    let mut lines = Vec::new();
    rectilinear_infill_gcode(&mut lines, &contour, 5.0, 0.2, &GCodeConfig::default());
    
    assert!(lines.len() >= 6, "expected several scanlines across 20 mm at 5 mm spacing, got {}", lines.len());
}

#[test]
fn test_concentric_infill_basic() {
    let contour = square_mm(20.0);
    
    let mut lines = Vec::new();
    concentric_infill_gcode(&mut lines, &contour, 5.0, 0.2, &GCodeConfig::default());
    
    assert!(!lines.is_empty(), "concentric infill should ring a 20 mm square at 5 mm spacing");
}

#[test]
fn test_honeycomb_infill_basic() {
    let contour = square_mm(20.0);
    
    let mut lines = Vec::new();
    honeycomb_infill_gcode(&mut lines, &contour, 5.0, 0.2, &GCodeConfig::default());
    
    assert!(!lines.is_empty(), "honeycomb infill should fill a 20 mm square at 5 mm spacing");
}

#[test]
fn test_gcode_commands_enum() {
    let commands = [
        GCodeCommand::Move { x: Some(1.0), y: None, z: None, e: None, f: None },
        GCodeCommand::Temperature { tool: 0, temperature: 200.0 },
        GCodeCommand::Fan { on: true, speed: Some(200) },
        GCodeCommand::Extrude { e: 5.0, f: 100.0 },
        GCodeCommand::Misc { code: 101, parameter: None },
        GCodeCommand::Wait { what: WaitType::Temperature, temperature: None },
        GCodeCommand::Comment("test comment".to_string()),
        GCodeCommand::EndOfFile,
    ];
    
    for cmd in &commands {
        let _display = format!("{}", cmd);
    }
}