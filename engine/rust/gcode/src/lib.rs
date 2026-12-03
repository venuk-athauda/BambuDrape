//! GCode generation for 3D printer output
//!
//! Converts slice layers into GCode that can be sent to 3D printers.

use drape_slicer::ExPolygon;

pub mod emit;
pub use emit::*;

/// GCode flavor/branding for different printer types
#[derive(Clone, Debug, PartialEq)]
pub enum GCodeFlavor {
    Marlin,
    Klipper,
    Duet,
    Smoothie,
    Generic,
    Custom { m_relative: i32, m_absolute: i32, m_fan: i32, m_nozzle: i32 },
}

/// GCode command types
#[derive(Clone, Debug, PartialEq)]
pub enum GCodeCommand {
    Move { x: Option<f64>, y: Option<f64>, z: Option<f64>, e: Option<f64>, f: Option<f64> },
    Temperature { tool: i32, temperature: f64 },
    Fan { on: bool, speed: Option<i32> },
    Extrude { e: f64, f: f64 },
    Speed { print: Option<f64>, travel: Option<f64>, extrusion: Option<f64> },
    Misc { code: i32, parameter: Option<String> },
    Wait { what: WaitType, temperature: Option<f64> },
    Comment(String),
    EndOfFile,
}

/// Wait types
#[derive(Clone, Debug, PartialEq)]
pub enum WaitType {
    Temperature,
    BedTemperature,
    LayerChange,
    Probe,
}

#[derive(Clone, Debug)]
pub struct GCodeLayer {
    pub z_height: f64,
    pub polygons: Vec<ExPolygon>,
    pub infill_polygons: Vec<ExPolygon>,
    pub support_polygons: Vec<ExPolygon>,
    pub layer_index: usize,
}

impl GCodeLayer {
    pub fn new(z_height: f64, layer_index: usize) -> Self {
        Self {
            z_height,
            polygons: Vec::new(),
            infill_polygons: Vec::new(),
            support_polygons: Vec::new(),
            layer_index,
        }
    }
}

#[derive(Clone, Debug)]
pub struct GCodeConfig {
    pub flavor: GCodeFlavor,
    pub layer_height: f64,
    pub print_speed: f64,
    pub travel_speed: f64,
    pub extrusion_multiplier: f64,
    pub first_layer_speed_multiplier: f64,
    pub retraction_distance: f64,
    pub retraction_speed: f64,
    pub prime_amount: f64,
    pub z_lift: f64,
    pub support_enabled: bool,
    pub support_every_layers: usize,
    pub initial_fan_speed: i32,
    pub normal_fan_speed: i32,
    pub first_layer_temperature: Option<f64>,
    pub layer_temperature: Option<f64>,
    /// Width of one extruded bead. With layer_height this gives the cross-section,
    /// which is what turns a path length into an E advance.
    pub line_width: f64,
    pub filament_diameter: f64,
}

impl Default for GCodeConfig {
    fn default() -> Self {
        Self {
            flavor: GCodeFlavor::Marlin,
            layer_height: 0.2,
            print_speed: 60.0,
            travel_speed: 120.0,
            extrusion_multiplier: 1.0,
            first_layer_speed_multiplier: 0.8,
            retraction_distance: 6.0,
            retraction_speed: 40.0,
            prime_amount: 0.0,
            z_lift: 0.2,
            support_enabled: true,
            support_every_layers: 5,
            initial_fan_speed: 200,
            normal_fan_speed: 100,
            first_layer_temperature: None,
            layer_temperature: None,
            line_width: 0.4,
            filament_diameter: 1.75,
        }
    }
}