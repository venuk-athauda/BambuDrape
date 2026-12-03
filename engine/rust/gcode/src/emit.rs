//! Turning layers into G-code text.
//!
//! Everything here works in millimetres at its edges and in scaled integer coordinates
//! inside, converting with drape_geometry::unscale at the boundary. Contours arrive scaled
//! because that is what the slicer produces; spacings arrive in millimetres because that is
//! what a user sets.
//!
//! Extrusion is computed from the geometry rather than guessed: a segment of a given length
//! lays down length * line_width * layer_height of material, and the E axis advances by the
//! length of filament holding that volume.

use std::fmt;

use drape_geometry::{unscale, Point2d};
use drape_slicer::{ExPolygon, SliceStack};

use crate::{GCodeCommand, GCodeConfig, GCodeFlavor, WaitType};

/// One line of G-code, tagged with the layer it belongs to.
#[derive(Clone, Debug, PartialEq)]
pub struct GCodeLine {
    pub command: GCodeCommand,
    pub layer_index: Option<usize>,
    pub z: Option<f64>,
}

impl GCodeLine {
    pub fn new(command: GCodeCommand, layer_index: Option<usize>, z: Option<f64>) -> Self {
        Self { command, layer_index, z }
    }

    /// A line that carries no machine instruction, only a note.
    pub fn comment(text: impl Into<String>) -> Self {
        Self::new(GCodeCommand::Comment(text.into()), None, None)
    }
}

impl fmt::Display for GCodeLine {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.command)
    }
}

impl fmt::Display for GCodeCommand {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            // G1 rather than G0 for every move: it is accepted by every flavour here and
            // avoids emitting a travel code that some firmware treats as uninterpolated.
            GCodeCommand::Move { x, y, z, e, f: feed } => {
                write!(f, "G1")?;
                if let Some(v) = x {
                    write!(f, " X{:.3}", v)?;
                }
                if let Some(v) = y {
                    write!(f, " Y{:.3}", v)?;
                }
                if let Some(v) = z {
                    write!(f, " Z{:.3}", v)?;
                }
                if let Some(v) = e {
                    write!(f, " E{:.5}", v)?;
                }
                if let Some(v) = feed {
                    write!(f, " F{:.0}", v)?;
                }
                Ok(())
            }
            GCodeCommand::Temperature { tool, temperature } => {
                write!(f, "M104 T{} S{:.0}", tool, temperature)
            }
            GCodeCommand::Fan { on, speed } => {
                if *on {
                    write!(f, "M106 S{}", speed.unwrap_or(255))
                } else {
                    write!(f, "M107")
                }
            }
            GCodeCommand::Extrude { e, f: feed } => write!(f, "G1 E{:.5} F{:.0}", e, feed),
            GCodeCommand::Speed { print, travel, extrusion } => {
                // A feedrate-only move. Whichever speed is set wins, print first.
                let v = print.or(*extrusion).or(*travel).unwrap_or(0.0);
                write!(f, "G1 F{:.0}", v * 60.0)
            }
            GCodeCommand::Misc { code, parameter } => match parameter {
                Some(p) => write!(f, "M{} {}", code, p),
                None => write!(f, "M{}", code),
            },
            GCodeCommand::Wait { what, temperature } => match what {
                WaitType::Temperature => write!(f, "M109 S{:.0}", temperature.unwrap_or(0.0)),
                WaitType::BedTemperature => write!(f, "M190 S{:.0}", temperature.unwrap_or(0.0)),
                // Finish the queued moves before carrying on.
                WaitType::LayerChange | WaitType::Probe => write!(f, "M400"),
            },
            GCodeCommand::Comment(text) => write!(f, "; {}", text),
            GCodeCommand::EndOfFile => write!(f, "; end of file"),
        }
    }
}

/// True when the ring is wound clockwise.
///
/// Uses the same shoelace sign as Polygon::is_clockwise: a positive signed area is
/// counter-clockwise. Keeping the two in step matters, because the sign decides which way a
/// perimeter is extruded and which rings are treated as holes.
pub fn is_clockwise(points: &[Point2d]) -> bool {
    signed_area(points) < 0.0
}

fn signed_area(points: &[Point2d]) -> f64 {
    if points.len() < 3 {
        return 0.0;
    }
    let n = points.len();
    let mut area = 0.0;
    for i in 0..n {
        let j = (i + 1) % n;
        area += (points[i].x as f64) * (points[j].y as f64)
            - (points[j].x as f64) * (points[i].y as f64);
    }
    area * 0.5
}

/// Filament the E axis must advance to lay `length_mm` of bead.
fn extrusion_for(length_mm: f64, config: &GCodeConfig) -> f64 {
    let area = config.line_width * config.layer_height;
    let filament = std::f64::consts::PI * (config.filament_diameter * 0.5).powi(2);
    if filament <= 0.0 {
        return 0.0;
    }
    length_mm * area / filament * config.extrusion_multiplier
}

fn distance_mm(a: Point2d, b: Point2d) -> f64 {
    let dx = unscale(b.x) - unscale(a.x);
    let dy = unscale(b.y) - unscale(a.y);
    (dx * dx + dy * dy).sqrt()
}

fn travel_to(lines: &mut Vec<GCodeLine>, p: Point2d, z: f64, layer: Option<usize>, config: &GCodeConfig) {
    lines.push(GCodeLine::new(
        GCodeCommand::Move {
            x: Some(unscale(p.x)),
            y: Some(unscale(p.y)),
            z: Some(z),
            e: None,
            f: Some(config.travel_speed * 60.0),
        },
        layer,
        Some(z),
    ));
}

fn extrude_to(
    lines: &mut Vec<GCodeLine>,
    from: Point2d,
    to: Point2d,
    z: f64,
    layer: Option<usize>,
    config: &GCodeConfig,
) {
    let length = distance_mm(from, to);
    if length <= 0.0 {
        return;
    }
    lines.push(GCodeLine::new(
        GCodeCommand::Move {
            x: Some(unscale(to.x)),
            y: Some(unscale(to.y)),
            z: None,
            e: Some(extrusion_for(length, config)),
            f: Some(config.print_speed * 60.0),
        },
        layer,
        Some(z),
    ));
}

/// Extrudes a closed ring, travelling to its start first.
pub fn loop_gcode(
    lines: &mut Vec<GCodeLine>,
    points: &[Point2d],
    z: f64,
    layer: Option<usize>,
    config: &GCodeConfig,
) {
    if points.len() < 3 {
        return;
    }
    travel_to(lines, points[0], z, layer, config);
    for i in 0..points.len() {
        let from = points[i];
        let to = points[(i + 1) % points.len()];
        extrude_to(lines, from, to, z, layer, config);
    }
}

fn bounds(points: &[Point2d]) -> Option<(i32, i32, i32, i32)> {
    if points.is_empty() {
        return None;
    }
    let mut min_x = i32::MAX;
    let mut min_y = i32::MAX;
    let mut max_x = i32::MIN;
    let mut max_y = i32::MIN;
    for p in points {
        min_x = min_x.min(p.x);
        min_y = min_y.min(p.y);
        max_x = max_x.max(p.x);
        max_y = max_y.max(p.y);
    }
    Some((min_x, min_y, max_x, max_y))
}

/// Where a horizontal line at `y` crosses the ring, left to right.
fn crossings_at(points: &[Point2d], y: i32) -> Vec<f64> {
    let mut xs: Vec<f64> = Vec::new();
    let n = points.len();
    for i in 0..n {
        let a = points[i];
        let b = points[(i + 1) % n];
        let (lo, hi) = if a.y <= b.y { (a, b) } else { (b, a) };
        // Half-open in y so a vertex shared by two edges is counted once.
        if (y as i64) < (lo.y as i64) || (y as i64) >= (hi.y as i64) {
            continue;
        }
        let span = (hi.y - lo.y) as f64;
        if span == 0.0 {
            continue;
        }
        let t = ((y - lo.y) as f64) / span;
        xs.push(lo.x as f64 + t * ((hi.x - lo.x) as f64));
    }
    xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    xs
}

/// Straight parallel lines filling the ring, as real extrusion moves.
///
/// A scanline fill: step up in y, find where the row crosses the outline, and extrude
/// between successive pairs of crossings. That is the even-odd rule, so a concave outline
/// gives several separate runs on the same row, which is what you want.
pub fn rectilinear_infill_gcode(
    lines: &mut Vec<GCodeLine>,
    contour: &[Point2d],
    line_spacing: f64,
    z: f64,
    config: &GCodeConfig,
) {
    let Some((_, min_y, _, max_y)) = bounds(contour) else {
        return;
    };
    let step = drape_geometry::scale(line_spacing).max(1);
    let mut y = min_y.saturating_add(step / 2);
    let mut flip = false;
    while y < max_y {
        let xs = crossings_at(contour, y);
        for pair in xs.chunks(2) {
            if pair.len() < 2 {
                continue;
            }
            let (mut a, mut b) = (pair[0], pair[1]);
            // Alternate direction so consecutive rows join with a short travel.
            if flip {
                std::mem::swap(&mut a, &mut b);
            }
            let pa = Point2d::new(a.round() as i32, y);
            let pb = Point2d::new(b.round() as i32, y);
            if pa == pb {
                continue;
            }
            travel_to(lines, pa, z, None, config);
            extrude_to(lines, pa, pb, z, None, config);
        }
        flip = !flip;
        y = match y.checked_add(step) {
            Some(v) => v,
            None => break,
        };
    }
}

/// Rings stepping inward from the outline.
///
/// The inset is approximated by moving every vertex toward the ring's centroid, which is
/// correct for a convex outline and only roughly right for a concave one. A real offset
/// needs a polygon clipper; this is honest about being a stand-in.
pub fn concentric_infill_gcode(
    lines: &mut Vec<GCodeLine>,
    contour: &[Point2d],
    line_spacing: f64,
    z: f64,
    config: &GCodeConfig,
) {
    if contour.len() < 3 {
        return;
    }
    let step = line_spacing.max(1e-6);
    let cx: f64 = contour.iter().map(|p| unscale(p.x)).sum::<f64>() / contour.len() as f64;
    let cy: f64 = contour.iter().map(|p| unscale(p.y)).sum::<f64>() / contour.len() as f64;

    // How far in we can go before the ring collapses on the centroid.
    let reach = contour
        .iter()
        .map(|p| ((unscale(p.x) - cx).powi(2) + (unscale(p.y) - cy).powi(2)).sqrt())
        .fold(0.0f64, f64::max);

    let mut inset = step;
    while inset < reach {
        let ring: Vec<Point2d> = contour
            .iter()
            .map(|p| {
                let (px, py) = (unscale(p.x), unscale(p.y));
                let (dx, dy) = (px - cx, py - cy);
                let d = (dx * dx + dy * dy).sqrt();
                let k = if d <= inset { 0.0 } else { (d - inset) / d };
                Point2d::new(
                    drape_geometry::scale(cx + dx * k),
                    drape_geometry::scale(cy + dy * k),
                )
            })
            .collect();
        if signed_area(&ring).abs() <= 0.0 {
            break;
        }
        loop_gcode(lines, &ring, z, None, config);
        inset += step;
    }
}

/// Hexagon outlines on a staggered grid, kept inside the outline.
pub fn honeycomb_infill_gcode(
    lines: &mut Vec<GCodeLine>,
    contour: &[Point2d],
    line_spacing: f64,
    z: f64,
    config: &GCodeConfig,
) {
    let Some((min_x, min_y, max_x, max_y)) = bounds(contour) else {
        return;
    };
    let step = drape_geometry::scale(line_spacing).max(1);
    // Rows of a hexagonal lattice sit sin(60) apart.
    let row = ((step as f64) * 0.8660254).max(1.0) as i32;
    let r = (step / 2).max(1);

    let mut y = min_y.saturating_add(row);
    let mut odd = false;
    while y < max_y.saturating_sub(row) {
        let offset = if odd { step / 2 } else { 0 };
        let mut x = min_x.saturating_add(r).saturating_add(offset);
        while x < max_x.saturating_sub(r) {
            if point_in_ring(contour, Point2d::new(x, y)) {
                let hex: Vec<Point2d> = (0..6)
                    .map(|k| {
                        let a = std::f64::consts::PI / 3.0 * k as f64;
                        Point2d::new(
                            x + (r as f64 * a.cos()).round() as i32,
                            y + (r as f64 * a.sin()).round() as i32,
                        )
                    })
                    .collect();
                loop_gcode(lines, &hex, z, None, config);
            }
            x = match x.checked_add(step) {
                Some(v) => v,
                None => break,
            };
        }
        odd = !odd;
        y = match y.checked_add(row) {
            Some(v) => v,
            None => break,
        };
    }
}

fn point_in_ring(points: &[Point2d], p: Point2d) -> bool {
    let n = points.len();
    if n < 3 {
        return false;
    }
    let mut inside = false;
    let mut j = n - 1;
    for i in 0..n {
        let (a, b) = (points[i], points[j]);
        let (ax, ay) = (a.x as f64, a.y as f64);
        let (bx, by) = (b.x as f64, b.y as f64);
        let (px, py) = (p.x as f64, p.y as f64);
        if (ay > py) != (by > py) && px < (bx - ax) * (py - ay) / (by - ay) + ax {
            inside = !inside;
        }
        j = i;
    }
    inside
}

fn flavour_codes(flavor: &GCodeFlavor) -> (i32, i32) {
    // (absolute extrusion, relative extrusion)
    match flavor {
        GCodeFlavor::Custom { m_absolute, m_relative, .. } => (*m_absolute, *m_relative),
        _ => (82, 83),
    }
}

/// Emits a whole print: preamble, every layer, postamble.
pub fn generate_gcode_from_stack(stack: &SliceStack, config: &GCodeConfig) -> String {
    let mut lines: Vec<GCodeLine> = Vec::new();
    let (m_absolute, _) = flavour_codes(&config.flavor);

    lines.push(GCodeLine::comment("Start GCode"));
    lines.push(GCodeLine::comment(format!("flavour: {:?}", config.flavor)));
    lines.push(GCodeLine::comment(format!(
        "layer height {:.3} mm, line width {:.3} mm",
        config.layer_height, config.line_width
    )));
    if let Some(t) = config.first_layer_temperature.or(config.layer_temperature) {
        lines.push(GCodeLine::new(GCodeCommand::Temperature { tool: 0, temperature: t }, None, None));
        lines.push(GCodeLine::new(
            GCodeCommand::Wait { what: WaitType::Temperature, temperature: Some(t) },
            None,
            None,
        ));
    }
    lines.push(GCodeLine::new(GCodeCommand::Misc { code: 21, parameter: None }, None, None)); // millimetres
    lines.push(GCodeLine::new(GCodeCommand::Misc { code: m_absolute, parameter: None }, None, None));
    lines.push(GCodeLine::new(GCodeCommand::Misc { code: 107, parameter: None }, None, None)); // fan off

    for (index, layer) in stack.layers.iter().enumerate() {
        let z = layer.print_z;
        lines.push(GCodeLine::comment(format!("layer {}, z {:.3}", index, z)));
        lines.push(GCodeLine::new(
            GCodeCommand::Move { x: None, y: None, z: Some(z), e: None, f: Some(config.travel_speed * 60.0) },
            Some(index),
            Some(z),
        ));
        if index == 1 {
            lines.push(GCodeLine::new(
                GCodeCommand::Fan { on: true, speed: Some(config.normal_fan_speed) },
                Some(index),
                Some(z),
            ));
        }
        for expoly in &layer.polygons {
            perimeters(&mut lines, expoly, z, index, config);
        }
        for expoly in &layer.infill_polygons {
            loop_gcode(&mut lines, &expoly.contour.points, z, Some(index), config);
        }
        for expoly in &layer.support_polygons {
            perimeters(&mut lines, expoly, z, index, config);
        }
    }

    lines.push(GCodeLine::comment("End GCode"));
    lines.push(GCodeLine::new(GCodeCommand::Fan { on: false, speed: None }, None, None));
    lines.push(GCodeLine::new(GCodeCommand::Temperature { tool: 0, temperature: 0.0 }, None, None));
    lines.push(GCodeLine::new(GCodeCommand::EndOfFile, None, None));

    let mut out = String::new();
    for line in &lines {
        out.push_str(&line.to_string());
        out.push('\n');
    }
    out
}

fn perimeters(
    lines: &mut Vec<GCodeLine>,
    expoly: &ExPolygon,
    z: f64,
    index: usize,
    config: &GCodeConfig,
) {
    loop_gcode(lines, &expoly.contour.points, z, Some(index), config);
    for hole in &expoly.holes {
        loop_gcode(lines, &hole.points, z, Some(index), config);
    }
}
