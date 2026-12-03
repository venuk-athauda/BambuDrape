// Bead geometry and feedrate limiting, ported from libslic3r/Nonplanar/BeadModel.cpp.
//
// This mirrors the C++ statement for statement on purpose. The C++ bodies are still there
// behind #else, and equivalence is the whole point of the port: the two must agree to the
// last bit, because the same numbers decide how much filament every non-planar move gets.
// Keeping the operation order identical is what makes that true -- reordering a sum here
// would silently change the flow on a sloped move.
//
// If you change anything in here, the bead tests in tests/libslic3r/test_nonplanar_bead.cpp
// must still pass against both paths, and a dome slice must come out byte-identical apart
// from its timestamp. Perturbing bead_area by 0.1% is enough to fail those tests, which is
// the check that the C++ is really calling through here rather than using its own copy.

pub const PI: f64 = 3.141592653589793238;
pub const EPSILON: f64 = 1e-4;

pub const BRIDGE_SAG_COEFFICIENT: f64 = 0.01;
pub const BRIDGE_SAG_MAX: f64 = 0.4;
pub const BRIDGED_SAG_FACTOR: f64 = 0.5;

pub type Vec3 = [f64; 3];

#[derive(Clone, Copy, Debug, Default)]
#[repr(C)]
pub struct MotionLimits {
    pub max_v_xy: f64,
    pub max_a_xy: f64,
    pub max_v_z: f64,
    pub max_a_z: f64,
    pub max_jerk_xy: f64,
    pub max_jerk_z: f64,
    pub junction_deviation: f64,
    pub segment_rate: f64,
}

#[inline]
fn sub(b: Vec3, a: Vec3) -> Vec3 {
    [b[0] - a[0], b[1] - a[1], b[2] - a[2]]
}

#[inline]
fn dot(a: Vec3, b: Vec3) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
fn norm(v: Vec3) -> f64 {
    dot(v, v).sqrt()
}

pub fn charge_length(a: Vec3, b: Vec3, tool_axis: Vec3) -> f64 {
    let d = sub(b, a);
    let k = dot(d, tool_axis);
    norm([d[0] - k * tool_axis[0], d[1] - k * tool_axis[1], d[2] - k * tool_axis[2]])
}

pub fn bead_area(width: f64, height: f64) -> f64 {
    height * (width - height * (1. - 0.25 * PI))
}

pub fn bead_height_for_area(width: f64, area: f64) -> f64 {
    let a = 1. - 0.25 * PI;
    let disc = width * width - 4. * a * area;
    (width - disc.max(0.).sqrt()) / (2. * a)
}

pub fn segment_volume(a: Vec3, b: Vec3, width: f64, height_a: f32, height_b: f32, tool_axis: Vec3) -> f64 {
    let h = 0.5 * (f64::from(height_a) + f64::from(height_b));
    bead_area(width, h).max(0.) * charge_length(a, b, tool_axis)
}

pub fn bridge_sag(span: f64, bridged: bool) -> f64 {
    let sag = BRIDGE_SAG_MAX.min(BRIDGE_SAG_COEFFICIENT * span * span);
    if bridged { BRIDGED_SAG_FACTOR * sag } else { sag }
}

fn shallow_junction_caps(pts: &[Vec3], length: &[f64], limits: &MotionLimits) -> Vec<f64> {
    let n = length.len();
    let mut cap = vec![f64::INFINITY; n + 1];
    let cos_shallow = (PI / 4.).cos();
    for i in 1..n {
        if length[i - 1] <= 0. || length[i] <= 0. {
            continue;
        }
        let d0 = sub(pts[i], pts[i - 1]);
        let d1 = sub(pts[i + 1], pts[i]);
        let u0 = [d0[0] / length[i - 1], d0[1] / length[i - 1], d0[2] / length[i - 1]];
        let u1 = [d1[0] / length[i], d1[1] / length[i], d1[2] / length[i]];
        let c = dot(u0, u1);
        if c < cos_shallow || c > 1. - 1e-12 {
            continue;
        }
        let mut v = f64::INFINITY;
        let sin_half = (0.5 * (1. - c)).sqrt();
        if limits.junction_deviation > 0. && limits.max_a_xy > 0. {
            let s = (0.5 * (1. + c)).sqrt().min(1. - 1e-9);
            v = (limits.max_a_xy * limits.junction_deviation * s / (1. - s)).sqrt();
        } else {
            let dv = [(u1[0] - u0[0]).abs(), (u1[1] - u0[1]).abs(), (u1[2] - u0[2]).abs()];
            if limits.max_jerk_xy > 0. {
                v = v.min(limits.max_jerk_xy / dv[0].max(dv[1]).max(1e-12));
            }
            if limits.max_jerk_z > 0. && dv[2] > 1e-12 {
                v = v.min(limits.max_jerk_z / dv[2]);
            }
        }
        if limits.max_a_xy > 0. && sin_half > 1e-9 {
            v = v.min((limits.max_a_xy * 0.25 * (length[i - 1] + length[i]) / sin_half).sqrt());
        }
        cap[i] = v;
    }
    cap
}

fn road_speed(soft: &[f64], length: &[f64], begin: usize, end: usize, fraction: f64) -> f64 {
    let mut v: Vec<(f64, f64)> = Vec::new();
    let mut total = 0.;
    for i in begin..end {
        if length[i] > 0. {
            v.push((soft[i], length[i]));
            total += length[i];
        }
    }
    if v.is_empty() {
        return soft[begin];
    }
    v.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let mut below = 0.;
    for &(speed, l) in &v {
        below += l;
        if below >= (1. - fraction) * total {
            return speed;
        }
    }
    v[v.len() - 1].0
}

pub fn limit_feedrates(
    pts: &[Vec3],
    nominal: &[f64],
    limits: &MotionLimits,
    quantum: f64,
    caps: Option<&[f64]>,
    glides: Option<&[bool]>,
    move_length: Option<&[f64]>,
) -> Vec<f64> {
    if pts.len() < 2 {
        return Vec::new();
    }
    let n = pts.len() - 1;
    let glide = |i: usize| glides.map_or(false, |g| i < g.len() && g[i]);
    let mut length = vec![0.; n];
    let mut slope = vec![0.; n];
    let mut hard = nominal.to_vec();
    let mut soft = nominal.to_vec();
    hard.resize(n, 0.);
    soft.resize(n, 0.);
    for i in 0..n {
        let d = sub(pts[i + 1], pts[i]);
        let nd = norm(d);
        length[i] = if nd < EPSILON { 0. } else { nd };
        slope[i] = if length[i] > 0. { d[2] / length[i] } else { 0. };
        if let Some(c) = caps {
            if i < c.len() && !glide(i) {
                hard[i] = hard[i].min(c[i]);
            }
        }
        if length[i] <= 0. {
            continue;
        }
        if limits.max_v_z > 0. && slope[i].abs() > 0. {
            hard[i] = hard[i].min(limits.max_v_z / slope[i].abs());
        }
        if limits.max_v_xy > 0. {
            let xy = (d[0] * d[0] + d[1] * d[1]).sqrt() / length[i];
            if xy > 0. {
                hard[i] = hard[i].min(limits.max_v_xy / xy);
            }
        }
    }

    if limits.max_a_z > 0. {
        for i in 1..n {
            let ds = 0.5 * (length[i - 1] + length[i]);
            if ds <= 0. {
                continue;
            }
            let curvature = (slope[i] - slope[i - 1]).abs() / ds;
            if curvature <= 0. {
                continue;
            }
            let cap = (limits.max_a_z / curvature).sqrt();
            hard[i - 1] = hard[i - 1].min(cap);
            hard[i] = hard[i].min(cap);
        }
    }

    if limits.segment_rate > 0. {
        for i in 0..n {
            let l = match move_length {
                Some(m) if length[i] > 0. => m[i],
                _ => length[i],
            };
            soft[i] = soft[i].min(limits.segment_rate * l);
        }
    }
    let junction = shallow_junction_caps(pts, &length, limits);
    let reach = |cap: f64, l: f64| {
        if limits.max_a_xy > 0. && cap.is_finite() {
            (cap * cap + 0.5 * limits.max_a_xy * l).sqrt()
        } else {
            cap
        }
    };
    for i in 0..n {
        if !glide(i) {
            soft[i] = soft[i].min(reach(junction[i], length[i])).min(reach(junction[i + 1], length[i]));
        }
    }

    let mut v = vec![0.; n];
    let mut begin = 0;
    while begin < n {
        let mut end = begin + 1;
        while end < n && nominal[end] == nominal[begin] {
            end += 1;
        }
        let road = road_speed(&soft, &length, begin, end, 0.5);
        for i in begin..end {
            v[i] = road.min(hard[i]);
        }
        begin = end;
    }

    if quantum > 0. && quantum < 1. {
        let step = (1. - quantum).ln();
        for i in 0..n {
            if nominal[i] <= 0. {
                continue;
            }
            if v[i] >= nominal[i] * (1. - 1e-9) {
                v[i] = nominal[i];
                continue;
            }
            let k = (v[i].max(1e-6) / nominal[i]).ln() / step - 1e-9;
            v[i] = nominal[i] * (k.ceil() * step).exp();
        }
    }
    v
}
