// The C ABI that libslic3r calls.
//
// Everything crosses as flat arrays and plain scalars, never a Rust or C++ type, so neither
// side has to know the other's layout. The one exception is LoadParams, which is repr(C) and
// mirrored field for field in LoadInfill.cpp; the C++ side static_asserts its size so a
// change here breaks the build instead of corrupting doubles.
//
// Vec3d is three packed doubles in Eigen (no alignment padding at that size), which is why
// a std::vector<Vec3d> can be handed over as a bare const double*. BeadModel.cpp asserts
// that too.
//
// The crate is built with panic = "abort", so nothing unwinds across this boundary.

use crate::bead::{self, MotionLimits, Vec3};

#[inline]
unsafe fn v3(p: *const f64) -> Vec3 {
    [*p, *p.add(1), *p.add(2)]
}

#[inline]
unsafe fn slice_f64<'a>(p: *const f64, n: usize) -> Option<&'a [f64]> {
    if p.is_null() || n == 0 { None } else { Some(std::slice::from_raw_parts(p, n)) }
}

#[no_mangle]
pub unsafe extern "C" fn drape_bead_charge_length(a: *const f64, b: *const f64, axis: *const f64) -> f64 {
    bead::charge_length(v3(a), v3(b), v3(axis))
}

#[no_mangle]
pub extern "C" fn drape_bead_area(width: f64, height: f64) -> f64 {
    bead::bead_area(width, height)
}

#[no_mangle]
pub extern "C" fn drape_bead_height_for_area(width: f64, area: f64) -> f64 {
    bead::bead_height_for_area(width, area)
}

#[no_mangle]
pub unsafe extern "C" fn drape_bead_segment_volume(
    a: *const f64,
    b: *const f64,
    width: f64,
    height_a: f32,
    height_b: f32,
    axis: *const f64,
) -> f64 {
    bead::segment_volume(v3(a), v3(b), width, height_a, height_b, v3(axis))
}

#[no_mangle]
pub extern "C" fn drape_bead_bridge_sag(span: f64, bridged: u8) -> f64 {
    bead::bridge_sag(span, bridged != 0)
}

#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn drape_bead_limit_feedrates(
    pts: *const f64,
    n_pts: usize,
    nominal: *const f64,
    n_nominal: usize,
    limits: *const MotionLimits,
    quantum: f64,
    caps: *const f64,
    n_caps: usize,
    glides: *const u8,
    n_glides: usize,
    move_length: *const f64,
    n_move: usize,
    out: *mut f64,
    out_cap: usize,
) -> usize {
    if pts.is_null() || limits.is_null() || n_pts < 2 {
        return 0;
    }
    let points: Vec<Vec3> = (0..n_pts).map(|i| v3(pts.add(3 * i))).collect();
    let nom: Vec<f64> = match slice_f64(nominal, n_nominal) {
        Some(s) => s.to_vec(),
        None => return 0,
    };
    let glide_vec: Option<Vec<bool>> = if glides.is_null() || n_glides == 0 {
        None
    } else {
        Some(std::slice::from_raw_parts(glides, n_glides).iter().map(|&b| b != 0).collect())
    };
    let v = bead::limit_feedrates(
        &points,
        &nom,
        &*limits,
        quantum,
        slice_f64(caps, n_caps),
        glide_vec.as_deref(),
        slice_f64(move_length, n_move),
    );
    if out.is_null() || out_cap < v.len() {
        return 0;
    }
    std::ptr::copy_nonoverlapping(v.as_ptr(), out, v.len());
    v.len()
}

use crate::load::{self, Dims, LoadParams};

#[no_mangle]
#[allow(clippy::too_many_arguments)]
pub unsafe extern "C" fn drape_load_solve(
    nx: u32,
    ny: u32,
    nz: u32,
    occ: *const u8,
    source: *const f32,
    sink: *const u8,
    params: *const LoadParams,
    out_potential: *mut f32,
    out_flux: *mut f32,
    out_direction: *mut f32,
    out_density: *mut f32,
    out_sweeps: *mut u32,
    out_residual: *mut f64,
) -> u32 {
    if occ.is_null() || source.is_null() || sink.is_null() || params.is_null() {
        return 1;
    }
    let d = Dims { nx: nx as usize, ny: ny as usize, nz: nz as usize };
    let n = d.cells();
    if n == 0 {
        return 2;
    }
    let field = load::solve(
        d,
        std::slice::from_raw_parts(occ, n),
        std::slice::from_raw_parts(source, n),
        std::slice::from_raw_parts(sink, n),
        &*params,
    );
    if !out_potential.is_null() {
        std::ptr::copy_nonoverlapping(field.potential.as_ptr(), out_potential, n);
    }
    if !out_flux.is_null() {
        std::ptr::copy_nonoverlapping(field.flux.as_ptr(), out_flux, n);
    }
    if !out_direction.is_null() {
        std::ptr::copy_nonoverlapping(field.direction.as_ptr(), out_direction, 3 * n);
    }
    if !out_density.is_null() {
        std::ptr::copy_nonoverlapping(field.density.as_ptr(), out_density, n);
    }
    if !out_sweeps.is_null() {
        *out_sweeps = field.sweeps;
    }
    if !out_residual.is_null() {
        *out_residual = field.residual;
    }
    0
}

#[no_mangle]
pub extern "C" fn drape_load_default_params(out: *mut LoadParams) {
    if !out.is_null() {
        unsafe { *out = LoadParams::default() };
    }
}
