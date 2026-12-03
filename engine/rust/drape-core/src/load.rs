// Load paths for load-aware infill.
//
// The user paints where force enters the part; the bed contact is where it leaves. This
// treats that as a steady current flowing through the solid and solves for the potential,
// so the flux magnitude |grad u| says how much load each cell is carrying. Infill density
// follows the flux, which puts material on the path between the load and its supports
// instead of spreading it evenly.
//
// Two formulations were tried and discarded, both of which pass the obvious invariant
// tests while being wrong, so they are worth naming:
//
//   - Fixing u = 1 on the painted cells (Dirichlet). A painted patch is then a flat
//     plateau with no gradient, so density DIPPED exactly where the user painted. The
//     paint is a source of current, not a fixed potential.
//   - Normalising with a 0.6 gamma. That lifts the mid-range so far that a whole part
//     saturates to the maximum and the field stops discriminating at all.
//
// |grad u| still vanishes at the symmetric peak directly under the paint, because current
// leaves it in every direction and the vector sum cancels. The paint therefore sets its
// own density directly (see `solve`), and the field carries it from there to the bed.
//
// What this is NOT: a stress model. It is potential flow, so it finds load paths, not
// von Mises stress. For a shelf loaded in the middle and supported at both ends the
// bottom of the span is peak tension, and this reads it as off-path and leaves it thin.
// Real stress needs linear elasticity, which is a much larger piece of work.
//
// The magnitudes are relative. Scaling every source scales the flux and its reference
// percentile together, so painting a whole part at one level gives the same answer
// whichever level it is; only differences between painted areas change the result.

use rayon::prelude::*;

pub const CELL_OUTSIDE: u8 = 0;
const REDUCE_CHUNK: usize = 1 << 14;

pub const CELL_INSIDE: u8 = 1;

#[derive(Clone, Copy, Debug)]
#[repr(C)]
pub struct LoadParams {
    pub iterations: u32,
    pub omega: f64,
    pub flux_percentile: f64,
    pub gamma: f64,
    pub min_density: f32,
    pub max_density: f32,
    pub spacing: f64,
}

impl Default for LoadParams {
    fn default() -> Self {
        Self {
            iterations: 4000,
            omega: 1.7,
            flux_percentile: 0.98,
            gamma: 1.0,
            min_density: 1.0,
            max_density: 4.0,
            spacing: 1.0,
        }
    }
}

pub struct LoadField {
    pub potential: Vec<f32>,
    pub flux: Vec<f32>,
    pub direction: Vec<f32>,
    pub density: Vec<f32>,
    pub sweeps: u32,
    pub residual: f64,
}

#[derive(Clone, Copy)]
pub struct Dims {
    pub nx: usize,
    pub ny: usize,
    pub nz: usize,
}

impl Dims {
    #[inline]
    pub fn cells(&self) -> usize {
        self.nx * self.ny * self.nz
    }
    #[inline]
    pub fn at(&self, i: usize, j: usize, k: usize) -> usize {
        (i * self.ny + j) * self.nz + k
    }
}

#[inline]
fn is_inside(occ: &[u8], idx: usize) -> bool {
    occ[idx] != CELL_OUTSIDE
}

fn neighbours(d: &Dims, i: usize, j: usize, k: usize) -> [(bool, usize); 6] {
    [
        (i > 0, if i > 0 { d.at(i - 1, j, k) } else { 0 }),
        (i + 1 < d.nx, if i + 1 < d.nx { d.at(i + 1, j, k) } else { 0 }),
        (j > 0, if j > 0 { d.at(i, j - 1, k) } else { 0 }),
        (j + 1 < d.ny, if j + 1 < d.ny { d.at(i, j + 1, k) } else { 0 }),
        (k > 0, if k > 0 { d.at(i, j, k - 1) } else { 0 }),
        (k + 1 < d.nz, if k + 1 < d.nz { d.at(i, j, k + 1) } else { 0 }),
    ]
}

// Normalise against a high percentile rather than the maximum: flux spikes sharply at the
// injection site and at the bed, and dividing by that spike flattens everything between.
fn percentile_of_positive(values: &[f32], q: f64) -> f32 {
    let mut v: Vec<f32> = values.iter().copied().filter(|x| *x > 0.).collect();
    if v.is_empty() {
        return 0.;
    }
    v.sort_unstable_by(|a, b| a.partial_cmp(b).unwrap_or(std::cmp::Ordering::Equal));
    let q = q.clamp(0., 1.);
    let idx = ((v.len() - 1) as f64 * q).round() as usize;
    v[idx.min(v.len() - 1)]
}

fn inside_degree(d: &Dims, occ: &[u8]) -> Vec<u8> {
    let mut deg = vec![0u8; d.cells()];
    for i in 0..d.nx {
        for j in 0..d.ny {
            for k in 0..d.nz {
                let idx = d.at(i, j, k);
                if !is_inside(occ, idx) {
                    continue;
                }
                let mut c = 0u8;
                for (ok, n) in neighbours(d, i, j, k) {
                    if ok && is_inside(occ, n) {
                        c += 1;
                    }
                }
                deg[idx] = c;
            }
        }
    }
    deg
}

fn apply_laplacian(d: &Dims, occ: &[u8], free: &[u8], deg: &[u8], x: &[f64], out: &mut [f64]) {
    let plane = d.ny * d.nz;
    out.par_chunks_mut(plane).enumerate().for_each(|(i, slab)| {
        for j in 0..d.ny {
            for k in 0..d.nz {
                let idx = d.at(i, j, k);
                let local = j * d.nz + k;
                if free[idx] == 0 {
                    slab[local] = 0.;
                    continue;
                }
                let mut sum = 0.0f64;
                for (ok, n) in neighbours(d, i, j, k) {
                    if ok && is_inside(occ, n) {
                        sum += x[n];
                    }
                }
                slab[local] = f64::from(deg[idx]) * x[idx] - sum;
            }
        }
    });
}

fn dot_free(a: &[f64], b: &[f64], free: &[u8]) -> f64 {
    let partial: Vec<f64> = a
        .par_chunks(REDUCE_CHUNK)
        .zip(b.par_chunks(REDUCE_CHUNK))
        .zip(free.par_chunks(REDUCE_CHUNK))
        .map(|((ac, bc), fc)| {
            let mut s = 0.0f64;
            for t in 0..ac.len() {
                if fc[t] != 0 {
                    s += ac[t] * bc[t];
                }
            }
            s
        })
        .collect();
    partial.iter().sum()
}

// The operator is the graph Laplacian over the inside cells with the fixed (bed) rows
// eliminated, so it is symmetric positive definite and plain CG applies. Red-black SOR was
// the first implementation and needed O(N^2) sweeps -- 10,104 at 96^3 against CG's 615.
// Multigrid would cut the iteration count to O(1), which is only worth it below ~1 mm cells.
//
// Cells with no inside neighbour are excluded via `free`, which also keeps the Jacobi
// preconditioner from dividing by a zero degree.
fn solve_cg(d: &Dims, occ: &[u8], free: &[u8], deg: &[u8], b: &[f64], max_iters: u32, tol: f64)
    -> (Vec<f64>, u32, f64)
{
    let n = d.cells();
    let mut x = vec![0.0f64; n];
    let mut r = b.to_vec();
    for i in 0..n {
        if free[i] == 0 {
            r[i] = 0.;
        }
    }
    let b_norm = dot_free(&r, &r, free).sqrt();
    if b_norm <= 0. {
        return (x, 0, 0.);
    }
    let precondition = |r: &[f64], z: &mut [f64]| {
        z.par_chunks_mut(REDUCE_CHUNK)
            .zip(r.par_chunks(REDUCE_CHUNK))
            .zip(free.par_chunks(REDUCE_CHUNK))
            .zip(deg.par_chunks(REDUCE_CHUNK))
            .for_each(|(((zc, rc), fc), dc)| {
                for t in 0..zc.len() {
                    zc[t] = if fc[t] != 0 && dc[t] > 0 { rc[t] / f64::from(dc[t]) } else { 0. };
                }
            });
    };
    let mut z = vec![0.0f64; n];
    precondition(&r, &mut z);
    let mut p = z.clone();
    let mut rz = dot_free(&r, &z, free);
    let mut ap = vec![0.0f64; n];
    let mut iters = 0u32;
    let mut residual = b_norm;
    for it in 0..max_iters {
        apply_laplacian(d, occ, free, deg, &p, &mut ap);
        let p_ap = dot_free(&p, &ap, free);
        if p_ap.abs() <= f64::MIN_POSITIVE {
            iters = it;
            break;
        }
        let alpha = rz / p_ap;
        x.par_chunks_mut(REDUCE_CHUNK)
            .zip(r.par_chunks_mut(REDUCE_CHUNK))
            .zip(p.par_chunks(REDUCE_CHUNK))
            .zip(ap.par_chunks(REDUCE_CHUNK))
            .zip(free.par_chunks(REDUCE_CHUNK))
            .for_each(|((((xc, rc), pc), ac), fc)| {
                for t in 0..xc.len() {
                    if fc[t] != 0 {
                        xc[t] += alpha * pc[t];
                        rc[t] -= alpha * ac[t];
                    }
                }
            });
        residual = dot_free(&r, &r, free).sqrt();
        iters = it + 1;
        if residual <= tol * b_norm {
            break;
        }
        precondition(&r, &mut z);
        let rz_next = dot_free(&r, &z, free);
        let beta = rz_next / rz;
        rz = rz_next;
        p.par_chunks_mut(REDUCE_CHUNK)
            .zip(z.par_chunks(REDUCE_CHUNK))
            .zip(free.par_chunks(REDUCE_CHUNK))
            .for_each(|((pc, zc), fc)| {
                for t in 0..pc.len() {
                    if fc[t] != 0 {
                        pc[t] = zc[t] + beta * pc[t];
                    }
                }
            });
    }
    (x, iters, residual / b_norm)
}

pub fn solve(d: Dims, occ: &[u8], source: &[f32], sink: &[u8], p: &LoadParams) -> LoadField {
    let n = d.cells();
    let mut potential = vec![0.0f32; n];
    let mut fixed = vec![0u8; n];
    let mut any_source = false;
    let mut any_sink = false;
    let mut inject = vec![0.0f32; n];
    for idx in 0..n {
        if !is_inside(occ, idx) {
            continue;
        }
        if sink[idx] != 0 {
            potential[idx] = 0.;
            fixed[idx] = 1;
            any_sink = true;
        } else if source[idx] > 0. {
            inject[idx] = source[idx];
            any_source = true;
        }
    }
    let mut sweeps = 0u32;
    let mut residual = 0.0f64;
    if any_source && any_sink {
        let deg = inside_degree(&d, occ);
        let mut free = vec![0u8; n];
        for idx in 0..n {
            if is_inside(occ, idx) && fixed[idx] == 0 && deg[idx] > 0 {
                free[idx] = 1;
            }
        }
        let h2 = p.spacing.max(1e-9) * p.spacing.max(1e-9);
        let mut rhs = vec![0.0f64; n];
        for idx in 0..n {
            if free[idx] != 0 {
                rhs[idx] = f64::from(inject[idx]) * h2;
            }
        }
        let (x, iters, rel) = solve_cg(&d, occ, &free, &deg, &rhs, p.iterations, 1e-8);
        for idx in 0..n {
            potential[idx] = x[idx] as f32;
        }
        sweeps = iters;
        residual = rel;
    }

    let mut flux = vec![0.0f32; n];
    let mut direction = vec![0.0f32; 3 * n];
    let inv = 1.0 / p.spacing.max(1e-9);
    if any_source && any_sink {
        for i in 0..d.nx {
            for j in 0..d.ny {
                for k in 0..d.nz {
                    let idx = d.at(i, j, k);
                    if !is_inside(occ, idx) {
                        continue;
                    }
                    let nb = neighbours(&d, i, j, k);
                    let mut g = [0.0f64; 3];
                    for axis in 0..3 {
                        let (lo_ok, lo) = nb[2 * axis];
                        let (hi_ok, hi) = nb[2 * axis + 1];
                        let lo_in = lo_ok && is_inside(occ, lo);
                        let hi_in = hi_ok && is_inside(occ, hi);
                        g[axis] = match (lo_in, hi_in) {
                            (true, true) => 0.5 * (f64::from(potential[hi]) - f64::from(potential[lo])) * inv,
                            (true, false) => (f64::from(potential[idx]) - f64::from(potential[lo])) * inv,
                            (false, true) => (f64::from(potential[hi]) - f64::from(potential[idx])) * inv,
                            (false, false) => 0.,
                        };
                    }
                    let m = (g[0] * g[0] + g[1] * g[1] + g[2] * g[2]).sqrt();
                    flux[idx] = m as f32;
                    if m > 0. {
                        direction[3 * idx] = (g[0] / m) as f32;
                        direction[3 * idx + 1] = (g[1] / m) as f32;
                        direction[3 * idx + 2] = (g[2] / m) as f32;
                    }
                }
            }
        }
    }

    let reference = percentile_of_positive(&flux, p.flux_percentile);
    let source_peak = source.iter().fold(0.0f32, |m, v| m.max(*v));
    let gamma = if p.gamma > 0. { p.gamma } else { 1. };
    let lo = p.min_density.min(p.max_density);
    let hi = p.min_density.max(p.max_density);
    let mut density = vec![lo; n];
    for idx in 0..n {
        if !is_inside(occ, idx) {
            density[idx] = 0.;
            continue;
        }
        if reference <= 0. {
            continue;
        }
        let carried = (f64::from(flux[idx]) / f64::from(reference)).clamp(0., 1.);
        let painted = if source_peak > 0. { f64::from(source[idx]) / f64::from(source_peak) } else { 0. };
        let t = carried.max(painted).clamp(0., 1.).powf(gamma);
        density[idx] = lo + (hi - lo) * t as f32;
    }

    LoadField { potential, flux, direction, density, sweeps, residual }
}
