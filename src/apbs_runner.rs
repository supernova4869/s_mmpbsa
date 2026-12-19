
// APBS routines - Front-end routines
// Port of src/routines.c

use apbs_generic::error::{ApbsError, ApbsResult};
use apbs_generic::nosh::{NOsh, NOshCalc};
use apbs_generic::valist::Valist;
use apbs_generic::vhal::ijk;
use apbs_generic::vpbe::Vpbe;

use std::collections::HashMap;
use std::cell::RefCell;
use std::sync::RwLock;
use std::sync::atomic::{AtomicBool, AtomicI8, Ordering};
use std::sync::Arc;
use std::sync::OnceLock;

thread_local! {
    static STDOUT_CAPTURE: RefCell<Option<Vec<String>>> = const { RefCell::new(None) };
}

macro_rules! println {
    () => {
        std::println!()
    };
    ($($arg:tt)*) => {{
        let line = format!($($arg)*);
        let captured = STDOUT_CAPTURE.with(|capture| {
            let mut capture = capture.borrow_mut();
            if let Some(lines) = capture.as_mut() {
                lines.push(line.clone());
                true
            } else {
                false
            }
        });
        if !captured {
            std::println!("{}", line);
        }
    }};
}

fn debug_enabled() -> bool {
    static DEBUG: OnceLock<bool> = OnceLock::new();
    *DEBUG.get_or_init(|| std::env::var_os("APBS_RUST_DEBUG").is_some())
}

fn kt_to_kjmol(temp: f64) -> f64 {
    apbs_generic::vunit::KB * 1e-3 * apbs_generic::vunit::NA * temp
}

fn report_mg_total_energy(
    pbeparm: &apbs_generic::pbeparm::PBEparm,
    energy_kt: f64,
) {
    let conv = kt_to_kjmol(pbeparm.temp);
    println!("  Total electrostatic energy = {:1.12E} kJ/mol", energy_kt * conv);
}

fn report_mg_energy_components(
    pbeparm: &apbs_generic::pbeparm::PBEparm,
    vpmg: &apbs_mg::vpmg::Vpmg,
) {
    let conv = kt_to_kjmol(pbeparm.temp);
    let total = vpmg.energy(1);
    let qf = vpmg.qf_energy(1);
    let qm = vpmg.qm_energy(1);
    let diel = vpmg.diel_energy(1);

    println!("  Total electrostatic energy = {:1.12E} kJ/mol", total * conv);
    println!("  Fixed charge energy = {} kJ/mol", 0.5 * qf * conv);
    println!("  Mobile charge energy = {} kJ/mol", qm * conv);
    println!("  Dielectric energy = {} kJ/mol", diel * conv);
    println!("  Per-atom energies:");
    let num_atoms = vpmg.pbe.alist.number_atoms();
    for i in 0..num_atoms {
        println!(
            "      Atom {}:  {:1.12E} kJ/mol",
            i,
            0.5 * vpmg.qf_atom_energy(i) * conv
        );
    }
}

enum ElecResult {
    Mg {
        energy: f64,
        vpmg: apbs_mg::vpmg::Vpmg,
    },
}

/// Molecules provided in memory instead of the PQR/PDB files named by the
/// READ section, keyed by the molecule reference of the ELEC/APOLAR blocks
/// (`mol 1` -> "1", `mol 2` -> "2", ...).  A missing key falls back to
/// loading the file named in the READ section.
pub(crate) type MemMols = HashMap<String, Arc<Valist>>;

fn load_molecule(
    nosh: &NOsh,
    mem_mols: Option<&MemMols>,
    name: &str,
    input_format: apbs_generic::nosh::NOshInputFormat,
) -> ApbsResult<Arc<Valist>> {
    if let Some(mem) = mem_mols {
        if let Some(alist) = mem.get(name) {
            return Ok(alist.clone());
        }
    }
    let mol_path = nosh.get_mol_path(name)?;
    let mut alist = Valist::new();
    match input_format {
        apbs_generic::nosh::NOshInputFormat::Pqr => {
            alist.read_pqr(None, &mol_path)?;
        }
        apbs_generic::nosh::NOshInputFormat::Pdb => {
            alist.read_pdb(None, &mol_path)?;
        }
        _ => {
            return Err(ApbsError::UnsupportedFormat(
                "Only PQR and PDB input supported".to_string(),
            ));
        }
    }
    Ok(Arc::new(alist))
}

// -- Warm start: reuse the previous frame's converged PB potential ---------
//
// s_mmpbsa solves the same six PB problems (complex/receptor/ligand x
// solvated/vacuum) once per trajectory frame.  Consecutive frames differ
// only by small atom displacements, so the previous frame's converged
// potential is a far better initial guess than zero.  All PB frames share
// one grid — the elementwise maximum of the per-frame molecule bounds —
// so the previous frame's coarse- and fine-grid potentials apply to the
// next frame's matching grids as exact initial guesses (the trilinear
// gather below only runs as a fallback when the geometries differ).  The
// multigrid stopping test is a relative residual, so a warm guess only
// reduces the V-cycle count: the converged solution stays within the
// solver tolerance of the cold-start result.
//
// On by default; `APBS_RUST_WARM_START=0` (or false/no) disables it.
// Frames are solved sequentially, so one entry per calculation bounds the
// extra memory at one frame's worth of grids (per-frame entries are
// overwritten, never accumulated).  Grids beyond WARM_MAX_POINTS are not
// cached.

/// Grid geometry of one ELEC calculation (fine grid point coordinates are
/// xmin + i*hx, ymin + j*hy, zmin + k*hz).
#[derive(Clone, Copy)]
struct WarmGeom {
    nx: usize,
    ny: usize,
    nz: usize,
    xmin: f64,
    ymin: f64,
    zmin: f64,
    hx: f64,
    hy: f64,
    hzed: f64,
}

impl WarmGeom {
    fn of_pmgp(p: &apbs_mg::vpmgp::Vpmgp) -> Self {
        WarmGeom {
            nx: p.nx as usize,
            ny: p.ny as usize,
            nz: p.nz as usize,
            xmin: p.xmin,
            ymin: p.ymin,
            zmin: p.zmin,
            hx: p.hx,
            hy: p.hy,
            hzed: p.hzed,
        }
    }

    /// Whether two grids are point-for-point identical, i.e. a cached
    /// potential can be copied instead of interpolated.  The shared PB grid
    /// (same bounds, same dime/df text for every frame) makes this the
    /// normal case for consecutive frames of one system.
    fn same_grid_as(&self, other: &WarmGeom) -> bool {
        self.nx == other.nx
            && self.ny == other.ny
            && self.nz == other.nz
            && self.xmin == other.xmin
            && self.ymin == other.ymin
            && self.zmin == other.zmin
            && self.hx == other.hx
            && self.hy == other.hy
            && self.hzed == other.hzed
    }
}

struct WarmPot {
    geom: WarmGeom,
    u: Vec<f64>,
}

/// Skip caching absurdly large grids (~512 MB of f64 each, six of them).
const WARM_MAX_POINTS: usize = 64_000_000;

static WARM_POTS: OnceLock<RwLock<HashMap<String, WarmPot>>> = OnceLock::new();
static WARM_START_OVERRIDE: AtomicI8 = AtomicI8::new(-1);
static WARM_HITS: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

fn warm_pots() -> &'static RwLock<HashMap<String, WarmPot>> {
    WARM_POTS.get_or_init(|| RwLock::new(HashMap::new()))
}

/// Test hook: number of solves seeded from a previous frame's potential.
#[cfg(test)]
pub fn warm_hits() -> usize {
    WARM_HITS.load(Ordering::Relaxed)
}

/// Test hook: force the warm start on/off regardless of the environment.
#[cfg(test)]
pub fn set_warm_start_override(on: bool) {
    WARM_START_OVERRIDE.store(if on { 1 } else { 0 }, Ordering::Relaxed);
}

/// Test hook: drop every cached potential.
#[cfg(test)]
pub fn warm_pots_clear() {
    warm_pots().write().unwrap().clear();
    WARM_HITS.store(0, Ordering::Relaxed);
}

fn warm_start_enabled() -> bool {
    match WARM_START_OVERRIDE.load(Ordering::Relaxed) {
        0 => false,
        1 => true,
        _ => {
            // The warm start belongs to the pb_fast_path: with the fast
            // path off, frames are gridded from their own bounds and solve
            // exactly as before the warm start existed.  The environment
            // variable can still disable it within the fast path.
            if !WARM_START_PB_FAST.load(Ordering::Relaxed) {
                return false;
            }
            std::env::var("APBS_RUST_WARM_START")
                .map(|v| !matches!(v.as_str(), "0" | "false" | "FALSE" | "no" | "NO"))
                .unwrap_or(true)
        }
    }
}

/// Whether warm-start seeding runs with the pb_fast_path setting.  The
/// switch starts as on so that solver runs without a settings file (the unit
/// tests) exercise the optimized path; s_mmpbsa applies the setting, which
/// defaults to off, through `set_pb_warm_start` when it starts.
/// The test override (`set_warm_start_override`) takes precedence.
static WARM_START_PB_FAST: AtomicBool = AtomicBool::new(true);

/// Ties the warm-start seeding to the pb_fast_path setting.
pub fn set_pb_warm_start(on: bool) {
    WARM_START_PB_FAST.store(on, Ordering::Relaxed);
}

/// Calc names look like "{system}_{time}ns_{com|rec|lig}_{SOL|VAC}", with
/// mg-auto expanding every ELEC calc into focusing levels: `<calc>_<level>`
/// for all but the finest, which keeps the plain `<calc>` name.  Strip the
/// frame-time token (stable across the frames of one system) and tag the
/// focusing level (coarse and fine potentials must not cross-seed).
/// Anything not matching the pattern (APOLAR calcs) returns None and is
/// never warm-started.
fn warm_key(calc_name: &str) -> Option<String> {
    let (base, level) = match calc_name.rsplit_once('_') {
        Some((b, suffix))
            if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) =>
        {
            (b, Some(suffix))
        }
        _ => (calc_name, None),
    };
    let (base, kind) = ["_SOL", "_VAC"]
        .into_iter()
        .find_map(|k| base.strip_suffix(k).map(|b| (b, k)))?;
    let (sys_time, part) = base.rsplit_once('_')?;
    let (sys, time) = sys_time.rsplit_once('_')?;
    let time_ok = time
        .strip_suffix("ns")
        .and_then(|t| t.parse::<f64>().ok())
        .is_some();
    if sys.is_empty() || part.is_empty() || !time_ok {
        return None;
    }
    Some(match level {
        Some(l) => format!("{sys}_{part}{kind}@{l}"),
        None => format!("{sys}_{part}{kind}"),
    })
}

/// Copies the source potential onto the destination grid's interior when
/// both grids are point-for-point identical (the shared-grid warm start).
/// Destination padding is left untouched (the multigrid treats it as
/// homogeneous Dirichlet — build_a folds the true boundary values into the
/// RHS), exactly matching the all-zero cold-start semantics.
fn warm_copy_seed(dst: &mut [f64], d: WarmGeom, src: &[f64]) {
    if d.nx < 3 || d.ny < 3 || d.nz < 3 {
        return;
    }
    // The x rows are contiguous: copy each interior (j, k) row in one call.
    for k in 1..d.nz - 1 {
        for j in 1..d.ny - 1 {
            let lo = ijk(1, j, k, d.nx, d.ny);
            let hi = lo + d.nx - 2;
            dst[lo..hi].copy_from_slice(&src[lo..hi]);
        }
    }
}

/// Per-destination-axis trilinear source indices: for each destination index
/// the (lower, upper, weight) source pair, or None when the destination
/// plane lies outside the source grid.
fn warm_axis_map(
    n: usize,
    min: f64,
    h: f64,
    sn: usize,
    smin: f64,
    sh: f64,
) -> Vec<Option<(usize, usize, f64)>> {
    (0..n)
        .map(|i| {
            let f = (min + i as f64 * h - smin) / sh;
            if !(0.0..=((sn - 1) as f64)).contains(&f) {
                return None;
            }
            let i0 = (f.floor() as usize).min(sn.saturating_sub(1));
            let i1 = (i0 + 1).min(sn - 1);
            Some((i0, i1, f - i0 as f64))
        })
        .collect()
}

/// Trilinear gather of the source potential onto the destination grid's
/// interior; destination padding is left untouched (the multigrid treats it
/// as homogeneous Dirichlet — build_a folds the true boundary values into
/// the RHS), exactly matching the all-zero cold-start semantics.
fn warm_trilinear_seed(dst: &mut [f64], d: WarmGeom, src: &[f64], s: WarmGeom) {
    if d.nx < 3 || d.ny < 3 || d.nz < 3 {
        return;
    }
    let mx = warm_axis_map(d.nx, d.xmin, d.hx, s.nx, s.xmin, s.hx);
    let my = warm_axis_map(d.ny, d.ymin, d.hy, s.ny, s.ymin, s.hy);
    let mz = warm_axis_map(d.nz, d.zmin, d.hzed, s.nz, s.zmin, s.hzed);
    for k in 1..d.nz - 1 {
        let Some((k0, k1, wz)) = mz[k] else { continue };
        for j in 1..d.ny - 1 {
            let Some((j0, j1, wy)) = my[j] else { continue };
            for i in 1..d.nx - 1 {
                let Some((i0, i1, wx)) = mx[i] else { continue };
                let v = src[ijk(i0, j0, k0, s.nx, s.ny)] * (1.0 - wx) * (1.0 - wy) * (1.0 - wz)
                    + src[ijk(i1, j0, k0, s.nx, s.ny)] * wx * (1.0 - wy) * (1.0 - wz)
                    + src[ijk(i0, j1, k0, s.nx, s.ny)] * (1.0 - wx) * wy * (1.0 - wz)
                    + src[ijk(i1, j1, k0, s.nx, s.ny)] * wx * wy * (1.0 - wz)
                    + src[ijk(i0, j0, k1, s.nx, s.ny)] * (1.0 - wx) * (1.0 - wy) * wz
                    + src[ijk(i1, j0, k1, s.nx, s.ny)] * wx * (1.0 - wy) * wz
                    + src[ijk(i0, j1, k1, s.nx, s.ny)] * (1.0 - wx) * wy * wz
                    + src[ijk(i1, j1, k1, s.nx, s.ny)] * wx * wy * wz;
                dst[ijk(i, j, k, d.nx, d.ny)] = v;
            }
        }
    }
}

/// Seed `vpmg.u` with the previous frame's potential for this calculation.
/// Returns whether a cached potential was found and interpolated.
fn seed_warm_guess(vpmg: &mut apbs_mg::vpmg::Vpmg, key: &str) -> bool {
    let map = warm_pots().read().unwrap();
    let Some(prev) = map.get(key) else {
        return false;
    };
    let geom = WarmGeom::of_pmgp(&vpmg.pmgp);
    let nf = geom.nx * geom.ny * geom.nz;
    if vpmg.u.len() < nf || prev.u.len() < prev.geom.nx * prev.geom.ny * prev.geom.nz {
        return false;
    }
    if geom.same_grid_as(&prev.geom) {
        // All PB frames share one grid (the elementwise maximum of the
        // per-frame molecule bounds), so the previous frame's converged
        // coarse- or fine-grid potential is already on the right mesh:
        // seed it directly instead of interpolating.
        warm_copy_seed(&mut vpmg.u[..nf], geom, &prev.u);
    } else {
        warm_trilinear_seed(&mut vpmg.u[..nf], geom, &prev.u, prev.geom);
    }
    drop(map);
    WARM_HITS.fetch_add(1, Ordering::Relaxed);
    true
}

/// Cache this calculation's converged potential for the next frame.
fn store_warm_pot(vpmg: &apbs_mg::vpmg::Vpmg, key: &str) {
    let geom = WarmGeom::of_pmgp(&vpmg.pmgp);
    let nf = geom.nx * geom.ny * geom.nz;
    if nf > WARM_MAX_POINTS || vpmg.u.len() < nf {
        return;
    }
    let pot = WarmPot {
        geom,
        u: vpmg.u[..nf].to_vec(),
    };
    warm_pots().write().unwrap().insert(key.to_string(), pot);
}

/// Run an ELEC (electrostatics) calculation
fn run_elec(
    nosh: &NOsh,
    elec: &apbs_generic::nosh::NOshElec,
    pmg_old: Option<&mut apbs_mg::vpmg::Vpmg>,
    mem_mols: Option<&MemMols>,
) -> ApbsResult<ElecResult> {
    // Load molecules
    let mut molecules = Vec::new();
    for mol_name in &elec.molecules {
        molecules.push(load_molecule(nosh, mem_mols, mol_name, elec.input_format)?);
    }

    // Create PBE object
    let pbeparm = &elec.pbeparm;
    let mgparm = &elec.mgparm;

    // Create PBE
    let alist = if !molecules.is_empty() {
        molecules[0].clone()
    } else {
        return Err(ApbsError::InvalidParameter("No molecules loaded".to_string()));
    };

    let vpbe = Arc::new(Vpbe::new(
        alist.clone(),
        pbeparm.nion,
        &pbeparm.ionc,
        &pbeparm.ionr,
        &pbeparm.ionq,
        pbeparm.temp,
        pbeparm.pdie,
        pbeparm.sdie,
        pbeparm.srad,
        pbeparm.bcfl as i32,
        pbeparm.sdens,
        pbeparm.zmem,
        pbeparm.lmem,
        pbeparm.mdie,
        pbeparm.memv,
    )?);

    // Create MG solver
    let mut mgparm_clone = mgparm.clone();
    for d in 0..3 {
        if matches!(mgparm_clone.cmeth, apbs_generic::mgparm::MGparmCentMeth::Molecule) && mgparm_clone.center[d] == 0.0 {
            mgparm_clone.center[d] = vpbe.solute_center[d];
        }
        if matches!(mgparm_clone.ccmeth, apbs_generic::mgparm::MGparmCentMeth::Molecule) && mgparm_clone.ccenter[d] == 0.0 {
            mgparm_clone.ccenter[d] = vpbe.solute_center[d];
        }
        if matches!(mgparm_clone.fcmeth, apbs_generic::mgparm::MGparmCentMeth::Molecule) && mgparm_clone.fcenter[d] == 0.0 {
            mgparm_clone.fcenter[d] = vpbe.solute_center[d];
        }
    }
    // Compute grid spacing if not set (for mg-auto)
    for d in 0..3 {
        if mgparm_clone.grid[d] == 0.0 && mgparm_clone.glen[d] > 0.0 && mgparm_clone.dime[d] > 1 {
            mgparm_clone.grid[d] = mgparm_clone.glen[d] / (mgparm_clone.dime[d] - 1) as f64;
        }
    }
    let mut pmgp = apbs_mg::vpmgp::Vpmgp::new(&mgparm_clone);
    pmgp.bcfl = pbeparm.bcfl;
    // Set nonlinearity flag based on PBE type
    pmgp.nonlin = match pbeparm.pbetype {
        apbs_generic::vhal::VhalPBEType::NPBE => 1,
        apbs_generic::vhal::VhalPBEType::NRPBE => 1,
        _ => 0,
    };
    if debug_enabled() {
        eprintln!("[DEBUG]   Vpmgp: nx={}, ny={}, nz={}, hx={:.4}, hy={:.4}, hz={:.4}, xmin={:.2}, ymin={:.2}, zmin={:.2}, bcfl={:?}", pmgp.nx, pmgp.ny, pmgp.nz, pmgp.hx, pmgp.hy, pmgp.hzed, pmgp.xmin, pmgp.ymin, pmgp.zmin, pmgp.bcfl);
    }

    let focus_flag = if pmg_old.is_some() { 1 } else { 0 };
    let mut vpmg = apbs_mg::vpmg::Vpmg::new(
        pmgp,
        vpbe,
        focus_flag,
        pmg_old.as_deref(),
        pbeparm,
        pbeparm.calc_energy,
    );

    // Set partition mask to 1.0 everywhere (single partition)
    vpmg.unset_part();

    // Fill coefficients
    let t_fillco = std::time::Instant::now();
    vpmg.fillco(
        pbeparm.srfm,
        pbeparm.swin,
        mgparm.chgm,
    )?;

    // Debug: check coefficient arrays
    let nf = (vpmg.pmgp.nx * vpmg.pmgp.ny * vpmg.pmgp.nz) as usize;
    let a1_nan = vpmg.a1cf[..nf].iter().any(|x| x.is_nan());
    let f_nan = vpmg.fcf[..nf].iter().any(|x| x.is_nan());
    let c_nan = vpmg.ccf[..nf].iter().any(|x| x.is_nan());
    let fcf_nonzero = vpmg.fcf[..nf].iter().filter(|x| x.abs() > 1.0e-30).count();
    let fcf_max = vpmg.fcf[..nf].iter().fold(0.0f64, |a, b| a.max(b.abs()));
    let num_atoms = vpmg.pbe.alist.number_atoms();
    let charge_total: f64 = (0..num_atoms).map(|i| vpmg.pbe.alist.get_atom(i).charge).sum();
    if debug_enabled() {
        eprintln!("[DEBUG]   fillco done: atoms={}, charge_total={:.4e}, a1cf_nan={}, fcf_nan={}, ccf_nan={}", num_atoms, charge_total, a1_nan, f_nan, c_nan);
        eprintln!("[DEBUG]   fcf stats: max={:.4e}, nonzero={}/{}, a1cf[0]={:.4e}, fcf[0]={:.4e}, ccf[0]={:.4e}", fcf_max, fcf_nonzero, nf, vpmg.a1cf[0], vpmg.fcf[0], vpmg.ccf[0]);
        let num_atoms_dbg = vpmg.pbe.alist.number_atoms();
        if num_atoms_dbg > 0 {
            let a0 = vpmg.pbe.alist.get_atom(0);
            let a1 = vpmg.pbe.alist.get_atom(1);
            eprintln!("[DEBUG]   atom[0]: pos=({:.2},{:.2},{:.2}), chg={:.4e}, rad={:.2}", a0.position[0], a0.position[1], a0.position[2], a0.charge, a0.radius);
            eprintln!("[DEBUG]   atom[1]: pos=({:.2},{:.2},{:.2}), chg={:.4e}, rad={:.2}", a1.position[0], a1.position[1], a1.position[2], a1.charge, a1.radius);
            eprintln!("[DEBUG]   grid: xmin={:.2} xmax={:.2} ymin={:.2} ymax={:.2} zmin={:.2} zmax={:.2}", vpmg.pmgp.xmin, vpmg.pmgp.xmax, vpmg.pmgp.ymin, vpmg.pmgp.ymax, vpmg.pmgp.zmin, vpmg.pmgp.zmax);
            eprintln!("[DEBUG]   zmagic={:.6e}, hx={:.4e}, hy={:.4e}, hz={:.4e}", vpmg.pbe.zmagic, vpmg.pmgp.hx, vpmg.pmgp.hy, vpmg.pmgp.hzed);
            eprintln!("[DEBUG]   charge_meth={:?}, chgm passed to fillco", vpmg.charge_meth);
        }
    }

    // Solve
    // Warm start: seed the previous frame's converged potential as the
    // initial guess (linear PBE only; the seed only touches interior
    // points, so it is a pure iteration-count optimization.  It composes
    // with the focus BC handoff, which supplies boundaries, not guesses).
    let warm = warm_start_enabled() && vpmg.pmgp.nonlin == 0;
    let warm_key = if warm { warm_key(&elec.name) } else { None };
    if let Some(key) = &warm_key {
        if seed_warm_guess(&mut vpmg, key) {
            // eprintln!("[warm-start] {} seeded from the previous frame", elec.name);
        }
    }
    let t_fillco_done = t_fillco.elapsed();
    let t_solve = std::time::Instant::now();
    vpmg.solve()?;
    let t_solve_done = t_solve.elapsed();

    // Debug: check solution
    let u_nan = vpmg.u[..nf].iter().any(|x| x.is_nan());
    if debug_enabled() {
        eprintln!("[DEBUG]   solve done: u_nan={}, u[0]={:.4e}", u_nan, vpmg.u[0]);
    }

    // Compute energy
    // For focusing: compute external energy contributions from coarse grid first
    if let Some(old) = pmg_old {
        vpmg.compute_ext_energy(old);
    }
    let t_energy = std::time::Instant::now();
    let energy = vpmg.energy(pbeparm.calc_energy as i32);
    match pbeparm.calc_energy {
        apbs_generic::pbeparm::PBEparmCalcEnergy::Total => {
            report_mg_total_energy(pbeparm, energy);
        }
        apbs_generic::pbeparm::PBEparmCalcEnergy::Comps => {
            report_mg_energy_components(pbeparm, &vpmg);
        }
        apbs_generic::pbeparm::PBEparmCalcEnergy::No => {}
    }

    // Write output
    for write_spec in &pbeparm.writes {
        write_output(&vpmg, write_spec)?;
    }

    if std::env::var_os("APBS_RUST_PROFILE").is_some() {
        eprintln!(
            "[PROFILE-ELEC] fillco {:.3}s solve {:.3}s energy {:.3}s",
            t_fillco_done.as_secs_f64(),
            t_solve_done.as_secs_f64(),
            t_energy.elapsed().as_secs_f64()
        );
    }
    // Cache the converged potential for the same calculation on the next
    // frame (vpmg is moved into the result right after this).
    if let Some(key) = &warm_key {
        store_warm_pot(&vpmg, key);
    }

    Ok(ElecResult::Mg { energy, vpmg })
}

/// Result of an APOLAR (non-polar) calculation.
/// Port of initAPOL from routines.c line 4917.
struct ApolarRunResult {
    energy: f64,
    atomsasa: Vec<f64>,
}

/// Run an APOLAR (non-polar) calculation and return both the total energy and
/// the per-atom solvent accessible surface areas.
fn run_apolar_full(
    nosh: &NOsh,
    apolar: &apbs_generic::nosh::NOshApolar,
    mem_mols: Option<&MemMols>,
) -> ApbsResult<ApolarRunResult> {
    let mut apolparm = apolar.apolparm.clone();

    // Load molecules
    let mut molecules = Vec::new();
    for mol_name in &apolar.molecules {
        molecules.push(load_molecule(
            nosh,
            mem_mols,
            mol_name,
            apbs_generic::nosh::NOshInputFormat::Pqr,
        )?);
    }

    let alist = if !molecules.is_empty() {
        molecules[0].clone()
    } else {
        return Err(ApbsError::InvalidParameter("No molecules loaded for APOLAR".to_string()));
    };

    // Determine solute bounding box
    let natoms = alist.number_atoms();
    let mut xmin = f64::MAX;
    let mut xmax = f64::MIN;
    let mut ymin = f64::MAX;
    let mut ymax = f64::MIN;
    let mut zmin = f64::MAX;
    let mut zmax = f64::MIN;

    for i in 0..natoms {
        let atom = alist.get_atom(i);
        let pos = atom.position;
        let rad = atom.radius;
        if pos[0] + rad > xmax { xmax = pos[0] + rad; }
        if pos[0] - rad < xmin { xmin = pos[0] - rad; }
        if pos[1] + rad > ymax { ymax = pos[1] + rad; }
        if pos[1] - rad < ymin { ymin = pos[1] - rad; }
        if pos[2] + rad > zmax { zmax = pos[2] + rad; }
        if pos[2] - rad < zmin { zmin = pos[2] - rad; }
    }

    let solute_xlen = xmax - xmin;
    let solute_ylen = ymax - ymin;
    let solute_zlen = zmax - zmin;

    // Set up hash table for cell list
    let srad = apolparm.srad;
    let srad_pad = srad + 2.0 * apolparm.dpos;

    // Create cell list and accessibility object
    let nhash = [
        (solute_xlen / 0.5).max(3.0).min(apbs_generic::vhal::MAX_HASH_DIM as f64) as usize,
        (solute_ylen / 0.5).max(3.0).min(apbs_generic::vhal::MAX_HASH_DIM as f64) as usize,
        (solute_zlen / 0.5).max(3.0).min(apbs_generic::vhal::MAX_HASH_DIM as f64) as usize,
    ];
    let clist = Arc::new(apbs_generic::vclist::Vclist::new_auto(
        &alist, srad_pad, nhash,
    )?);

    let numatoms = alist.number_atoms();
    let mut atomsasa = vec![0.0; numatoms];

    // Calculate energies if requested
    if apolparm.calc_energy != apbs_generic::apolparm::APOLparmCalcEnergy::No {
        // Per-atom SASA (needs &mut self for surface building)
        if apolparm.gamma.abs() > apbs_generic::vhal::VSMALL {
            // Use a mutable block for surface-building operations
            {
                let mut acc_mut = apbs_generic::vacc::Vacc::new(&alist, &clist, apolparm.sdens);
                apolparm.sasa = acc_mut.sasa(srad);
                for i in 0..numatoms {
                    atomsasa[i] = acc_mut.atom_sasa(i, srad);
                }
            }
        } else {
            apolparm.sasa = 0.0;
        }

        energy_apol(&apolparm, apolparm.sasa, &atomsasa);
    }

    let energy = apolparm.gamma * apolparm.sasa;

    Ok(ApolarRunResult {
        energy,
        atomsasa,
    })
}

/// Report/print apolar energy components.
/// Port of energyAPOL from routines.c line 5149.
fn energy_apol(
    apolparm: &apbs_generic::apolparm::APOLparm,
    sasa: f64,
    atomsasa: &[f64],
) {
    if debug_enabled() {
        eprintln!("\nSolvent Accessible Surface Area (SASA) for each atom:");
        for (i, &sa) in atomsasa.iter().enumerate() {
            eprintln!("  SASA for atom {}: {:1.12E}", i, sa);
        }
    }
    println!("Total solvent accessible surface area: {} A^2", sasa);

    match apolparm.calc_energy {
        apbs_generic::apolparm::APOLparmCalcEnergy::No => {},
        apbs_generic::apolparm::APOLparmCalcEnergy::Comps => {
            println!("Per-atom surface energies:");
            for (i, &sa) in atomsasa.iter().enumerate() {
                let surface_energy = apolparm.gamma * sa;
                println!(
                    "    Atom {}: {:1.12E} kJ/mol",
                    i,
                    surface_energy
                );
            }
            println!("Total surface energy = {:1.12E} kJ/mol", apolparm.gamma * sasa);
        },
        apbs_generic::apolparm::APOLparmCalcEnergy::Total => {
            println!("Total surface area: {} A^2", sasa);
            println!("Total surface energy = {:1.12E} kJ/mol", apolparm.gamma * sasa);
        },
    }
}

/// Write output to file
fn write_output(
    vpmg: &apbs_mg::vpmg::Vpmg,
    write_spec: &apbs_generic::pbeparm::WriteSpec,
) -> ApbsResult<()> {
    use apbs_generic::vhal::{VdataType, VdataFormat};

    match write_spec.writetype {
        VdataType::Pot
        | VdataType::AtomPot
        | VdataType::Charge
        | VdataType::Smol
        | VdataType::Sspl
        | VdataType::Vdw
        | VdataType::Ivdw
        | VdataType::Lap
        | VdataType::Edens
        | VdataType::Ndens
        | VdataType::Qdens
        | VdataType::DielX
        | VdataType::DielY
        | VdataType::DielZ
        | VdataType::Kappa => {
            let (origin_dx, origin_dy, origin_dz) = match write_spec.writetype {
                VdataType::DielX => (0.5 * vpmg.pmgp.hx, 0.0, 0.0),
                VdataType::DielY => (0.0, 0.5 * vpmg.pmgp.hy, 0.0),
                VdataType::DielZ => (0.0, 0.0, 0.5 * vpmg.pmgp.hzed),
                _ => (0.0, 0.0, 0.0),
            };
            let mut grid = apbs_mg::vgrid::Vgrid::new(
                vpmg.pmgp.nx as usize,
                vpmg.pmgp.ny as usize,
                vpmg.pmgp.nz as usize,
                vpmg.pmgp.hx,
                vpmg.pmgp.hy,
                vpmg.pmgp.hzed,
                vpmg.pmgp.xmin + origin_dx,
                vpmg.pmgp.ymin + origin_dy,
                vpmg.pmgp.zmin + origin_dz,
            );
            vpmg.fill_array(&mut grid.data, write_spec.writetype)?;
            let quantity = match write_spec.writetype {
                VdataType::Charge => "CHARGE DISTRIBUTION (e)",
                VdataType::Pot => "POTENTIAL (kT/e)",
                VdataType::AtomPot => "ATOM POTENTIALS",
                VdataType::Smol => "SOLVENT ACCESSIBILITY -- MOLECULAR",
                VdataType::Sspl => "SOLVENT ACCESSIBILITY -- SPLINE",
                VdataType::Vdw => "SOLVENT ACCESSIBILITY -- VAN DER WAALS",
                VdataType::Ivdw => "ION ACCESSIBILITY -- SPLINE",
                VdataType::Lap => "POTENTIAL LAPLACIAN (kT/e/A^2)",
                VdataType::Edens => "ENERGY DENSITY (kT/e/A)^2",
                VdataType::Ndens => "ION NUMBER DENSITY (M)",
                VdataType::Qdens => "ION CHARGE DENSITY (e_c * M)",
                VdataType::DielX => "X-SHIFTED DIELECTRIC MAP",
                VdataType::DielY => "Y-SHIFTED DIELECTRIC MAP",
                VdataType::DielZ => "Z-SHIFTED DIELECTRIC MAP",
                VdataType::Kappa => "KAPPA MAP",
            };

            match write_spec.writefmt {
                VdataFormat::DX => {
                    grid.write_dx(&format!("{}.dx", write_spec.stem), quantity)?;
                }
                VdataFormat::GZ => {
                    grid.write_gz(&format!("{}.dx.gz", write_spec.stem), quantity)?;
                }
                VdataFormat::DXBin => {
                    grid.write_dxbin(&format!("{}.dxbin", write_spec.stem), quantity)?;
                }
                VdataFormat::UHBD => {
                    grid.write_uhbd(&format!("{}.grd", write_spec.stem), quantity)?;
                }
                VdataFormat::Flat => {
                    let count = if write_spec.writetype == VdataType::AtomPot {
                        vpmg.pbe.alist.number_atoms()
                    } else {
                        grid.data.len()
                    };
                    grid.write_flat_values(&format!("{}.txt", write_spec.stem), quantity, count)?;
                }
                VdataFormat::AVS => {
                    return Err(ApbsError::UnsupportedFormat(
                        "AVS output is not supported for uniform MG meshes, matching C APBS behavior".to_string(),
                    ));
                }
                VdataFormat::MCSF => {
                    return Err(ApbsError::UnsupportedFormat(
                        "MCSF output is not supported for uniform MG meshes, matching C APBS behavior".to_string(),
                    ));
                }
            }
        }
    }

    Ok(())
}

/// Result of one ELEC or APOLAR calculation executed in-process.
#[derive(Debug, Clone)]
pub(crate) struct SolverCalcResult {
    pub name: String,
    pub kind: SolverCalcKind,
    /// Per-atom values. For ELEC they are kJ/mol energies; for APOLAR they are
    /// per-atom solvent accessible surface areas in A^2.
    pub per_atom: Vec<f64>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum SolverCalcKind {
    Elec,
    Apolar,
}

#[derive(Debug, Default)]
pub(crate) struct SolverRun {
    pub calcs: Vec<SolverCalcResult>,
    /// Captured APBS-style log of the run (useful for debug output).
    pub log: String,
}

/// mg-auto focusing levels are named `<calc>_<level>` (e.g. `rec_SOL_0`),
/// while the finest level keeps the plain `<calc>` name from the input file.
fn is_focus_level_name(name: &str) -> bool {
    name.rsplit_once('_').map_or(false, |(_, suffix)| {
        !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit())
    })
}

/// Solve an APBS input file in-process (no sub-process) and return per-atom
/// energies for the finest focusing level of every ELEC/APOLAR calculation.
///
/// All normal APBS progress output is captured (and returned as `log`) so the
/// caller can decide whether to surface it, e.g. in debug mode.
#[cfg(test)]
pub(crate) fn run_apbs_in_process(input_file: &str) -> ApbsResult<SolverRun> {
    let content = std::fs::read_to_string(input_file)
        .map_err(|e| ApbsError::Io(format!("{}: {}", input_file, e)))?;
    run_apbs_in_process_text(&content, &MemMols::new())
}

/// Solve an APBS input given as text, with every molecule supplied in memory
/// (nothing is read from the PQR files named in the READ section).
pub(crate) fn run_apbs_in_process_text(input_text: &str, mem_mols: &MemMols) -> ApbsResult<SolverRun> {
    let mut nosh = NOsh::new();
    nosh.read_str(input_text)?;

    // Route every println! in this module into the capture buffer.
    STDOUT_CAPTURE.with(|capture| {
        *capture.borrow_mut() = Some(Vec::new());
    });

    let mut run = SolverRun::default();
    // Previous Vpmg for focus BC handoff between focusing levels.
    let mut prev_vpmg: Option<apbs_mg::vpmg::Vpmg> = None;

    let profile = std::env::var_os("APBS_RUST_PROFILE").is_some();
    let mut profile_times: Vec<(String, f64)> = Vec::new();
    for calc in &nosh.calcs {
        let t_calc = std::time::Instant::now();
        match calc {
            NOshCalc::Elec(elecalc) => {
                println!("Running ELEC calc: {}", elecalc.name);
                let is_focus = elecalc.pbeparm.bcfl == apbs_generic::vhal::Vbcfl::Focus;
                let focus_ref = if is_focus {
                    prev_vpmg.as_mut()
                } else {
                    None
                };
                match run_elec(&nosh, elecalc, focus_ref, Some(mem_mols)) {
                    Ok(ElecResult::Mg { energy, vpmg }) => {
                        println!("Finished ELEC calc: {} ({:.6e} kT)", elecalc.name, energy);
                        if !is_focus_level_name(&elecalc.name)
                            || std::env::var_os("APBS_DUMP_FOCUS_LEVELS").is_some()
                        {
                            run.calcs.push(SolverCalcResult {
                                name: elecalc.name.clone(),
                                kind: SolverCalcKind::Elec,
                                per_atom: per_atom_elec_energies(elecalc, &vpmg),
                            });
                        }
                        prev_vpmg = Some(vpmg);
                    }
                    Err(e) => {
                        let msg = format!("ELEC calc '{}' failed: {}", elecalc.name, e);
                        eprintln!("{}", msg);
                        STDOUT_CAPTURE.with(|capture| {
                            *capture.borrow_mut() = None;
                        });
                        return Err(ApbsError::InvalidParameter(msg));
                    }
                }
            }
            NOshCalc::Apolar(apolarcalc) => {
                println!("Running APOLAR calc: {}", apolarcalc.name);
                match run_apolar_full(&nosh, apolarcalc, Some(mem_mols)) {
                    Ok(result) => {
                        println!(
                            "Finished APOLAR calc: {} ({:.6e} kJ/mol)",
                            apolarcalc.name, result.energy
                        );
                        run.calcs.push(SolverCalcResult {
                            name: apolarcalc.name.clone(),
                            kind: SolverCalcKind::Apolar,
                            per_atom: result.atomsasa,
                        });
                        profile_times.push((format!("apolar {}", apolarcalc.name), t_calc.elapsed().as_secs_f64()));
                    }
                    Err(e) => {
                        let msg = format!("APOLAR calc '{}' failed: {}", apolarcalc.name, e);
                        eprintln!("{}", msg);
                        STDOUT_CAPTURE.with(|capture| {
                            *capture.borrow_mut() = None;
                        });
                        return Err(ApbsError::InvalidParameter(msg));
                    }
                }
            }
            NOshCalc::Print(_) => {}
        }
    }

    run.log = STDOUT_CAPTURE.with(|capture| {
        capture
            .borrow_mut()
            .take()
            .unwrap_or_default()
            .join("\n")
    });
    if profile {
        // stderr: the profile lines must not land in the captured run log.
        for (name, secs) in &profile_times {
            eprintln!("[PROFILE] {name}: {secs:.3}s");
        }
    }
    Ok(run)
}

fn per_atom_elec_energies(
    elec: &apbs_generic::nosh::NOshElec,
    vpmg: &apbs_mg::vpmg::Vpmg,
) -> Vec<f64> {
    let conv = kt_to_kjmol(elec.pbeparm.temp);
    let num_atoms = vpmg.pbe.alist.number_atoms();
    (0..num_atoms)
        .map(|i| 0.5 * vpmg.qf_atom_energy(i) * conv)
        .collect()
}


#[cfg(test)]
mod tests {
    use super::*;

    /// Manual comparison harness against a reference APBS binary.
    ///
    /// Set APBS_COMPARE_DIR to a folder holding an APBS input file (e.g.
    /// produced by prepare_apbs) and run:
    ///   cargo test --release compare_reference_binary -- --nocapture
    /// Per-atom energies of every ELEC calc are written to
    /// <dir>/rust_atoms.txt in the same "Atom %d: %1.12E kJ/mol" format
    /// printed by the reference binary, for direct diffing.
    #[test]
    fn compare_reference_binary() {
        let dir = match std::env::var("APBS_COMPARE_DIR") {
            Ok(dir) if !dir.is_empty() => dir,
            _ => return, // not requested; skip
        };
        let entries = std::fs::read_dir(&dir).expect("APBS_COMPARE_DIR not readable");
        let input = entries
            .filter_map(|e| e.ok())
            .map(|e| e.path())
            .find(|p| p.extension().map_or(false, |ext| ext == "in"))
            .expect("No .in file in APBS_COMPARE_DIR");

        let run = run_apbs_in_process(input.to_str().unwrap()).expect("in-process run failed");

        let mut out = String::new();
        for calc in &run.calcs {
            if calc.kind == SolverCalcKind::Elec {
                for (i, &e) in calc.per_atom.iter().enumerate() {
                    out.push_str(&format!("      Atom {}:  {:1.12E} kJ/mol\n", i, e));
                }
                out.push_str(&format!("CALC {} ({} atoms)\n", calc.name, calc.per_atom.len()));
            }
        }
        let out_path = std::path::Path::new(&dir).join("rust_atoms.txt");
        std::fs::write(&out_path, out).expect("write rust_atoms.txt");
        println!("wrote {}", out_path.display());
    }

    #[test]
    fn warm_key_strips_the_frame_time_token() {
        assert_eq!(
            warm_key("Sys_0ns_com_SOL").as_deref(),
            Some("Sys_com_SOL")
        );
        assert_eq!(
            warm_key("Haibara_Ai_12.5ns_lig_VAC").as_deref(),
            Some("Haibara_Ai_lig_VAC")
        );
        // mg-auto coarse focusing level: same calc, tagged so coarse and
        // fine potentials never cross-seed.
        assert_eq!(
            warm_key("Sys_0ns_com_SOL_0").as_deref(),
            Some("Sys_com_SOL@0")
        );
        // APOLAR calcs have no PB solve to seed.
        assert_eq!(warm_key("Sys_0ns_com_SAS"), None);
        // Missing the frame-time token: not a per-frame calc name.
        assert_eq!(warm_key("Sys_com_SOL"), None);
        assert_eq!(warm_key("unrelated_name"), None);
    }

    #[test]
    fn warm_trilinear_seed_reproduces_multilinear_fields_exactly() {
        // Source grid 5^3 spanning [0,4]^3, destination grid 7^3 spanning
        // [0,6]^3 (shifted and coarser).  A multilinear field is reproduced
        // exactly by trilinear interpolation, and constant fields are
        // preserved as well.
        let s = WarmGeom {
            nx: 5, ny: 5, nz: 5,
            xmin: 0.0, ymin: 0.0, zmin: 0.0,
            hx: 1.0, hy: 1.0, hzed: 1.0,
        };
        let d = WarmGeom {
            nx: 7, ny: 7, nz: 7,
            xmin: 0.0, ymin: 0.0, zmin: 0.0,
            hx: 1.0, hy: 1.0, hzed: 1.0,
        };
        let field = |x: f64, y: f64, z: f64| 2.0 * x + 3.0 * y - 0.5 * z + 7.0;
        let src: Vec<f64> = (0..s.nz)
            .flat_map(|k| (0..s.ny).flat_map(move |j| (0..s.nx).map(move |i| field(
                s.xmin + i as f64 * s.hx,
                s.ymin + j as f64 * s.hy,
                s.zmin + k as f64 * s.hzed,
            ))))
            .collect();

        let mut dst = vec![0.0f64; d.nx * d.ny * d.nz];
        warm_trilinear_seed(&mut dst, d, &src, s);
        for k in 1..d.nz - 1 {
            for j in 1..d.ny - 1 {
                for i in 1..d.nx - 1 {
                    let (x, y, z) = (
                        d.xmin + i as f64 * d.hx,
                        d.ymin + j as f64 * d.hy,
                        d.zmin + k as f64 * d.hzed,
                    );
                    let got = dst[ijk(i, j, k, d.nx, d.ny)];
                    let in_source = x <= s.xmin + (s.nx - 1) as f64 * s.hx
                        && y <= s.ymin + (s.ny - 1) as f64 * s.hy
                        && z <= s.zmin + (s.nz - 1) as f64 * s.hzed;
                    if !in_source {
                        assert_eq!(got, 0.0, "outside ({i},{j},{k})");
                        continue;
                    }
                    let want = field(x, y, z);
                    assert!(
                        (got - want).abs() < 1e-12,
                        "({i},{j},{k}): got {got}, want {want}"
                    );
                }
            }
        }

        // Destination padding must stay zero (homogeneous-Dirichlet seed).
        for k in 0..d.nz {
            for j in 0..d.ny {
                for i in 0..d.nx {
                    let on_face =
                        i == 0 || j == 0 || k == 0 || i == d.nx - 1 || j == d.ny - 1 || k == d.nz - 1;
                    if on_face {
                        assert_eq!(dst[ijk(i, j, k, d.nx, d.ny)], 0.0, "padding ({i},{j},{k})");
                    }
                }
            }
        }
    }

    #[test]
    fn warm_trilinear_seed_zeroes_points_outside_the_source_grid() {
        // Destination extends past the source in +x; interior destination
        // points beyond the source domain must stay at the pre-seed value.
        let s = WarmGeom {
            nx: 5, ny: 5, nz: 5,
            xmin: 0.0, ymin: 0.0, zmin: 0.0,
            hx: 1.0, hy: 1.0, hzed: 1.0,
        };
        let d = WarmGeom {
            nx: 9, ny: 5, nz: 5,
            xmin: 0.0, ymin: 0.0, zmin: 0.0,
            hx: 1.0, hy: 1.0, hzed: 1.0,
        };
        let src = vec![1.0f64; s.nx * s.ny * s.nz];
        let mut dst = vec![0.0f64; d.nx * d.ny * d.nz];
        warm_trilinear_seed(&mut dst, d, &src, s);
        for k in 1..d.nz - 1 {
            for j in 1..d.ny - 1 {
                for i in 1..d.nx - 1 {
                    let got = dst[ijk(i, j, k, d.nx, d.ny)];
                    if i <= s.nx - 1 {
                        assert_eq!(got, 1.0, "inside ({i},{j},{k})");
                    } else {
                        assert_eq!(got, 0.0, "outside ({i},{j},{k})");
                    }
                }
            }
        }
    }

    /// The shared-grid warm start copies the previous frame's potential
    /// element-for-element onto the interior and leaves the Dirichlet
    /// padding untouched.
    #[test]
    fn warm_copy_seed_transfers_the_interior_verbatim_and_keeps_padding() {
        let d = WarmGeom {
            nx: 5, ny: 4, nz: 4,
            xmin: 0.0, ymin: 0.0, zmin: 0.0,
            hx: 0.5, hy: 0.5, hzed: 0.5,
        };
        assert!(d.same_grid_as(&d), "identical geometry must compare equal");
        let src: Vec<f64> = (0..d.nx * d.ny * d.nz).map(|v| v as f64 + 0.5).collect();
        let mut dst = vec![-1.0f64; d.nx * d.ny * d.nz];
        warm_copy_seed(&mut dst, d, &src);
        for k in 0..d.nz {
            for j in 0..d.ny {
                for i in 0..d.nx {
                    let idx = ijk(i, j, k, d.nx, d.ny);
                    let on_face =
                        i == 0 || j == 0 || k == 0 || i == d.nx - 1 || j == d.ny - 1 || k == d.nz - 1;
                    if on_face {
                        assert_eq!(dst[idx], -1.0, "padding ({i},{j},{k}) must stay untouched");
                    } else {
                        assert_eq!(dst[idx], src[idx], "interior ({i},{j},{k}) must match verbatim");
                    }
                }
            }
        }
    }
}
