use std::collections::BTreeSet;
use std::fs::File;
use std::io::Write;
use std::sync::Arc;
use std::path::Path;
use ndarray::{Array1, ArrayView2};
use apbs_generic::valist::Valist;
use crate::apbs_runner::MemMols;
use crate::parameters::*;
use crate::atom_property::AtomProperties;
use crate::settings::Settings;

pub fn prepare_pqr(cur_frm: usize, times: &Vec<f64>,
                   temp_dir: &Path, sys_name: &str, coord: &ArrayView2<f64>,
                   ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                   aps: &AtomProperties) {
    let f_name = format!("{}_{}ns", sys_name, times[cur_frm]);
    let mut pqr_com = if ndx_lig.is_some() {
        Some(File::create(&temp_dir.join(format!("{}_com.pqr", f_name))).expect("Error: Failed to write pqr file"))
    } else {
        None
    };
    let mut pqr_lig = if ndx_lig.is_some() {
        Some(File::create(&temp_dir.join(format!("{}_lig.pqr", f_name))).expect("Error: Failed to write pqr file"))
    } else {
        None
    };
    let mut pqr_rec = File::create(&temp_dir.join(format!("{}_rec.pqr", f_name))).expect("Error: Failed to write pqr file");
    
    // loop atoms and write pqr information (from pqr)
    for at_id in 0..aps.atom_props.len() {
        let index = aps.atom_props[at_id].id;
        let at_name = &aps.atom_props[at_id].name;
        let resname = &aps.atom_props[at_id].resname;
        let resnum = aps.atom_props[at_id].resid;
        let x = coord[[at_id, 0]];
        let y = coord[[at_id, 1]];
        let z = coord[[at_id, 2]];
        let q = aps.atom_props[at_id].charge;
        let r = aps.atom_props[at_id].radius;
        let atom_line = format!("ATOM  {:5} {:-4} {:3} X {:3}    {:8.3} {:8.3} {:8.3} {:12.6} {:12.6}\n",
                                index, at_name, resname, resnum, x, y, z, q, r);

        // write qrv files
        // if has ligand
        if let Some(pqr_com) = &mut pqr_com {
            pqr_com.write_all(atom_line.as_bytes()).unwrap();
        }
        if let Some(pqr_lig) = &mut pqr_lig {
            if let Some(ndx_lig) = ndx_lig {
                if ndx_lig.contains(&at_id) {
                    pqr_lig.write_all(atom_line.as_bytes()).unwrap();
                }
            }
        }
        if ndx_rec.contains(&at_id) {
            pqr_rec.write_all(atom_line.as_bytes()).unwrap();
        }
    }
}

/// Builds the APBS input text for one frame in memory.
///
/// The returned text references molecules as `mol 1` (complex), `mol 2`
/// (receptor) and `mol 3` (ligand), matching [`build_molecules`].
pub fn build_apbs_input_text(ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>, coord: &ArrayView2<f64>,
                  atom_radius: &Array1<f64>, pbe_set: &PBESet, pba_set: &PBASet,
                  f_name: &str, settings: &Settings, fixed_boxes: Option<&MeshBoxes>) -> String {
    let mut input_apbs = String::from("read\n");
    if ndx_lig.is_some() {
        input_apbs.push_str(&format!("  mol pqr {}_com.pqr\n", f_name));
        input_apbs.push_str(&format!("  mol pqr {}_rec.pqr\n", f_name));
        input_apbs.push_str(&format!("  mol pqr {}_lig.pqr\n", f_name));
    } else {
        input_apbs.push_str(&format!("  mol pqr {}_rec.pqr\n", f_name));
    }
    input_apbs.push_str("end\n\n");

    let (rec_box, lig_box, com_box) = match fixed_boxes {
        // A shared grid over every PB frame: identical dime/cglen/fglen on
        // every frame, so the previous frame's converged potentials seed the
        // next frame's multigrid as exact initial guesses (no interpolation).
        Some(boxes) => boxes.clone(),
        None => gen_mesh_edges(ndx_rec, ndx_lig, coord, atom_radius),
    };

    let mut pbe_set_vacuum = PBESet::from(pbe_set);
    pbe_set_vacuum.sdie = 1.0;

    let mut pba_set_modify = PBASet::from(pba_set);
    pba_set_modify.gamma = 1.0;
    pba_set_modify.bconc = 0.0;

    if let Some(com_box) = com_box {
        input_apbs.push_str(&prepare_apbs_content(format!("{}_com", f_name).as_str(), 1,
            com_box, settings, pbe_set, &pbe_set_vacuum, &pba_set_modify));
        input_apbs.push_str(&prepare_apbs_content(format!("{}_rec", f_name).as_str(), 2,
            rec_box, settings, pbe_set, &pbe_set_vacuum, &pba_set_modify));
        input_apbs.push_str(&prepare_apbs_content(format!("{}_lig", f_name).as_str(), 3,
            lig_box.unwrap(), settings, pbe_set, &pbe_set_vacuum, &pba_set_modify));
    } else {
        input_apbs.push_str(&prepare_apbs_content(format!("{}_rec", f_name).as_str(), 1,
            rec_box, settings, pbe_set, &pbe_set_vacuum, &pba_set_modify));
    }
    input_apbs
}

/// Builds the complex/receptor/ligand molecule lists that the APBS input
/// references as `mol 1/2/3`, straight from the in-memory coordinates.
///
/// Coordinates are in Angstrom, exactly what a PQR file would have carried,
/// so the solver sees identical input without the disk round-trip.
pub fn build_molecules(aps: &AtomProperties, coord: &ArrayView2<f64>,
                       ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>) -> MemMols {
    fn valist_from(aps: &AtomProperties, coord: &ArrayView2<f64>,
                   indices: impl Iterator<Item = usize>) -> Valist {
        let mut alist = Valist::new();
        for (i, at_id) in indices.enumerate() {
            let ap = &aps.atom_props[at_id];
            let mut atom = apbs_generic::vatom::Vatom::new();
            atom.set_position([coord[[at_id, 0]], coord[[at_id, 1]], coord[[at_id, 2]]]);
            atom.set_charge(ap.charge);
            atom.set_radius(ap.radius);
            atom.set_atom_name(&ap.name);
            atom.set_res_name(&ap.resname);
            atom.set_atom_id(i as i32);
            alist.atoms.push(atom);
        }
        alist.get_statistics();
        alist
    }

    let mut mols = MemMols::new();
    match ndx_lig {
        Some(ndx_lig) => {
            mols.insert("1".to_string(), Arc::new(valist_from(aps, coord, 0..aps.atom_props.len())));
            mols.insert("2".to_string(), Arc::new(valist_from(aps, coord, ndx_rec.iter().copied())));
            mols.insert("3".to_string(), Arc::new(valist_from(aps, coord, ndx_lig.iter().copied())));
        }
        None => {
            mols.insert("1".to_string(), Arc::new(valist_from(aps, coord, ndx_rec.iter().copied())));
        }
    }
    mols
}

fn get_bounds(ndx: &BTreeSet<usize>, coord: &ArrayView2<f64>, atom_radius: &Array1<f64>) -> [f64; 6] {
    let mut min_x = f64::INFINITY;
    let mut min_y = f64::INFINITY;
    let mut min_z = f64::INFINITY;
    let mut max_x = f64::NEG_INFINITY;
    let mut max_y = f64::NEG_INFINITY;
    let mut max_z = f64::NEG_INFINITY;
    
    for &p in ndx {
        let x = coord[[p, 0]];
        let y = coord[[p, 1]];
        let z = coord[[p, 2]];
        let r = atom_radius[p];
        
        // 左边界
        min_x = min_x.min(x - r);
        min_y = min_y.min(y - r);
        min_z = min_z.min(z - r);
        
        // 右边界
        max_x = max_x.max(x + r);
        max_y = max_y.max(y + r);
        max_z = max_z.max(z + r);
    }
    
    [min_x, min_y, min_z, max_x, max_y, max_z]
}

pub fn gen_mesh_edges(
    ndx_rec: &BTreeSet<usize>,
    ndx_lig: &Option<BTreeSet<usize>>,
    coord: &ArrayView2<f64>,
    atom_radius: &Array1<f64>
) -> ([f64; 6], Option<[f64; 6]>, Option<[f64; 6]>) {
    
    // 一次遍历计算受体的边界
    let rec_box = get_bounds(ndx_rec, coord, atom_radius);
    
    let (lig_box, com_box) = if let Some(ndx_lig) = ndx_lig {
        // 一次遍历计算配体的边界
        let lig_box = get_bounds(ndx_lig, coord, atom_radius);
        
        // 计算组合边界
        let com_box = [
            rec_box[0].min(lig_box[0]),  // min_x
            rec_box[1].min(lig_box[1]),  // min_y
            rec_box[2].min(lig_box[2]),  // min_z
            rec_box[3].max(lig_box[3]),  // max_x
            rec_box[4].max(lig_box[4]),  // max_y
            rec_box[5].max(lig_box[5]),  // max_z
        ];
        
        (Some(lig_box), Some(com_box))
    } else {
        (None, None)
    };
    
    (rec_box, lig_box, com_box)
}

/// The per-molecule-group grid bounds of one frame, as returned by
/// [`gen_mesh_edges`]: (receptor box, ligand box, complex box).
pub type MeshBoxes = ([f64; 6], Option<[f64; 6]>, Option<[f64; 6]>);

/// Elementwise union of per-frame mesh bounds, giving the smallest box that
/// covers the molecule group in every frame.  Solving every PB frame on this
/// shared box keeps dime/cglen/fglen (and therefore the whole multigrid
/// geometry) identical across frames, so each frame's converged coarse- and
/// fine-grid potentials seed the next frame's solve as exact initial guesses
/// instead of interpolated approximations.
pub fn union_mesh_edges(boxes: &[MeshBoxes]) -> MeshBoxes {
    assert!(!boxes.is_empty(), "no frames to union the mesh bounds over");
    let union_pair = |a: [f64; 6], b: [f64; 6]| -> [f64; 6] {
        [
            a[0].min(b[0]), a[1].min(b[1]), a[2].min(b[2]),
            a[3].max(b[3]), a[4].max(b[4]), a[5].max(b[5]),
        ]
    };
    let mut out = boxes[0].clone();
    for (rec, lig, com) in &boxes[1..] {
        out.0 = union_pair(out.0, *rec);
        out.1 = match (out.1, lig) {
            (Some(a), Some(b)) => Some(union_pair(a, *b)),
            _ => None,
        };
        out.2 = match (out.2, com) {
            (Some(a), Some(b)) => Some(union_pair(a, *b)),
            _ => None,
        };
    }
    out
}

pub fn prepare_apbs_content(file: &str, mol_index: i32, box_: [f64;6],
                settings: &Settings, pbe_set: &PBESet, pbe_set0: &PBESet, pba_set: &PBASet) -> String {
    // `=1` forces zero Dirichlet boundaries; `=mdh` keeps the user boundary
    // condition (isolates the coarse-solve removal from the BC change).
    let single_grid_env = std::env::var("S_MMPBSA_PB_SINGLE_GRID").ok();
    let single_zero_bc = single_grid_env.as_deref()
        .map(|v| matches!(v, "1" | "true" | "TRUE" | "yes"))
        .unwrap_or(false);
    prepare_apbs_content_mode(file, mol_index, box_, settings, pbe_set, pbe_set0,
        pba_set, single_grid_env.is_some(), single_zero_bc)
}

/// The generator proper, with the experimental single-grid mode explicit so
/// tests can exercise both branches without touching process env vars.
pub fn prepare_apbs_content_mode(file: &str, mol_index: i32, box_: [f64;6],
                settings: &Settings, pbe_set: &PBESet, pbe_set0: &PBESet, pba_set: &PBASet,
                single_grid: bool, single_zero_bc: bool) -> String {
    let cfac = settings.cfac;
    let fadd = settings.fadd;
    let df = settings.df;

    let [min_x, min_y, min_z, max_x, max_y, max_z] = box_;

    let x_len = (max_x - min_x).max(0.1);
    let x_center = (max_x + min_x) / 2.0;
    let y_len = (max_y - min_y).max(0.1);
    let y_center = (max_y + min_y) / 2.0;
    let z_len = (max_z - min_z).max(0.1);
    let z_center = (max_z + min_z) / 2.0;

    let c_x = x_len * cfac as f64;
    let c_y = y_len * cfac as f64;
    let c_z = z_len * cfac as f64;
    let f_x = (x_len + fadd).min(c_x);
    let f_y = (y_len + fadd).min(c_y);
    let f_z = (z_len + fadd).min(c_z);

    let n_x = ((((f_x / df).round() - 1.0) / 32.0).round() * 32.0 + 1.0).max(33.0) as i32;
    let n_y = ((((f_y / df).round() - 1.0) / 32.0).round() * 32.0 + 1.0).max(33.0) as i32;
    let n_z = ((((f_z / df).round() - 1.0) / 32.0).round() * 32.0 + 1.0).max(33.0) as i32;

    // Experimental single-grid mode (S_MMPBSA_PB_SINGLE_GRID=1): skip the
    // coarse focusing solve entirely and solve one fine grid on the coarse
    // bounds with the boundary potential fixed at zero.  Emits mg-manual
    // ELEC blocks sized cglen/df instead of the mg-auto coarse+fine pair,
    // so every problem costs one solve instead of two and no DH/coarse
    // boundary pass runs.  Off by default; the standard scheme is untouched.
    let (_mg_set, xyz_set, pbe_set, pbe_set0) = if single_grid {
        let n_cx = ((((c_x / df).round() - 1.0) / 32.0).round() * 32.0 + 1.0).max(33.0) as i32;
        let n_cy = ((((c_y / df).round() - 1.0) / 32.0).round() * 32.0 + 1.0).max(33.0) as i32;
        let n_cz = ((((c_z / df).round() - 1.0) / 32.0).round() * 32.0 + 1.0).max(33.0) as i32;
        let xyz = format!("  mg-manual\n  mol    {mol_index:7}\
            \n  dime   {n_cx:7}  {n_cy:7}  {n_cz:7}\
            \n  glen   {c_x:7.3}  {c_y:7.3}  {c_z:7.3}\
            \n  gcent  {x_center:7.3}  {y_center:7.3}  {z_center:7.3}\n");
        let mut pbe = pbe_set.clone();
        if single_zero_bc {
            pbe.bcfl = Bcfl::Zero;
        }
        let mut pbe0 = pbe_set0.clone();
        if single_zero_bc {
            pbe0.bcfl = Bcfl::Zero;
        }
        ("mg-manual", xyz, pbe, pbe0)
    } else {
        let mg_set = "mg-auto";
        let xyz = format!("  {mg_set}\n  mol    {mol_index:7}\
            \n  dime   {n_x:7}  {n_y:7}  {n_z:7}\
            \n  cglen  {c_x:7.3}  {c_y:7.3}  {c_z:7.3}\
            \n  fglen  {f_x:7.3}  {f_y:7.3}  {f_z:7.3}\
            \n  fgcent {x_center:7.3}  {y_center:7.3}  {z_center:7.3}\
            \n  cgcent {x_center:7.3}  {y_center:7.3}  {z_center:7.3}\n");
        (mg_set, xyz, pbe_set.clone(), pbe_set0.clone())
    };

    return format!("\nELEC name {}_SOL\n\
    {}\n\
    {}\n\
    end\n\n\
    ELEC name {}_VAC\n\
    {}\n\
    {}\n\
    end\n\n\
    APOLAR name {}_SAS\n  \
    mol    {:7}\n{}\n\
    end\n\n\
    print elecEnergy {}_SOL - {}_VAC end\n\
    print apolEnergy {}_SAS end\n\n", file, xyz_set, pbe_set.to_string(), file,
                   xyz_set, pbe_set0.to_string(), file, mol_index,
                   pba_set.to_string(), file, file, file);
}
#[cfg(test)]
mod tests {
    use super::*;
    use crate::apbs_runner::run_apbs_in_process_text;
    use ndarray::Array2;

    fn tiny_aps(charges: [f64; 3]) -> AtomProperties {
        let names = ["CA", "CB", "OW"];
        let resnames = ["ALA", "ALA", "SOL"];
        AtomProperties {
            c6: Array2::zeros((0, 0)),
            c12: Array2::zeros((0, 0)),
            at_map: std::collections::HashMap::new(),
            radius_type: "mBondi".to_string(),
            atom_props: names
                .iter()
                .enumerate()
                .map(|(i, &name)| crate::atom_property::AtomProperty {
                    charge: charges[i],
                    radius: 1.4,
                    type_id: 0,
                    id: i,
                    name: name.to_string(),
                    at_type: "C".to_string(),
                    resname: resnames[i].to_string(),
                    resid: i,
                })
                .collect(),
            exclusions: Vec::new(),
            pairs14: Vec::new(),
            fudge_qq: 1.0,
        }
    }

    /// The union of per-frame mesh bounds must cover every frame, and a
    /// shared-box input text must be identical across frames (that identity
    /// is what lets the previous frame's potentials seed the next one as
    /// exact initial guesses).
    #[test]
    fn union_mesh_bounds_cover_all_frames_and_share_the_grid() {
        let aps = tiny_aps([0.4, -0.2, -0.2]);
        let radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
        let ndx_rec: BTreeSet<usize> = [0usize, 1].into_iter().collect();
        let ndx_lig: Option<BTreeSet<usize>> = Some([2usize].into_iter().collect());
        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();

        // Two frames whose molecules drift in opposite directions.
        let frames = [
            Array2::from_shape_vec((3, 3), vec![0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 9.0, 0.0, 0.0]).unwrap(),
            Array2::from_shape_vec((3, 3), vec![1.0, 0.5, -1.0, 5.0, 0.0, 0.0, 8.0, 1.0, 2.0]).unwrap(),
        ];
        let per_frame: Vec<MeshBoxes> = frames.iter()
            .map(|c| gen_mesh_edges(&ndx_rec, &ndx_lig, &c.view(), &radius))
            .collect();
        let shared = union_mesh_edges(&per_frame);

        // The union covers each frame's box elementwise.
        for (rec, lig, com) in &per_frame {
            for d in 0..3 {
                assert!(shared.0[d] <= rec[d], "union rec min {d} smaller than frame");
                assert!(shared.0[d + 3] >= rec[d + 3], "union rec max {d} larger than frame");
                assert!(shared.1.unwrap()[d] <= lig.unwrap()[d]);
                assert!(shared.1.unwrap()[d + 3] >= lig.unwrap()[d + 3]);
                assert!(shared.2.unwrap()[d] <= com.unwrap()[d]);
                assert!(shared.2.unwrap()[d + 3] >= com.unwrap()[d + 3]);
            }
        }

        // With the shared boxes the two frames produce identical grid
        // geometry lines (dime/cglen/fglen/centers) even though their atoms
        // differ; without them, the geometry follows each frame's bounds.
        let text_a = build_apbs_input_text(&ndx_rec, &ndx_lig, &frames[0].view(), &radius,
            &pbe_set, &pba_set, "shared_0ns", &settings, Some(&shared));
        let text_b = build_apbs_input_text(&ndx_rec, &ndx_lig, &frames[1].view(), &radius,
            &pbe_set, &pba_set, "shared_0.1ns", &settings, Some(&shared));
        let geom_lines = |t: &str| -> Vec<String> {
            t.lines().filter(|l| {
                let l = l.trim();
                l.starts_with("dime ") || l.starts_with("cglen ")
                    || l.starts_with("fglen ") || l.starts_with("fgcent ")
                    || l.starts_with("cgcent ")
            }).map(|l| l.to_string()).collect()
        };
        assert_eq!(geom_lines(&text_a), geom_lines(&text_b),
            "shared-box frames must produce identical grid geometry");

        let text_per_frame = build_apbs_input_text(&ndx_rec, &ndx_lig, &frames[1].view(), &radius,
            &pbe_set, &pba_set, "perframe_0.1ns", &settings, None);
        assert_ne!(geom_lines(&text_a), geom_lines(&text_per_frame),
            "per-frame bounds must differ from the shared grid (frames move)");
    }

    /// The in-memory path (input text + in-memory molecules) must run the real
    /// solver end to end and yield per-atom results for every calculation of
    /// the complex/receptor/ligand decomposition.
    #[test]
    fn in_memory_input_runs_full_pbsa_decomposition() {
        let aps = tiny_aps([0.4, -0.2, -0.2]);
        let coord = Array2::from_shape_vec((3, 3), vec![0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 9.0, 0.0, 0.0])
            .unwrap();
        let ndx_rec: BTreeSet<usize> = [0usize, 1].into_iter().collect();
        let ndx_lig: Option<BTreeSet<usize>> = Some([2usize].into_iter().collect());

        let mols = build_molecules(&aps, &coord.view(), &ndx_rec, &ndx_lig);
        assert_eq!(mols["1"].number_atoms(), 3, "complex = every atom");
        assert_eq!(mols["2"].number_atoms(), 2, "receptor subset");
        assert_eq!(mols["3"].number_atoms(), 1, "ligand subset");
        // The in-memory atoms carry the same coordinates and charges that the
        // PQR files used to hold.
        let a0 = mols["2"].get_atom(0);
        assert_eq!(a0.position, [0.0, 0.0, 0.0]);
        assert_eq!(a0.charge, 0.4);
        assert_eq!(a0.radius, 1.4);

        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();
        let radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
        let text = build_apbs_input_text(&ndx_rec, &ndx_lig, &coord.view(), &radius,
            &pbe_set, &pba_set, "t_0ns", &settings, None);
        assert!(text.contains("mol pqr t_0ns_com.pqr"));
        assert!(text.contains("ELEC name t_0ns_com_SOL"));
        assert!(text.contains("APOLAR name t_0ns_com_SAS"));

        let run = run_apbs_in_process_text(&text, &mols)
            .expect("in-memory PB/SA run must succeed");
        let names: Vec<&str> = run.calcs.iter().map(|c| c.name.as_str()).collect();
        for want in [
            "t_0ns_com_SOL", "t_0ns_com_VAC",
            "t_0ns_rec_SOL", "t_0ns_rec_VAC",
            "t_0ns_lig_SOL", "t_0ns_lig_VAC",
            "t_0ns_com_SAS", "t_0ns_rec_SAS", "t_0ns_lig_SAS",
        ] {
            assert!(names.contains(&want), "missing {want} in {names:?}");
        }
        for calc in &run.calcs {
            let expect = if calc.name.contains("_com_") {
                3
            } else if calc.name.contains("_rec_") {
                2
            } else {
                1
            };
            assert_eq!(calc.per_atom.len(), expect, "{}", calc.name);
            assert!(calc.per_atom.iter().all(|v| v.is_finite()), "{}", calc.name);
        }
    }

    /// The experimental single-grid mode (S_MMPBSA_PB_SINGLE_GRID=1) must
    /// emit mg-manual ELEC blocks on the coarse bounds at the fine spacing
    /// with zero boundary conditions, one solve per problem instead of the
    /// mg-auto coarse+fine pair.  The default path is unaffected.
    #[test]
    fn single_grid_mode_emits_manual_zero_bc_blocks_on_coarse_bounds() {
        let aps = tiny_aps([0.4, -0.2, -0.2]);
        let coord = Array2::from_shape_vec((3, 3), vec![0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 9.0, 0.0, 0.0])
            .unwrap();
        let ndx_rec: BTreeSet<usize> = [0usize, 1].into_iter().collect();
        let ndx_lig: Option<BTreeSet<usize>> = Some([2usize].into_iter().collect());
        let radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();
        let boxes = gen_mesh_edges(&ndx_rec, &ndx_lig, &coord.view(), &radius);

        // Default path: mg-auto, untouched by the experiment.
        let com_box = boxes.2.expect("complex box exists with a ligand");
        let text = prepare_apbs_content("t_0ns", 1, com_box, &settings,
            &pbe_set, &pbe_set, &pba_set);
        assert!(text.contains("mg-auto"));
        let bcfl_line = text.lines().find(|l| l.trim().starts_with("bcfl")).unwrap();
        assert!(bcfl_line.contains("mdh"), "default keeps the user bcfl: {bcfl_line}");

        // Single-grid path: manual blocks on the coarse lengths, zero BC.
        let single = prepare_apbs_content_mode("t_0ns", 1, com_box, &settings,
            &pbe_set, &pbe_set, &pba_set, true, true);

        assert!(single.contains("mg-manual"), "single-grid emits mg-manual");
        assert!(!single.contains("mg-auto"), "no mg-auto remains");
        assert!(!single.contains("cglen"), "no focusing geometry remains");
        assert!(!single.contains("fglen"), "no focusing geometry remains");
        let zero_bcs = single.lines()
            .filter(|l| l.trim().starts_with("bcfl") && l.contains("zero"))
            .count();
        assert_eq!(zero_bcs, 2,
            "both SOL and VAC solve with zero Dirichlet boundaries");

        // The single grid spans the coarse lengths at the fine spacing df.
        let cfac = settings.cfac as f64;
        let df = settings.df;
        let x_len = 9.0 - 0.0; // complex bounds from the coordinates above
        let c_x = (x_len + 2.0 * 1.4) * cfac; // radius-padded box, then cfac
        let want_n = ((((c_x / df).round() - 1.0) / 32.0).round() * 32.0 + 1.0).max(33.0);
        let dime_line = single.lines().find(|l| l.trim().starts_with("dime")).unwrap();
        let n_x: f64 = dime_line.split_whitespace().nth(1).unwrap().parse().unwrap();
        assert_eq!(n_x, want_n, "single grid dime follows cglen/df");
    }

    /// Without a ligand only the receptor molecule and its SOL/VAC/SAS set
    /// exist.
    #[test]
    fn in_memory_input_without_ligand_has_receptor_only() {
        let aps = tiny_aps([0.4, -0.2, -0.2]);
        let coord = Array2::from_shape_vec((3, 3), vec![0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 9.0, 0.0, 0.0])
            .unwrap();
        let ndx_rec: BTreeSet<usize> = (0..3).collect();

        let mols = build_molecules(&aps, &coord.view(), &ndx_rec, &None);
        assert_eq!(mols.len(), 1);
        assert_eq!(mols["1"].number_atoms(), 3);

        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();
        let radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
        let text = build_apbs_input_text(&ndx_rec, &None, &coord.view(), &radius,
            &pbe_set, &pba_set, "t_0ns", &settings, None);
        assert!(text.contains("mol pqr t_0ns_rec.pqr"));
        assert!(!text.contains("_com"));
        assert!(!text.contains("_lig"));

        let run = run_apbs_in_process_text(&text, &mols)
            .expect("in-memory PB/SA run must succeed");
        let names: Vec<&str> = run.calcs.iter().map(|c| c.name.as_str()).collect();
        for want in ["t_0ns_rec_SOL", "t_0ns_rec_VAC", "t_0ns_rec_SAS"] {
            assert!(names.contains(&want), "missing {want} in {names:?}");
        }
        assert_eq!(names.len(), 3, "no complex/ligand calcs expected: {names:?}");
    }

    /// The same frame solved twice, with an intermediate frame in between,
    /// gives bit-identical SAS values — also while the other tests run their
    /// own solves on their threads.
    ///
    /// The SAS values used to flip between two discretizations: the APOLAR
    /// calculation received the surfaces that the PB dielectric of the same
    /// molecule had built on its larger reference sphere whenever that entry
    /// was still in the process-global surface cache, and built its own
    /// otherwise.  The cache is keyed by the reference sphere as well now
    /// (see `surfaces_are_not_shared_across_reference_spheres` in
    /// apbs-generic).  Only the APOLAR calcs are compared: the second solve
    /// of frame B is warm-started from its first one, so its ELEC values
    /// merely agree within the solver tolerance (see
    /// `warm_start_seeds_the_next_frame_and_matches_cold_start`).
    #[test]
    fn sas_solve_is_reproducible_between_other_solves() {
        use crate::apbs_runner::SolverCalcKind;
        let aps = tiny_aps([0.4, -0.2, -0.2]);
        let coord_a =
            Array2::from_shape_vec((3, 3), vec![0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 9.0, 0.0, 0.0])
                .unwrap();
        let coord_b = Array2::from_shape_vec(
            (3, 3),
            vec![0.1, 0.0, 0.0, 4.1, 0.0, 0.0, 9.1, 0.0, 0.0],
        )
        .unwrap();
        let ndx_rec: BTreeSet<usize> = [0usize, 1].into_iter().collect();
        let ndx_lig: Option<BTreeSet<usize>> = Some([2usize].into_iter().collect());
        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();
        let radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
        let mols_a = build_molecules(&aps, &coord_a.view(), &ndx_rec, &ndx_lig);
        let mols_b = build_molecules(&aps, &coord_b.view(), &ndx_rec, &ndx_lig);
        let text_a = build_apbs_input_text(&ndx_rec, &ndx_lig, &coord_a.view(), &radius,
            &pbe_set, &pba_set, "coldchk_0ns", &settings, None);
        let text_b = build_apbs_input_text(&ndx_rec, &ndx_lig, &coord_b.view(), &radius,
            &pbe_set, &pba_set, "coldchk_0.1ns", &settings, None);
        let r1 = run_apbs_in_process_text(&text_b, &mols_b).unwrap();
        let _a = run_apbs_in_process_text(&text_a, &mols_a).unwrap();
        let r2 = run_apbs_in_process_text(&text_b, &mols_b).unwrap();
        let apolar = |run: &crate::apbs_runner::SolverRun| -> Vec<(String, Vec<f64>)> {
            run.calcs.iter()
                .filter(|c| c.kind == SolverCalcKind::Apolar)
                .map(|c| (c.name.clone(), c.per_atom.clone()))
                .collect()
        };
        let (first, second) = (apolar(&r1), apolar(&r2));
        assert_eq!(first.len(), 3, "com/rec/lig SAS calcs expected");
        for ((name, v1), (_, v2)) in first.iter().zip(second.iter()) {
            assert_eq!(v1.len(), v2.len(), "{name}");
            for (i, (&a, &b)) in v1.iter().zip(v2.iter()).enumerate() {
                assert_eq!(a.to_bits(), b.to_bits(), "{name} atom {i}: {a} vs {b}");
            }
        }
    }

    /// The warm start (previous frame's potential as the initial guess) must
    /// actually seed the second frame and leave every per-atom result within
    /// the solver tolerance of the cold-start run.
    #[test]
    fn warm_start_seeds_the_next_frame_and_matches_cold_start() {
        use crate::apbs_runner::{set_warm_start_override, warm_hits, warm_pots_clear};

        let aps = tiny_aps([0.4, -0.2, -0.2]);
        // Two frames of the same molecule with a small (0.1 A) displacement,
        // the situation the warm start is built for.
        let coord_a =
            Array2::from_shape_vec((3, 3), vec![0.0, 0.0, 0.0, 4.0, 0.0, 0.0, 9.0, 0.0, 0.0])
                .unwrap();
        let coord_b = Array2::from_shape_vec(
            (3, 3),
            vec![0.1, 0.0, 0.0, 4.1, 0.0, 0.0, 9.1, 0.0, 0.0],
        )
        .unwrap();
        let ndx_rec: BTreeSet<usize> = [0usize, 1].into_iter().collect();
        let ndx_lig: Option<BTreeSet<usize>> = Some([2usize].into_iter().collect());

        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();
        let radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
        let mols_a = build_molecules(&aps, &coord_a.view(), &ndx_rec, &ndx_lig);
        let mols_b = build_molecules(&aps, &coord_b.view(), &ndx_rec, &ndx_lig);
        let text_a = build_apbs_input_text(&ndx_rec, &ndx_lig, &coord_a.view(), &radius,
            &pbe_set, &pba_set, "warm_0ns", &settings, None);
        let text_b = build_apbs_input_text(&ndx_rec, &ndx_lig, &coord_b.view(), &radius,
            &pbe_set, &pba_set, "warm_0.1ns", &settings, None);

        // Reference: frame B cold.
        set_warm_start_override(false);
        warm_pots_clear();
        let cold = run_apbs_in_process_text(&text_b, &mols_b).expect("cold run failed");
        assert_eq!(warm_hits(), 0, "nothing may seed while disabled");

        // Warm pass: frame A populates the cache, frame B seeds from it.
        warm_pots_clear();
        set_warm_start_override(true);
        let _frame_a = run_apbs_in_process_text(&text_a, &mols_a).expect("frame A failed");
        let hits_before = warm_hits();
        let warm = run_apbs_in_process_text(&text_b, &mols_b).expect("warm frame B failed");
        let hits_after = warm_hits();

        set_warm_start_override(false);
        warm_pots_clear();

        assert!(
            hits_after > hits_before,
            "frame B must seed from frame A's potentials"
        );
        // The same six ELEC calcs, in the same order.  Only ELEC results are
        // compared: the warm start only touches PB solves.
        use crate::apbs_runner::SolverCalcKind;
        let cold_elec: Vec<_> = cold
            .calcs
            .iter()
            .filter(|c| c.kind == SolverCalcKind::Elec)
            .collect();
        let warm_elec: Vec<_> = warm
            .calcs
            .iter()
            .filter(|c| c.kind == SolverCalcKind::Elec)
            .collect();
        assert_eq!(cold_elec.len(), warm_elec.len());
        assert!(!cold_elec.is_empty(), "no ELEC calcs to compare");
        for (c, w) in cold_elec.iter().zip(warm_elec.iter()) {
            assert_eq!(c.name, w.name);
            assert_eq!(c.per_atom.len(), w.per_atom.len(), "{}", c.name);
            for (i, (&vc, &vw)) in c.per_atom.iter().zip(w.per_atom.iter()).enumerate() {
                let tol = 1e-5_f64.max(vc.abs() * 1e-4);
                assert!(
                    (vc - vw).abs() <= tol,
                    "{} atom {i}: cold {vc:.6e} vs warm {vw:.6e}",
                    c.name
                );
            }
        }
    }

    /// Temporary benchmark: 60 atoms, 6 frames; compare per-frame PB time
    /// cold vs warm.  Run with:
    /// cargo test --release --bin s_mmpbsa warm_start_benchmark -- --ignored --nocapture
    #[test]
    #[ignore]
    fn warm_start_benchmark() {
        use crate::apbs_runner::{set_warm_start_override, warm_hits, warm_pots_clear};
        use crate::atom_property::AtomProperty;
        use std::time::Instant;

        let n = 60usize;
        let aps = AtomProperties {
            c6: Array2::zeros((0, 0)),
            c12: Array2::zeros((0, 0)),
            at_map: std::collections::HashMap::new(),
            radius_type: "mBondi".to_string(),
            atom_props: (0..n)
                .map(|i| AtomProperty {
                    charge: if i % 2 == 0 { 0.4 } else { -0.4 },
                    radius: 1.4,
                    type_id: 0,
                    id: i,
                    name: "CA".to_string(),
                    at_type: "C".to_string(),
                    resname: "ALA".to_string(),
                    resid: i / 3,
                })
                .collect(),
            exclusions: Vec::new(),
            pairs14: Vec::new(),
            fudge_qq: 1.0,
        };
        let ndx_rec: BTreeSet<usize> = (0..30).collect();
        let ndx_lig: Option<BTreeSet<usize>> = Some((30..60).collect());
        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();
        let radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));

        let n_frames = 6usize;
        let frames: Vec<Array2<f64>> = (0..n_frames)
            .map(|f| {
                Array2::from_shape_fn((n, 3), |(i, d)| {
                    let base = match d {
                        0 => 6.0 * (i % 10) as f64,
                        1 => 6.0 * (i / 10) as f64,
                        _ => 3.0 * (i % 3) as f64,
                    };
                    base + 0.05 * f as f64
                })
            })
            .collect();
        let mols: Vec<_> = frames
            .iter()
            .map(|c| build_molecules(&aps, &c.view(), &ndx_rec, &ndx_lig))
            .collect();
        let texts: Vec<String> = frames
            .iter()
            .enumerate()
            .map(|(f, c)| {
                build_apbs_input_text(&ndx_rec, &ndx_lig, &c.view(), &radius,
                    &pbe_set, &pba_set, &format!("bench_{}ns", f), &settings, None)
            })
            .collect();

        for warm_on in [false, true] {
            warm_pots_clear();
            set_warm_start_override(warm_on);
            let t0 = Instant::now();
            let mut per_frame = Vec::new();
            for f in 0..n_frames {
                let tf = Instant::now();
                run_apbs_in_process_text(&texts[f], &mols[f]).expect("bench frame failed");
                per_frame.push(tf.elapsed().as_secs_f64());
            }
            let total = t0.elapsed().as_secs_f64();
            println!(
                "[bench] warm={warm_on}: total {total:.2} s, per-frame {:?}, hits {}",
                per_frame.iter().map(|t| format!("{t:.2}")).collect::<Vec<_>>(),
                warm_hits(),
            );
            set_warm_start_override(false);
            warm_pots_clear();
        }
    }
}
