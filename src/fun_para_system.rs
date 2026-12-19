use std::env;
use std::process::exit;
use colored::*;
use ndarray::{s, Array3};
use std::collections::BTreeSet;

use crate::parameters::Config;
use crate::settings::Settings;
use crate::utils::{append_new_name, get_input_selection};
use crate::fun_para_mmpbsa::set_para_mmpbsa;
use crate::parse_ndx::{Index, IndexGroup};
use crate::parse_tpr::TPR;
use crate::atom_property::AtomProperties;
use crate::parse_tpr::Residue;
use crate::gmx::{convert_tpr, trjconv};
use crate::read_traj::read_traj;

pub fn set_para_trj(trj: &String, tpr: &mut TPR, ndx_name: &String, config: &Option<Config>, 
                    tpr_path: &str, settings: &mut Settings) {
    println!("Reading {}...", ndx_name);
    let ndx = match Index::from(ndx_name) {
        Ok(ndx) => ndx,
        Err(e) => {
            println!("Cannot read index file {}: {}", ndx_name.red(), e);
            exit(1);
        }
    };
    let receptor_grp = &config.as_ref().map(|c| c.mm_set.rec_grp.clone()).unwrap_or_else(String::new);
    let mut receptor_grp: Option<usize> = if receptor_grp.is_empty() { None } else {
        ndx.groups.iter().enumerate().find_map(|(i, g)| if g.name.eq(receptor_grp) {
            Some(i)
        } else {
            None
        })
    };
    let ligand_grp = &config.as_ref().map(|c| c.mm_set.lig_grp.clone()).unwrap_or_else(String::new);
    let mut ligand_grp: Option<usize> = if ligand_grp.is_empty() { None } else {
        ndx.groups.iter().enumerate().find_map(|(i, g)| if g.name.eq(ligand_grp) {
            Some(i)
        } else {
            None
        })
    };
    let mut bt = config.as_ref().map(|c| c.mm_set.start_time * 1000.0).unwrap_or_else(|| 0.0);
    let mut et = config.as_ref().map(|c| c.mm_set.end_time * 1000.0).unwrap_or_else(|| f64::INFINITY); // ps
    let mut dt = config.as_ref().map(|c| c.mm_set.dt * 1000.0).unwrap_or_else(|| 1000.0); // ps
    let mut ie_multi = config.as_ref().map(|c| c.mm_set.ie_multiple).unwrap_or_else(|| 10); // multipli
    let mut fix_pbc = settings.fix_pbc; // whether to fix PBC conditions
    if config.is_some() {
        if !config.as_ref().unwrap().mm_set.interaction_entropy {
            ie_multi = 1;
            settings.inter_entropy = false;
        }
        if receptor_grp.is_none() {
            println!("Receptor group {} not found in config, please set correct receptor group.", 
                config.as_ref().unwrap().mm_set.rec_grp.red());
            exit(1);
        } else if ligand_grp.is_none() {
            if !config.as_ref().unwrap().mm_set.lig_grp.trim().is_empty() {
                println!("Ligand group {} not found in config, please set correct ligand group.", 
                    config.as_ref().unwrap().mm_set.lig_grp.red());
                exit(1);
            } else {
                println!("Receptor: {}, solvation calculation only.", config.as_ref().unwrap().mm_set.rec_grp.yellow());
                prepare_system(receptor_grp.unwrap(), ligand_grp, trj, tpr, &ndx, fix_pbc, tpr_path, ndx_name, bt, et, dt, 
                                dt / ie_multi as f64, config, settings);
            }
        } else {
            println!("Receptor: {}, ligand: {}, complete calculation.", config.as_ref().unwrap().mm_set.rec_grp.green(), 
                config.as_ref().unwrap().mm_set.lig_grp.green());
            prepare_system(receptor_grp.unwrap(), ligand_grp, trj, tpr, &ndx, fix_pbc, tpr_path, ndx_name, bt, et, dt, 
                            dt / ie_multi as f64, config, settings);
        }
    }
    if !settings.inter_entropy {
        ie_multi = 1;
    }
    
    loop {
        println!("\n                 ************ Trajectory Parameters ************");
        println!("-10 Return");
        println!(" -1 Toggle whether to fix PBC conditions, current: {}", fix_pbc);
        if receptor_grp.is_none() {
            println!("{}", "  0 Go to next step (incomplete)".red().bold());
        } else if ligand_grp.is_none() {
            println!("{}", "  0 Go to next step (solvation only)".yellow().bold());
        } else {
            println!("{}", "  0 Go to next step (complete)".green().bold());
        }
        println!("  1 Select receptor group, current:           {}", show_grp(receptor_grp, &ndx));
        println!("  2 Select ligand group, current:             {}", show_grp(ligand_grp, &ndx));
        println!("  3 Set start time to analyze, current:       {} ns", bt / 1000.0);
        println!("  4 Set end time to analyze, current:         {} ns", et / 1000.0);
        println!("  5 Set time interval, current:               {} ns", dt / 1000.0);
        if settings.inter_entropy {
            println!("  6 Set IE sampling rate multiple, current:   {}", ie_multi);
        }
        let i = get_input_selection();
        match i {
            Ok(-10) => return,
            Ok(-1) => {
                fix_pbc = !fix_pbc;
            }
            Ok(0) => {
                if let Some(receptor_grp) = receptor_grp {
                    prepare_system(receptor_grp, ligand_grp, trj, tpr, &ndx, fix_pbc, tpr_path, ndx_name, bt, et, dt, 
                        dt / ie_multi as f64, config, settings);
                } else {
                    println!("Please select receptor groups.");
                };
            }
            Ok(1) => {
                println!("Current groups:");
                ndx.list_groups();
                println!("Input receptor group num:");
                receptor_grp = get_input_selection().ok();
                // 处理输入，直到获得有效值或 None
                while let Some(grp_num) = receptor_grp {
                    if grp_num < ndx.groups.len() {
                        break; // 输入有效，退出循环
                    } else {
                        println!("Error with group {} (maximum {}), input again", grp_num, ndx.groups.len() - 1);
                        receptor_grp = get_input_selection().ok();
                    }
                }
            }
            Ok(2) => {
                println!("Current groups:");
                ndx.list_groups();
                println!("Input ligand group num (directly enter for nothing):");
                ligand_grp = get_input_selection().ok();
                // 处理输入，直到获得有效值或 None
                while let Some(grp_num) = ligand_grp {
                    if grp_num < ndx.groups.len() {
                        break; // 输入有效，退出循环
                    } else {
                        println!("Error with group {} (maximum {}), input again", grp_num, ndx.groups.len() - 1);
                        ligand_grp = get_input_selection().ok();
                    }
                }
            }
            Ok(3) => {
                println!("Input start time (in ns):");
                let mut new_bt = get_input_selection::<f64>().unwrap_or(0.0) * 1000.0;
                while new_bt < 0.0 {
                    println!("The input {} ns not a valid time in trajectory.", new_bt / 1000.0);
                    println!("Input start time (in ns) again:");
                    new_bt = get_input_selection::<f64>().unwrap_or(0.0) * 1000.0;
                }
                bt = new_bt;
            }
            Ok(4) => {
                println!("Input end time (in ns):");
                let mut new_et = get_input_selection::<f64>().unwrap_or(f64::INFINITY) * 1000.0;
                while new_et < 0.0 {
                    println!("The input {} ns not a valid time in trajectory.", new_et / 1000.0);
                    println!("Input end time (in ns) again:");
                    new_et = get_input_selection::<f64>().unwrap_or(f64::INFINITY) * 1000.0;
                }
                et = new_et;
            }
            Ok(5) => {
                println!("Input interval time (in ns) for MM-PBSA:");
                let mut new_dt = get_input_selection::<f64>().unwrap_or(1.0) * 1000.0;
                while new_dt < 0.0 {
                    println!("The input {} ns is not a valid interval time.", new_dt / 1000.0);
                    println!("Input interval time (in ns) again:");
                    new_dt = get_input_selection::<f64>().unwrap_or(1.0) * 1000.0;
                }
                dt = new_dt;
            }
            Ok(6) => {
                if settings.inter_entropy {
                    println!("Input interpolation multiplier (positive integer) for IE:");
                    let mut new_ie_multi = get_input_selection::<usize>().unwrap_or(10);
                    while new_ie_multi == 0 {
                        println!("Must be positive integer, input again:");
                        new_ie_multi = get_input_selection::<usize>().unwrap_or(10);
                    }
                    ie_multi = new_ie_multi;
                }
            }
            _ => {}
        }
    }
}

// convert rec and lig to begin at 0 and continous
pub fn normalize_index(ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>) -> (BTreeSet<usize>, Option<BTreeSet<usize>>) {
    if let Some(ndx_lig) = ndx_lig {
        // 利用BTreeSet的union和有序特性
        let union_set: BTreeSet<usize> = ndx_rec.union(ndx_lig).cloned().collect();
        let index_map: Vec<usize> = union_set.iter().cloned().collect();
        
        let ndx_rec_norm = ndx_rec
            .iter()
            .map(|&i| index_map.binary_search(&i).unwrap())
            .collect();
        
        let ndx_lig_norm = ndx_lig
            .iter()
            .map(|&i| index_map.binary_search(&i).unwrap())
            .collect();
        
        (ndx_rec_norm, Some(ndx_lig_norm))
    } else {
        let continuous_set: BTreeSet<usize> = (0..ndx_rec.len()).collect();
        (continuous_set, None)
    }
}

pub fn get_residues_tpr(tpr: &TPR, ndx_com: &BTreeSet<usize>) -> Vec<Residue> {
    let mut residues: Vec<Residue> = Vec::with_capacity(ndx_com.len());
    let mut idx = 0;
    let mut resind_offset = 0;
    
    for mol in &tpr.molecule_types {
        let mol_type = &tpr.molecule_blocks[mol.molecule_type_id];
        for _ in 0..mol_type.molecules_num {
            for atom in &mol.atoms {
                idx += 1;
                if ndx_com.contains(&idx) && residues.len() <= atom.resind + resind_offset {
                    let mut cur_res = mol.residues[atom.resind].to_owned();
                    // 检查重复的nr
                    if !residues.is_empty() {
                        let last_nr = residues.last().unwrap().nr;
                        if residues.iter().any(|r| r.nr == cur_res.nr) {
                            cur_res.nr = last_nr + 1;
                        }
                    }
                    
                    residues.push(cur_res);
                }
            }
            resind_offset += mol.residues.len();
        }
    }
    residues
}

fn show_grp(grp_id: Option<usize>, ndx: &Index) -> String {
    if let Some(grp_id) = grp_id {
        if let Some(grp) = ndx.groups.get(grp_id) {
            format!("{}): {}", grp_id, grp)
        } else {
            String::from("undefined")
        }
    } else {
        String::from("undefined")
    }
}

fn prepare_system(receptor_grp: usize, ligand_grp: Option<usize>, 
                  trj: &String, tpr: &mut TPR, ndx: &Index, 
                  fix_pbc: bool, tpr_path: &str, ndx_name: &String, bt: f64, et: f64, 
                  dt: f64, dt_ie: f64, config: &Option<Config>,
                  settings: &mut Settings) {
    // atom indexes
    println!("Preparing atom indexes...");
    let ndx_lig = match ligand_grp {
        Some(ligand_grp) => Some(&ndx.groups[ligand_grp].indexes),
        None => None
    };
    let ndx_rec = &ndx.groups[receptor_grp].indexes;
    let ndx_com: BTreeSet<usize> = match ndx_lig {
        Some(ndx_lig) => {
            ndx_rec.union(ndx_lig).cloned().collect()
        }
        None => ndx_rec.iter().cloned().collect()
    };

    // atom properties
    println!("Parsing atom properties...");
    let mut aps = AtomProperties::from_tpr(tpr, &ndx_com);
    println!("Collecting residues list...");
    let residues = get_residues_tpr(tpr, &ndx_com);

    if trj.ends_with("pdb") {
        // Every MODEL of the file is one frame of the trajectory.
        let coordinates = read_structures(gmx_rs_tools::pdb::read_all, trj);
        let time_list = (0..coordinates.shape()[0]).map(|t| t as f64 * 1000.0).collect();

        println!("Normalizing index...");
        let ndx_lig = match ligand_grp {
            Some(ligand_grp) => Some(ndx.groups[ligand_grp].indexes.clone()),
            None => None
        };
        let (ndx_rec, ndx_lig) = 
            normalize_index(&ndx.groups[receptor_grp].indexes, &ndx_lig);
        
        set_para_mmpbsa(&time_list, &time_list, &coordinates, tpr, &ndx, config,
            &mut aps, &ndx_rec, &ndx_lig, receptor_grp, ligand_grp, &residues, settings);
    } else if trj.ends_with("gro") {
        // 只取文件里的第一个结构，一个 GRO 文件就是一帧
        let coordinates = read_structures(gmx_rs_tools::gro::read_all, trj).slice(s![0..1, .., ..]).to_owned();
        let time_list = vec![0.0]; // Single frame for GRO file
        
        println!("Normalizing index...");
        let ndx_lig = match ligand_grp {
            Some(ligand_grp) => Some(ndx.groups[ligand_grp].indexes.clone()),
            None => None
        };
        let (ndx_rec, ndx_lig) = 
            normalize_index(&ndx.groups[receptor_grp].indexes, &ndx_lig);
        
        set_para_mmpbsa(&time_list, &time_list, &coordinates, tpr, &ndx, config,
            &mut aps, &ndx_rec, &ndx_lig, receptor_grp, ligand_grp, &residues, settings);
    } else {
        // pre-treat trajectory
        // step 1: generate new index
        println!("Generating Index...");
        let ndx_whole = if let Some(ndx_lig) = &ndx_lig {
            Index::new(vec![
                IndexGroup::new("Complex", &ndx_rec.union(&ndx_lig).cloned().collect()), 
                IndexGroup::new("Receptor", &ndx_rec),
                IndexGroup::new("Ligand", &ndx_lig)
            ])
        } else {
            Index::new(vec![
                IndexGroup::new("Complex", &ndx_rec)
            ])
        };
        let ndx_mmpbsa = append_new_name(ndx_name, ".ndx", ".MMPBSA_");
        write_index(&ndx_whole, &ndx_mmpbsa);
        
        // step 2: assemble the complex while the original topology is still
        // available.  This is essential for a multi-chain binder: `cluster`
        // must see chainA and chainB as two separate molecules.  A Complex
        // tpr produced by convert-tpr collapses them into one molecule, so
        // a second cluster pass on the extracted trajectory can leave the
        // chains in different periodic images.
        let trj_fit = if fix_pbc {
            println!("Extracting trajectory and fixing PBC, be patient...\x1b[90m");
            let trj_pbc = append_new_name(trj, "_pbc.xtc", ".MMPBSA_");
            trjconv(&["Complex", "Complex", "Complex"], &env::current_dir().unwrap(),
                settings, trj, tpr_path, &ndx_mmpbsa, &trj_pbc,
                &["-b", &bt.to_string(), "-e", &et.to_string(), "-dt", &dt_ie.to_string(),
                  "-pbc", "cluster", "-center"], true);
            trj_pbc
        } else {
            println!("Extracting trajectory, be patient...\x1b[90m");
            let trj_whole = append_new_name(trj, "_whole.xtc", ".MMPBSA_");
            trjconv(&["Complex"], &env::current_dir().unwrap(),
                settings, trj, tpr_path, &ndx_mmpbsa, &trj_whole,
                &["-b", &bt.to_string(), "-e", &et.to_string(), "-dt", &dt_ie.to_string(),
                  "-pbc", "whole"], true);
            trj_whole
        };

        // step 3: extract new tpr from old tpr
        println!("\x1b[0mConverting tpr...\x1b[90m");
        let tpr_mmpbsa = append_new_name(&tpr_path, ".tpr", ".MMPBSA_"); // get extracted tpr file name
        convert_tpr(&["Complex"], &env::current_dir().unwrap(), settings, &tpr_path, &ndx_mmpbsa, &tpr_mmpbsa);
        
        // step 4: generate new index with new tpr
        // must normalize index here after trajectory extracion, or the traj may contain less atoms
        println!("\x1b[0mNormalizing index...\x1b[90m");
        let ndx_lig = match ligand_grp {
            Some(ligand_grp) => Some(ndx.groups[ligand_grp].indexes.clone()),
            None => None
        };
        let (ndx_rec, ndx_lig) = 
            normalize_index(&ndx.groups[receptor_grp].indexes, &ndx_lig);

        let ndx_whole = if let Some(ndx_lig) = &ndx_lig {
            Index::new(vec![
                IndexGroup::new("Complex", &ndx_rec.union(&ndx_lig).cloned().collect()), 
                IndexGroup::new("Receptor", &ndx_rec),
                IndexGroup::new("Ligand", &ndx_lig)
            ])
        } else {
            Index::new(vec![
                IndexGroup::new("Complex", &ndx_rec)
            ])
        };
        write_index(&ndx_whole, &ndx_mmpbsa);
        
        // 需要处理一下atom_properties的id
        aps.atom_props.iter_mut().enumerate().for_each(|(i, ap)| ap.id = i);
        
        // fit rot+trans
        println!("\x1b[0mFitting rot+trans...\x1b[90m");
        let trj_mmpbsa = append_new_name(&trj, ".xtc", ".MMPBSA_"); // get trj output file name
        trjconv(&["Complex", "Complex"], &env::current_dir().unwrap(), 
            settings, &trj_fit, &tpr_mmpbsa, &ndx_mmpbsa, &trj_mmpbsa, 
            &["-fit", "rot+trans"], false);
        
        // 生成初始结构方便查看
        println!("\x1b[0mGenerating initial structure...\x1b[90m");
        let init_struct = append_new_name(trj, "_struct.gro", ".MMPBSA_"); // get trj output file name
        trjconv(&["Complex"], &env::current_dir().unwrap(), settings, 
            &trj_mmpbsa, &tpr_mmpbsa, &ndx_mmpbsa, &init_struct, &vec!["-dump", "0"], false);

        // step 5: Read trajectory and get time and coordinate
        println!("\x1b[0mLoading trajectory coordinates...");
        // Frames arrive already as one f64 array (nm); scale to Angstrom in
        // place, which is the unit the MM-PBSA calculation works in.
        let (time_list_ie, mut coordinates_ie) = read_traj(&trj_mmpbsa);
        coordinates_ie.mapv_inplace(|v| v * 10.0);

        println!("\nNote: The trajectory processed by s_mmpbsa may deviate from reality.");
        println!("Please check carefully by (e.g.): {}", format!("vmd {} {}", init_struct, trj_mmpbsa).cyan().bold());

        let start_time = time_list_ie.first().copied().unwrap_or(0.0);
        let end_time = time_list_ie.last().copied().unwrap_or(0.0);
        let n = ((end_time - start_time) / dt).ceil() as usize;
        let mut time_list = Vec::with_capacity(n);
        for i in 0..=n {
            let t = start_time + i as f64 * dt;
            if t > end_time {
                break;
            }
            time_list.push(t);
        }
        if settings.debug_mode {
            println!("Calculate at time: {:?} ps", time_list);
        }

        set_para_mmpbsa(&time_list, &time_list_ie, &coordinates_ie, tpr, &ndx, config,
            &mut aps, &ndx_rec, &ndx_lig, receptor_grp, ligand_grp, &residues, settings);
    };
}

/// Writes the index file of the run, stopping with a message when it cannot
/// be written.
fn write_index(index: &Index, path: &String) {
    if let Err(e) = index.to_ndx(path) {
        println!("Cannot write index file {}: {}", path.red(), e);
        exit(1);
    }
}

/// Coordinates (in A) of every structure of a GRO or PDB file, as one
/// `(structures, atoms, 3)` array.  Both files are read by the `gmx-rs-tools`
/// readers, which return nm whatever the unit of the file, like the
/// trajectory reader does.
fn read_structures(read_all: fn(&str) -> gmx_rs_tools::xdr::Result<Vec<gmx_rs_tools::frame::Frame>>, trj: &str) -> Array3<f64> {
    let frames = match read_all(trj) {
        Ok(frames) => frames,
        Err(e) => {
            println!("Cannot read structure file {}: {}", trj.red(), e);
            exit(1);
        }
    };
    // The topology comes from the tpr file, so the file needs at least one
    // structure and all of them have to have the same atom count.
    let Some(first) = frames.first() else {
        println!("No structure found in {}.", trj.red());
        exit(1);
    };
    let n_atoms = first.x.as_ref().map_or(0, |x| x.len());
    if frames.iter().any(|f| f.x.as_ref().map_or(0, |x| x.len()) != n_atoms) {
        println!("The structures of {} do not all have {} atoms.", trj.red(), n_atoms);
        exit(1);
    }
    let mut coordinates = Array3::<f64>::zeros((frames.len(), n_atoms, 3));
    for (s, frame) in frames.iter().enumerate() {
        for (a, c) in frame.x.iter().flatten().enumerate() {
            for d in 0..3 {
                coordinates[[s, a, d]] = c[d] as f64 * 10.0;
            }
        }
    }
    coordinates
}

#[cfg(test)]
mod tests {
    use super::*;

    /// 结构文件以 nm 读入并换算成 A。
    #[test]
    fn structures_are_read_in_angstrom() {
        let path = std::env::temp_dir().join("s_mmpbsa_structures_test.gro");
        std::fs::write(&path, "Test system, t= 0\n    2\n\
            \x20   1WATER  OW1    1   0.120   0.230   0.340\n\
            \x20   1WATER  HW2    2   1.000   2.000   3.000\n\
            \x20  3.00000   3.00000   3.00000\n").unwrap();
        let coordinates = read_structures(gmx_rs_tools::gro::read_all, path.to_str().unwrap());
        std::fs::remove_file(&path).unwrap();
        assert_eq!(coordinates.shape(), &[1, 2, 3]);
        assert!((coordinates[[0, 0, 0]] - 1.2).abs() < 1e-5);
        assert!((coordinates[[0, 0, 2]] - 3.4).abs() < 1e-5);
        assert!((coordinates[[0, 1, 2]] - 30.0).abs() < 1e-4);
    }
}
