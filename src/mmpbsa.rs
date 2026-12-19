use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs::{self, File};
use std::io::Write;
use std::path::{Path, PathBuf};
use std::env;
use colored::Colorize;
use ndarray::parallel::prelude::*;
use ndarray::{s, Array1, Array2, Array3, ArrayView2, Axis};
use indicatif::ProgressBar;
use crate::fun_para_system::normalize_index;
use crate::settings::Settings;
use crate::utils::{self, is_amino, set_style};
use crate::coefficients::{self, Coefficients};
use crate::analysis::{SMResult, SMResults};
use crate::parse_tpr::Residue;
use crate::parameters::{PBASet, PBESet};
use crate::atom_property::{AtomProperties, AtomProperty};
use crate::prepare_apbs::{build_apbs_input_text, build_molecules, prepare_pqr, MeshBoxes, gen_mesh_edges, union_mesh_edges};
use crate::apbs_runner::{self, MemMols, SolverCalcKind, SolverRun};

pub fn fun_mmpbsa_calculations(time_list: &Vec<f64>, time_list_ie: &Vec<f64>, coordinates_ie: &Array3<f64>, 
                               temp_dir: &PathBuf, sys_name: &str, aps: &AtomProperties,
                               ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                               ala_list: &Vec<i32>, residues: &Vec<Residue>, temperature: f64,
                               pbe_set: &PBESet, pba_set: &PBASet, settings: &Settings)
                               -> SMResults {

    // calculate MM and PBSA
    println!("Running MM-PBSA calculations for {}...", sys_name.cyan());

    // Decide whether to use parallel
    let total_iterations = if let Some(ndx_lig) = ndx_lig {
        ndx_rec.len() * ndx_lig.len()
    } else {
        ndx_rec.len().pow(2)
    };

    const PARALLEL_THRESHOLD: usize = 100_000;
    /// Lower bound of atom-pair count for which the GPU MM kernel pays off.
    /// Each GPU call carries ~2 ms of fixed cost (buffer setup, submit and the
    /// blocking readback), while the CPU evaluates ~0.1-1 ms per 10k-100k pairs;
    /// below this threshold the CPU is faster, above it the GPU wins
    /// (e.g. a 3129-atom self-interaction: GPU 26 ms vs CPU 112 ms per frame).
    const GPU_MM_PAIR_THRESHOLD: usize = 10_000_000;
    let use_parallel = total_iterations > PARALLEL_THRESHOLD;
    let use_mm_gpu = settings.use_gpu && total_iterations > GPU_MM_PAIR_THRESHOLD;

    if use_mm_gpu {
        println!("For atom pairs more than {} (currently {}), will turn on GPU computation for faster MM.", GPU_MM_PAIR_THRESHOLD, total_iterations);
    } else {
        if settings.use_gpu {
            println!("Since atom pairs less than {} (currently {}), will turn off GPU computation for faster MM.", GPU_MM_PAIR_THRESHOLD, total_iterations);
        } else if use_parallel {
            println!("For atom pairs more than {} (currently {}), will use parallel computation for faster MM.", PARALLEL_THRESHOLD, total_iterations);
        }
    }

    // AMD GPUs cannot run the fp64 compute pipelines (the drivers lose the
    // device mid-run), so at warm-up time an AMD adapter switches the GPU
    // precision to fp32 automatically.
    let mut gpu_f32_mode = settings.gpu_precision == "fp32";
    if settings.use_gpu && !gpu_f32_mode && apbs_pmgc::gpu_mg::adapter_is_amd() {
        println!(
            "AMD GPU detected: the GPU precision is switched from \"{}\" to \"fp32\" automatically (AMD drivers do not support the fp64 GPU mode).",
            settings.gpu_precision
        );
        gpu_f32_mode = true;
    }

    let ctx = if use_mm_gpu {
        crate::gpu::mm_context(gpu_f32_mode)
    } else {
        None
    };
    if settings.use_gpu {
        // Re-apply here: the precision may have been switched for AMD above.
        apbs_pmgc::gpu_mg::set_mg_gpu_precision(gpu_f32_mode);
        apbs_pmgc::gpu_mg::set_mg_gpu_requested(settings.use_gpu);
        apbs_pmgc::gpu_mg::warm_up();
    };

    // Every calculation runs in the pool of the current kernel number (menu
    // option -4), so a change made before this point takes effect here.
    println!("Parallel kernels of the calculation: {}.", settings.n_kernels);
    let result_wt = crate::threads::install(settings.n_kernels, || calculate_mmpbsa(time_list, time_list_ie, coordinates_ie, aps, &temp_dir, 
        &ndx_rec, &ndx_lig, residues, temperature, sys_name, "", 
        use_parallel, use_mm_gpu, pbe_set, pba_set, settings, &ctx));

    let mut result_ala_scan: Vec<SMResult> = vec![result_wt];
    if ala_list.len() > 0 {
        // main chain atoms number
        let as_res: Vec<&Residue> = residues.iter().filter(|&r| ala_list.contains(&r.nr) 
            && is_amino(&r.name)).collect();     // gly not contain CB, ala no need to mutate
        let exclude_list = ["N", "CA", "C", "O", "CB", "H", "HA", "HB1", "HB2"];
        for asr in as_res {
            // let (new_coordinates, new_aps, new_ndx_rec, new_ndx_lig) = 
            //     ala_mutate(aps, asr, &exclude_list, coordinates, ndx_rec, ndx_lig);
            let (new_coordinates_ie, new_aps, new_ndx_rec, new_ndx_lig) = 
                ala_mutate(aps, asr, &exclude_list, coordinates_ie, ndx_rec, ndx_lig);

            // After alanine mutation
            let mutation = match utils::resname_3to1(&asr.name) {
                Some(mutation) => mutation,
                None => asr.name.to_string()
            };

            let mut new_residues = residues.clone();
            new_residues[asr.id].name = "ALA".to_string();

            let mutation = format!("-{}{}A", mutation, asr.nr);
            let sys_name = format!("{}{}", sys_name, mutation);
            println!("Running MM-PBSA calculations for {}...", sys_name.cyan());
            let result_as = crate::threads::install(settings.n_kernels, || calculate_mmpbsa(time_list, time_list_ie, &new_coordinates_ie,
                &new_aps, &temp_dir, &new_ndx_rec, &new_ndx_lig, &new_residues, temperature,
                &sys_name, &mutation, use_parallel, use_mm_gpu, pbe_set, pba_set, settings, &ctx));
            result_ala_scan.push(result_as);
        }
    };

    println!("");
    utils::show_famous_quotes();

    println!("Writing calculation results...");
    let sm_results = SMResults::new(result_ala_scan);
    sm_results.to_bin(Path::new(&format!("MMPBSA_{}.sm", sys_name)));

    sm_results
}

fn ala_mutate(aps: &AtomProperties, asr: &Residue, exclude_list: &[&str], coordinates: &Array3<f64>, 
                ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>)
                -> (Array3<f64>, AtomProperties, BTreeSet<usize>, Option<BTreeSet<usize>>) {
    let mut new_aps = aps.clone();
    let as_atoms: Vec<AtomProperty> = aps.atom_props.iter().filter_map(|a| if a.resid == asr.id {
        Some(a.clone())
    } else {
        None
    }).collect();
    let mut sc_out: Vec<&AtomProperty> = as_atoms.iter().filter(|&a| !exclude_list.contains(&a.name.as_str())).collect();
    let xgs: Vec<AtomProperty> = as_atoms.iter().filter_map(|a| {
        if a.name.eq("CG") || a.name.eq("CG1") || a.name.eq("CG2") || a.name.eq("SG") || a.name.eq("OG") || a.name.eq("OG1") {
            Some(a.clone())
        } else {
            None
        }}).collect();
    // 通过CB定位新的HB
    let cb: Vec<AtomProperty> = as_atoms.iter().filter_map(|a| {
        if a.name.eq("CB") {
            Some(a.clone())
        } else {
            None
        }}).collect();
    // 脯氨酸需要把CD改成H（CD因此保留，不进入删除列表）
    let pro_cd: Option<&AtomProperty> = if asr.name.eq("PRO") {
        sc_out.retain(|&a| a.name.ne("CD"));
        Some(as_atoms.iter().find(|&a| a.name == "CD").unwrap())
    } else {
        None
    };
    // 突变残基中重命名的原子（CG/SG/OG* 与脯氨酸CD）在删除列表之外保留
    for xg in xgs.iter() {
        new_aps.atom_props[xg.id].change_atom(aps.at_map.get("H"), "HB3", "HC", &aps.radius_type);
    }
    if let Some(cd) = pro_cd {
        new_aps.atom_props[cd.id].change_atom(aps.at_map.get("H"), "H", "H", &aps.radius_type);
    }

    // delete other atoms in the scanned residue
    let del_list: Vec<usize> = sc_out.iter().map(|a| a.id).collect();
    let xg_list: Vec<usize> = xgs.iter().map(|a| a.id).collect();
    new_aps.atom_props.retain(|a| !del_list.contains(&a.id) || xg_list.contains(&a.id));
    let retain_id: Vec<usize> = new_aps.atom_props.iter().map(|a| a.id).collect();
    // 每次删除原子后重新排序剩余原子id
    for (i, ap) in new_aps.atom_props.iter_mut().enumerate() {
        ap.id = i;
    };

    // 只拷贝保留的原子：先 select 出子轨迹，再在子集上重建氢原子坐标，
    // 避免对整条轨迹做一次全量克隆
    let mut new_coordinates = coordinates.select(Axis(1), &retain_id);
    let new_index: HashMap<usize, usize> = retain_id.iter()
        .enumerate()
        .map(|(i, &old_id)| (old_id, i))
        .collect();

    // 获取新的HB坐标
    for xg in xgs.iter() {
        let cb_id = new_index[&cb[0].id];
        let xg_id = new_index[&xg.id];
        for layer in 0..new_coordinates.shape()[0] {
            let cb_coords: Array1<f64> = new_coordinates.slice(s![layer, cb_id, ..]).to_owned();
            let hg_coords: Array1<f64> = new_coordinates.slice(s![layer, xg_id, ..]).to_owned();
            let new_hg_coord: Array1<f64> = transform_coordinate(&cb_coords, &hg_coords, 1.09);
            new_coordinates[[layer, xg_id, 0]] = new_hg_coord[0];
            new_coordinates[[layer, xg_id, 1]] = new_hg_coord[1];
            new_coordinates[[layer, xg_id, 2]] = new_hg_coord[2];
        }
    }
    if let Some(cd) = pro_cd {
        let n = as_atoms.iter().find(|&a| a.name == "N").unwrap();
        let n_id = new_index[&n.id];
        let cd_id = new_index[&cd.id];
        // 获取新的HN坐标
        for layer in 0..new_coordinates.shape()[0] {
            let n_coords: Array1<f64> = new_coordinates.slice(s![layer, n_id, ..]).to_owned();
            let hn_coords: Array1<f64> = new_coordinates.slice(s![layer, cd_id, ..]).to_owned();
            let new_hn_coord = transform_coordinate(&n_coords, &hn_coords, 1.07);
            new_coordinates[[layer, cd_id, 0]] = new_hn_coord[0];
            new_coordinates[[layer, cd_id, 1]] = new_hn_coord[1];
            new_coordinates[[layer, cd_id, 2]] = new_hn_coord[2];
        }
    }

    let mut new_ndx_rec = ndx_rec.clone();
    new_ndx_rec.retain(|&x| !del_list.contains(&x) || xg_list.contains(&x));
    let (new_ndx_rec, new_ndx_lig) = normalize_index(&new_ndx_rec, ndx_lig);

    (new_coordinates, new_aps, new_ndx_rec, new_ndx_lig)
}

fn calculate_mmpbsa(time_list: &Vec<f64>, time_list_ie: &Vec<f64>, coordinates_ie: &Array3<f64>, 
                    aps: &AtomProperties, temp_dir: &PathBuf,
                    ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                    residues: &Vec<Residue>, temperature: f64, sys_name: &str, mutation: &str,
                    use_parallel: bool, use_mm_gpu: bool, pbe_set: &PBESet, pba_set: &PBASet, 
                    settings: &Settings, ctx: &Option<&crate::gpu::GpuContext>) -> SMResult {
    let mut elec_atom: Array2<f64> = Array2::zeros((time_list.len(), aps.atom_props.len()));
    let mut vdw_atom: Array2<f64> = Array2::zeros((time_list.len(), aps.atom_props.len()));
    let mut pb_atom: Array2<f64> = Array2::zeros((time_list.len(), aps.atom_props.len()));
    let mut sa_atom: Array2<f64> = Array2::zeros((time_list.len(), aps.atom_props.len()));
    
    // parameters for elec calculation
    let coeff = Coefficients::new(pbe_set);

    // Time list of trajectory
    let times: Vec<f64> = time_list.iter().map(|t| t / 1000.0).collect();
    let times_ie: Vec<f64> = time_list_ie.iter().map(|t| t / 1000.0).collect();

    // extract coordinates for PBSA from initial
    let coordinates: Array3<f64> = {
        // 预先计算需要保留的索引
        let indices: Vec<usize> = times_ie.iter()
            .enumerate()
            .filter_map(|(i, t)| times.contains(t).then_some(i))
            .collect();
        
        if indices.is_empty() {
            // 如果没有有效帧，返回一个空的 Array3
            Array3::zeros((0, coordinates_ie.shape()[1], coordinates_ie.shape()[2]))
        } else {
            // 直接选择需要的帧，避免克隆
            coordinates_ie.select(Axis(0), &indices)
        }
    };

    // setting up environment
    env::set_var("OMP_NUM_THREADS", settings.n_kernels.to_string());

    // 预计算常量
    let r_cutoff_sq = settings.r_cutoff.powi(2);

    let t_start = std::time::Instant::now();
    // Frames whose PB/SA solve failed; they count as zero, which would
    // silently distort the average binding energy if nobody was told.
    let mut failed_pb_frames: Vec<f64> = Vec::new();
    let mut mm_phase = std::time::Duration::ZERO;
    let mut pb_phase = std::time::Duration::ZERO;
    let mut mm_ie: Option<Array1<f64>> = None;

    if settings.calc_mm {
        println!("Start MM calculation...");
        let t_mm = std::time::Instant::now();
        // The MM part runs first for the whole trajectory, and the interaction
        // entropy is calculated before the per-frame MM sums: every IE frame's MM
        // energy is computed during the IE pass, and the frames the IE trajectory
        // shares with the main one are taken directly from it instead of being
        // calculated a second time.  Only then are the PB/SA terms processed.
        let mut ie_mm_rows: HashMap<usize, (Array1<f64>, Array1<f64>)> = HashMap::new();
        if let Some(ndx_lig) = ndx_lig {
            if settings.inter_entropy {
                let pgb = ProgressBar::new(coordinates_ie.shape()[0] as u64);
                set_style(&pgb);
                pgb.inc(0);
                let mut atoms_ie: Vec<f64> = Vec::with_capacity(coordinates_ie.shape()[0]);
                for (i, frame) in coordinates_ie.axis_iter(Axis(0)).enumerate() {
                    let (de_elec, de_vdw) = calc_mm(&ndx_rec, &ndx_lig, aps, &frame, 
                        r_cutoff_sq, &coeff, &settings, use_parallel, use_mm_gpu, &ctx);
                    let ie_energy = de_elec.sum() + de_vdw.sum();
                    // Frames shared with the main trajectory keep their
                    // per-atom sums for the MM loop to reuse.
                    if let Some(frame_id) = times.iter().position(|&x| x == times_ie[i]) {
                        ie_mm_rows.insert(frame_id, (de_elec, de_vdw));
                    }
                    atoms_ie.push(ie_energy);
                    pgb.inc(1);
                    pgb.set_message(format!("eta. {} s", pgb.eta().as_secs()));
                }
                pgb.finish();
                mm_ie = Some(Array1::from_vec(atoms_ie));
                
                // 直接从IE结果里拿
                for cur_frm in 0..time_list.len() {
                    if let Some((de_elec, de_vdw)) = ie_mm_rows.remove(&cur_frm) {
                        // Already computed during the IE pass.
                        elec_atom.row_mut(cur_frm).assign(&de_elec);
                        vdw_atom.row_mut(cur_frm).assign(&de_vdw);
                    }
                }
            } else {
                let pgb = ProgressBar::new(time_list.len() as u64);
                set_style(&pgb);
                pgb.inc(0);
                for cur_frm in 0..time_list.len() {
                    let coord = coordinates.slice(s![cur_frm, .., ..]);
                    let (de_elec, de_vdw) =
                        calc_mm(&ndx_rec, ndx_lig, aps, &coord, r_cutoff_sq, &coeff, &settings, use_parallel, use_mm_gpu, &ctx);
                    elec_atom.row_mut(cur_frm).assign(&de_elec);
                    vdw_atom.row_mut(cur_frm).assign(&de_vdw);
                    pgb.inc(1);
                }
                pgb.finish();
            }
        } else {
            println!("Solvation-only calculation: MM = intra-receptor non-bonded energy.");
            let pgb = ProgressBar::new(time_list.len() as u64);
            set_style(&pgb);
            pgb.inc(0);
            for cur_frm in 0..time_list.len() {
                let coord = coordinates.slice(s![cur_frm, .., ..]);
                let (de_elec, de_vdw) =
                    calc_mm_self(&ndx_rec, aps, &coord, r_cutoff_sq, &coeff, &settings, use_parallel, use_mm_gpu, &ctx);
                elec_atom.row_mut(cur_frm).assign(&de_elec);
                vdw_atom.row_mut(cur_frm).assign(&de_vdw);
                pgb.inc(1);
            }
            pgb.finish();
        }
        mm_phase += t_mm.elapsed();
    } else {
        println!("MM calculation is not enabled.");
    }

    // The PB/SA phase: every frame's structure is read and solved one
    // after another.  With the pb_fast_path on, all frames share one grid
    // (the elementwise maximum of the per-frame molecule bounds) and each
    // frame's converged coarse- and fine-grid potentials seed the next
    // frame's solve as exact initial guesses; with it off, every frame is
    // gridded from its own bounds as before (the warm start then seeds
    // through the trilinear fallback).
    if settings.calc_pbsa {
        println!("Start PB/SA calculation...");
        // The shared grid — the union of every frame's molecule bounds,
        // letting each frame's converged potentials seed the next frame as
        // exact initial guesses — belongs to the pb_fast_path.  With the
        // fast path off, every frame is gridded from its own bounds, as
        // before.
        let shared_boxes = if settings.pb_fast_path {
            let atom_radius: Array1<f64> =
                Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
            let per_frame: Vec<MeshBoxes> = (0..time_list.len()).map(|cur_frm| {
                let coord = coordinates.slice(s![cur_frm, .., ..]);
                gen_mesh_edges(ndx_rec, ndx_lig, &coord, &atom_radius)
            }).collect();
            println!("PB/SA fast path: using a shared grid for all frames, the union of every frame's molecule bounds.");
            Some(union_mesh_edges(&per_frame))
        } else {
            None
        };
        let pgb = ProgressBar::new(time_list.len() as u64);
        set_style(&pgb);
        pgb.inc(0);
        let t_pb = std::time::Instant::now();
        for cur_frm in 0..time_list.len() {
            let coord = coordinates.slice(s![cur_frm, .., ..]);
            match calc_pbsa(&coord, &times, ndx_rec, ndx_lig, cur_frm, sys_name, temp_dir,
                            aps, pbe_set, pba_set, settings, shared_boxes.as_ref()) {
                Some((de_pb, de_sa)) => {
                    pb_atom.row_mut(cur_frm).assign(&de_pb);
                    sa_atom.row_mut(cur_frm).assign(&de_sa);
                }
                None => failed_pb_frames.push(times[cur_frm]),
            }
            pgb.inc(1);
            pgb.set_message(format!("at {} ns, ΔH={:.2} kJ/mol, eta. {} s",
                                    times[cur_frm],
                                    vdw_atom.row(cur_frm).sum() + elec_atom.row(cur_frm).sum() +
                                    pb_atom.row(cur_frm).sum() + sa_atom.row(cur_frm).sum(),
                                    pgb.eta().as_secs()));
        }
        pb_phase = t_pb.elapsed();
        pgb.finish();
    }
    println!(
        "Phase time breakdown: MM {:.2} s, PB/SA {:.2} s.",
        mm_phase.as_secs_f64(),
        pb_phase.as_secs_f64()
    );

    if !failed_pb_frames.is_empty() {
        report_failed_pb_frames(&failed_pb_frames, time_list.len());
        // Every frame failed: the whole result would be zero-filled noise, so
        // there is no point in writing it out.
        if failed_pb_frames.len() == time_list.len() {
            println!("All frames failed: the PB/SA terms of the whole result would be zero. Aborting.");
            std::process::exit(1);
        }
        if settings.exit_on_error {
            println!("exit_on_error is enabled: aborting because of the PB/SA failures above.");
            std::process::exit(1);
        }
    }

    // end calculation
    let t_spend = t_start.elapsed().as_millis() as f64 / 1000.0;
    println!("MM-PBSA calculation of {} finished. Total time cost: {:.2} s", sys_name, t_spend);
    fs::write(format!(".MMPBSA_time_cost_{}.txt", sys_name), format!("{:.2}", t_spend))
        .expect("Failed to write time cost file.");
    env::remove_var("OMP_NUM_THREADS");

    let atom_res = &aps.atom_props.iter().map(|a| a.resid).collect();
    let atom_names = &aps.atom_props.iter().map(|a| a.name.to_string()).collect();
    SMResult::new(
        atom_names,
        atom_res,
        residues,
        ndx_lig,
        &times,
        &times_ie,
        &coordinates,
        mutation,
        temperature,
        &elec_atom,
        &vdw_atom,
        &pb_atom,
        &sa_atom,
        &mm_ie,
    )
}

fn calc_mm(ndx_rec: &BTreeSet<usize>, ndx_lig: &BTreeSet<usize>, aps: &AtomProperties, coord: &ArrayView2<f64>,
            r_cutoff_sq: f64, coeff: &Coefficients, settings: &Settings, use_parallel: bool, use_mm_gpu: bool,
            ctx: &Option<&crate::gpu::GpuContext>) -> (Array1<f64>, Array1<f64>) {
    let n_atoms = aps.atom_props.len();

    // 预提取数据
    let rec_props: Vec<_> = ndx_rec.iter().map(|&i| {
        (i, aps.atom_props[i].charge, aps.atom_props[i].type_id,
        coord[[i, 0]], coord[[i, 1]], coord[[i, 2]])
    }).collect();

    let lig_props: Vec<_> = ndx_lig.iter().map(|&j| {
        (j, aps.atom_props[j].charge, aps.atom_props[j].type_id,
        coord[[j, 0]], coord[[j, 1]], coord[[j, 2]])
    }).collect();

    // GPU path when requested and the receptor x ligand product is large
    // enough to amortize the fixed per-call GPU cost; a missing/unsupported
    // GPU (or a failed launch) falls back to the CPU implementation below.
    let (mut de_elec, mut de_vdw) = if settings.use_gpu && use_mm_gpu {
        if let Some(ctx) = ctx {
            match crate::gpu::calc_mm_gpu(ctx, n_atoms, &rec_props, &lig_props,
                    &aps.c6, &aps.c12, r_cutoff_sq, settings.elec_screen, coeff.lambda_d) {
                Ok(result) => result,
                Err(e) => {
                    println!("GPU MM calculation failed ({}); recalculating on CPU.", e);
                    calc_mm_cpu(n_atoms, &rec_props, &lig_props, aps, coeff, settings, r_cutoff_sq, use_parallel)
                }
            }
        } else {
            calc_mm_cpu(n_atoms, &rec_props, &lig_props, aps, coeff, settings, r_cutoff_sq, use_parallel)
        }
    } else {
        calc_mm_cpu(n_atoms, &rec_props, &lig_props, aps, coeff, settings, r_cutoff_sq, use_parallel)
    };

    // 应用缩放因子
    let elec_scale = coeff.f / coeff.pdie / 2.0;
    let vdw_scale = 0.5;

    de_elec = de_elec * elec_scale;
    de_vdw = de_vdw * vdw_scale;

    (de_elec, de_vdw)
}

/// The fewest atoms of one segment of the parallel MM loops.  Each segment
/// keeps its own accumulator arrays and is merged into the result once, at
/// O(n_atoms); rayon goes on splitting down to single atoms, so without this
/// bound the merges cost O(N x n_atoms) again.  Segments of about two to four
/// times the thread count measured fastest on 4 and 16 threads.
fn mm_segment_min_len(n: usize) -> usize {
    (n / (4 * rayon::current_num_threads())).max(1)
}

/// The CPU implementation of the MM pairwise sums, returning the unscaled
/// per-atom electrostatic and van-der-Waals terms.
fn calc_mm_cpu(n_atoms: usize,
               rec_props: &[(usize, f64, usize, f64, f64, f64)],
               lig_props: &[(usize, f64, usize, f64, f64, f64)],
               aps: &AtomProperties, coeff: &Coefficients, settings: &Settings,
               r_cutoff_sq: f64, use_parallel: bool) -> (Array1<f64>, Array1<f64>) {
    let mut de_elec: Array1<f64> = Array1::zeros(n_atoms);
    let mut de_vdw: Array1<f64> = Array1::zeros(n_atoms);
    let a2nm = 1.0 / 10.0;

    if use_parallel {
        // 并行版本：每一段连续的受体原子共用一组累加数组（fold），各段算完再
        // 相加。原先每个受体原子各分配一对 n_atoms 向量再逐个相加，总量是
        // O(N_rec × N_atoms)，配体小的时候反而比串行慢。
        // 段长要有下限：rayon 默认会把任务一直拆到单个原子，段一多，每段
        // 合并一次 O(N_atoms) 的开销又回来了。
        let zero = || (vec![0.0; n_atoms], vec![0.0; n_atoms]);
        let (par_elec, par_vdw): (Vec<f64>, Vec<f64>) = rec_props.par_iter()
            .with_min_len(mm_segment_min_len(rec_props.len()))
            .fold(zero, |(mut acc_elec, mut acc_vdw), &(i, qi, ci, xi, yi, zi)| {
                for &(j, qj, cj, xj, yj, zj) in lig_props {
                    let dx = xi - xj;
                    let dy = yi - yj;
                    let dz = zi - zj;
                    let r_sq = dx * dx + dy * dy + dz * dz;
                    
                    if r_sq <= r_cutoff_sq {
                        let r = r_sq.sqrt() * a2nm;
                        let r_inv = 1.0 / r;
                        
                        let e_elec = qi * qj * r_inv * coefficients::screening_method(r, coeff, settings.elec_screen);
                        let r6_inv = r_inv.powi(6);
                        let e_vdw = (aps.c12[[ci, cj]] * r6_inv - aps.c6[[ci, cj]]) * r6_inv;
                        
                        acc_elec[i] += e_elec;
                        acc_elec[j] += e_elec;
                        acc_vdw[i] += e_vdw;
                        acc_vdw[j] += e_vdw;
                    }
                }
                (acc_elec, acc_vdw)
            })
            .reduce(zero,
                    |(mut acc_elec, mut acc_vdw), (elec, vdw)| {
                        for i in 0..n_atoms {
                            acc_elec[i] += elec[i];
                            acc_vdw[i] += vdw[i];
                        }
                        (acc_elec, acc_vdw)
                    });
        
        de_elec = Array1::from_vec(par_elec);
        de_vdw = Array1::from_vec(par_vdw);
    } else {
        // 串行版本
        for &(i, qi, ci, xi, yi, zi) in rec_props {
            for &(j, qj, cj, xj, yj, zj) in lig_props {
                let dx = xi - xj;
                let dy = yi - yj;
                let dz = zi - zj;
                let r_sq = dx * dx + dy * dy + dz * dz;
                
                if r_sq <= r_cutoff_sq {
                    let r = r_sq.sqrt() * a2nm;
                    let r_inv = 1.0 / r;
                    
                    let e_elec = qi * qj * r_inv * coefficients::screening_method(r, coeff, settings.elec_screen);
                    let r6_inv = r_inv.powi(6);
                    let e_vdw = (aps.c12[[ci, cj]] * r6_inv - aps.c6[[ci, cj]]) * r6_inv;
                    
                    de_elec[i] += e_elec;
                    de_elec[j] += e_elec;
                    de_vdw[i] += e_vdw;
                    de_vdw[j] += e_vdw;
                }
            }
        }
    }
    
    // Scaling to physical units happens in the caller for both paths.
    (de_elec, de_vdw)
}

/// MM self-interaction of one group (used when no ligand is present): every
/// atom of `ndx_rec` against all other atoms of the same set, aggregated into
/// per-atom electrostatic and van-der-Waals rows and scaled exactly like
/// [`calc_mm`].  The self pair and the bonded exclusions of the run input
/// (1-2/1-3 for the usual `nrexcl = 3`) are skipped; the explicit `[ pairs ]`
/// (1-4) interactions are evaluated on top with their own Lennard-Jones
/// parameters and electrostatic scaling (`fudgeQQ`), matching what the
/// GROMACS non-bonded force would compute for the group.
fn calc_mm_self(ndx_rec: &BTreeSet<usize>, aps: &AtomProperties, coord: &ArrayView2<f64>,
                r_cutoff_sq: f64, coeff: &Coefficients, settings: &Settings, use_parallel: bool, use_mm_gpu: bool,
                ctx: &Option<&crate::gpu::GpuContext>) -> (Array1<f64>, Array1<f64>) {
    let n_atoms = aps.atom_props.len();

    // 预提取数据；self_props 的顺序即组内局部编号。
    let self_props: Vec<_> = ndx_rec.iter().map(|&i| {
        (i, aps.atom_props[i].charge, aps.atom_props[i].type_id,
        coord[[i, 0]], coord[[i, 1]], coord[[i, 2]])
    }).collect();

    // 组内局部编号映射。
    let local: HashMap<usize, u32> = self_props.iter().enumerate()
        .map(|(li, &(gid, ..))| (gid, li as u32)).collect();

    // 排除对（1-2/1-3），规范化为 (小, 大) 的局部编号。
    let mut excluded: HashSet<(u32, u32)> = HashSet::new();
    for &(gid, ..) in &self_props {
        if let Some(list) = aps.exclusions.get(gid) {
            for &other in list {
                if let Some(&lo) = local.get(&other) {
                    let li = local[&gid];
                    if li != lo {
                        excluded.insert(if li < lo { (li, lo) } else { (lo, li) });
                    }
                }
            }
        }
    }

    // 1-4 对：组内两端都在的 [ pairs ] 项，带各自的 LJ 参数与静电缩放；
    // 它们同样从通用的对循环里排除，能量在后面单独累加。
    let mut pairs14: Vec<(u32, u32, usize, usize, f64, f64, f64)> = Vec::new();
    for p in &aps.pairs14 {
        if let (Some(&li), Some(&lj)) = (local.get(&p.ai), local.get(&p.aj)) {
            if li == lj {
                continue;
            }
            let fudge = p.fudge_qq.unwrap_or(aps.fudge_qq);
            pairs14.push((li, lj, p.ai, p.aj, p.c6, p.c12, fudge));
            excluded.insert(if li < lj { (li, lj) } else { (lj, li) });
        }
    }

    // 排除表 CSR（每原子的升序局部编号列表），GPU 与 CPU 的对循环共用。
    let mut excl_by_atom: Vec<Vec<u32>> = vec![Vec::new(); self_props.len()];
    for &(a, b) in &excluded {
        excl_by_atom[a as usize].push(b);
        excl_by_atom[b as usize].push(a);
    }
    for list in &mut excl_by_atom {
        list.sort_unstable();
    }
    let mut excl_offsets = vec![0u32; self_props.len() + 1];
    let mut excl_list: Vec<u32> = Vec::with_capacity(excluded.len() * 2);
    for (li, list) in excl_by_atom.iter().enumerate() {
        excl_list.extend_from_slice(list);
        excl_offsets[li + 1] = excl_list.len() as u32;
    }

    // GPU path when requested and the group is large enough for the kernel
    // to amortize the fixed per-call GPU cost; a missing/unsupported GPU (or
    // a failed launch) falls back to the CPU implementation below.
    let (mut de_elec, mut de_vdw) = if settings.use_gpu && use_mm_gpu {
        if let Some(ctx) = ctx {
            match crate::gpu::calc_mm_self_gpu(ctx, n_atoms, &self_props,
                    &aps.c6, &aps.c12, r_cutoff_sq, settings.elec_screen, coeff.lambda_d,
                    &excl_offsets, &excl_list) {
                Ok(result) => result,
                Err(e) => {
                    println!("GPU self MM calculation failed ({}); recalculating on CPU.", e);
                    calc_mm_self_cpu(n_atoms, &self_props, &excl_offsets, &excl_list,
                                     aps, coeff, settings, r_cutoff_sq, use_parallel)
                }
            }
        } else {
            calc_mm_self_cpu(n_atoms, &self_props, &excl_offsets, &excl_list,
                             aps, coeff, settings, r_cutoff_sq, use_parallel)
        }
    } else {
        calc_mm_self_cpu(n_atoms, &self_props, &excl_offsets, &excl_list,
                         aps, coeff, settings, r_cutoff_sq, use_parallel)
    };

    // 1-4 对：用 [ pairs ] 自带的参数显式计算。静电乘以逐对的缩放因子
    // （无逐对值时用 fudgeQQ），LJ 用参数表中的 c6/c12；这两个量 grompp
    // 生成时已按力场定义解析好。1-4 对不受距离截断影响（它就是该对的
    // 非键相互作用本身）。
    let a2nm = 1.0 / 10.0;
    for &(li, lj, gi, gj, c6_pair, c12_pair, fudge) in &pairs14 {
        let (_, qi, _, xi, yi, zi) = self_props[li as usize];
        let (_, qj, _, xj, yj, zj) = self_props[lj as usize];
        let dx = xi - xj;
        let dy = yi - yj;
        let dz = zi - zj;
        let r_sq = dx * dx + dy * dy + dz * dz;
        let r = r_sq.sqrt() * a2nm;
        let r_inv = 1.0 / r;

        let e_elec = fudge * qi * qj * r_inv * coefficients::screening_method(r, coeff, settings.elec_screen);
        let r6_inv = r_inv.powi(6);
        let e_vdw = (c12_pair * r6_inv - c6_pair) * r6_inv;

        de_elec[gi] += e_elec;
        de_elec[gj] += e_elec;
        de_vdw[gi] += e_vdw;
        de_vdw[gj] += e_vdw;
    }

    // 应用与calc_mm相同的缩放因子（每对相互作用出现在两个原子的行中）
    let elec_scale = coeff.f / coeff.pdie / 2.0;
    let vdw_scale = 0.5;

    de_elec = de_elec * elec_scale;
    de_vdw = de_vdw * vdw_scale;

    (de_elec, de_vdw)
}

/// The CPU implementation of the self-interaction MM sums, returning the
/// unscaled per-atom electrostatic and van-der-Waals terms.  Bonded
/// exclusions are skipped with the same per-atom merge walk the GPU kernel
/// uses; the explicit `[ pairs ]` (1-4) energy is added by the caller.
fn calc_mm_self_cpu(n_atoms: usize,
                    self_props: &[(usize, f64, usize, f64, f64, f64)],
                    excl_offsets: &[u32], excl_list: &[u32],
                    aps: &AtomProperties, coeff: &Coefficients, settings: &Settings,
                    r_cutoff_sq: f64, use_parallel: bool) -> (Array1<f64>, Array1<f64>) {
    let mut de_elec: Array1<f64> = Array1::zeros(n_atoms);
    let mut de_vdw: Array1<f64> = Array1::zeros(n_atoms);
    let a2nm = 1.0 / 10.0;

    if use_parallel {
        // 并行版本：同 calc_mm_cpu，每一段连续的原子共用一组累加数组，段长
        // 同样有下限。
        let zero = || (vec![0.0; n_atoms], vec![0.0; n_atoms]);
        let (par_elec, par_vdw): (Vec<f64>, Vec<f64>) = self_props.par_iter().enumerate()
            .with_min_len(mm_segment_min_len(self_props.len()))
            .fold(zero, |(mut acc_elec, mut acc_vdw), (li, &(i, qi, ci, xi, yi, zi))| {
                let mut ex = excl_offsets[li];
                let ex_end = excl_offsets[li + 1];

                for (lj, &(_, qj, cj, xj, yj, zj)) in self_props.iter().enumerate() {
                    if lj == li {
                        continue;
                    }
                    if ex < ex_end && excl_list[ex as usize] == lj as u32 {
                        ex += 1;
                        continue;
                    }
                    let dx = xi - xj;
                    let dy = yi - yj;
                    let dz = zi - zj;
                    let r_sq = dx * dx + dy * dy + dz * dz;

                    if r_sq <= r_cutoff_sq {
                        let r = r_sq.sqrt() * a2nm;
                        let r_inv = 1.0 / r;

                        let e_elec = qi * qj * r_inv * coefficients::screening_method(r, coeff, settings.elec_screen);
                        let r6_inv = r_inv.powi(6);
                        let e_vdw = (aps.c12[[ci, cj]] * r6_inv - aps.c6[[ci, cj]]) * r6_inv;

                        acc_elec[i] += e_elec;
                        acc_vdw[i] += e_vdw;
                    }
                }

                (acc_elec, acc_vdw)
            })
            .reduce(zero,
                    |(mut acc_elec, mut acc_vdw), (elec, vdw)| {
                        for i in 0..n_atoms {
                            acc_elec[i] += elec[i];
                            acc_vdw[i] += vdw[i];
                        }
                        (acc_elec, acc_vdw)
                    });

        de_elec = Array1::from_vec(par_elec);
        de_vdw = Array1::from_vec(par_vdw);
    } else {
        // 串行版本
        for (li, &(i, qi, ci, xi, yi, zi)) in self_props.iter().enumerate() {
            let mut ex = excl_offsets[li];
            let ex_end = excl_offsets[li + 1];
            for (lj, &(_, qj, cj, xj, yj, zj)) in self_props.iter().enumerate() {
                if lj == li {
                    continue;
                }
                if ex < ex_end && excl_list[ex as usize] == lj as u32 {
                    ex += 1;
                    continue;
                }
                let dx = xi - xj;
                let dy = yi - yj;
                let dz = zi - zj;
                let r_sq = dx * dx + dy * dy + dz * dz;

                if r_sq <= r_cutoff_sq {
                    let r = r_sq.sqrt() * a2nm;
                    let r_inv = 1.0 / r;

                    let e_elec = qi * qj * r_inv * coefficients::screening_method(r, coeff, settings.elec_screen);
                    let r6_inv = r_inv.powi(6);
                    let e_vdw = (aps.c12[[ci, cj]] * r6_inv - aps.c6[[ci, cj]]) * r6_inv;

                    de_elec[i] += e_elec;
                    de_vdw[i] += e_vdw;
                }
            }
        }
    }

    // Scaling to physical units happens in the caller for both paths.
    (de_elec, de_vdw)
}

fn calc_pbsa(coord: &ArrayView2<f64>, times: &Vec<f64>,
            ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>, cur_frm: usize, sys_name: &str, temp_dir: &PathBuf,
            aps: &AtomProperties, pbe_set: &PBESet, pba_set: &PBASet, settings: &Settings,
            fixed_boxes: Option<&MeshBoxes>) -> Option<(Array1<f64>, Array1<f64>)> {
    if settings.calc_pbsa {
        let (f_name, input_text, mem_mols) = prepare_pbsa_frame(coord, times, cur_frm,
                ndx_rec, ndx_lig, sys_name, temp_dir, aps, pbe_set, pba_set, settings, fixed_boxes);
        solve_prepared_pbsa(cur_frm, times, &f_name, &input_text, &mem_mols,
                temp_dir, aps, ndx_rec, ndx_lig, pba_set, settings)
    } else {
        Some((Array1::zeros(aps.atom_props.len()), Array1::zeros(aps.atom_props.len())))
    }
}

/// A frame's PB/SA input, fully assembled in memory: the APBS input text, its
/// file name stem and the complex/receptor/ligand molecule lists the input
/// refers to as `mol 1/2/3`.
type PreparedPbsa = (String, String, MemMols);

/// Assembles one frame's APBS input and molecule lists in memory (the "read
/// the frame's structure" step).  In debug mode the PQR files and the input
/// text are additionally written next to the intermediate files.
fn prepare_pbsa_frame(coord: &ArrayView2<f64>, times: &Vec<f64>, cur_frm: usize,
                      ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                      sys_name: &str, temp_dir: &PathBuf, aps: &AtomProperties,
                      pbe_set: &PBESet, pba_set: &PBASet, settings: &Settings,
                      fixed_boxes: Option<&MeshBoxes>) -> PreparedPbsa {
    // the default gamma parameter for apbs calculation is set to 1, in order to directly obtain the surface area
    // then the SA energy term is subsequently calculated
    let f_name = format!("{}_{}ns", sys_name, times[cur_frm]);
    // Assemble the APBS input and the molecule lists in memory; the PQR
    // files are only written (and the input text saved next to them) when
    // debug mode keeps intermediate files for inspection.
    let atom_radius: Array1<f64> = Array1::from_iter(aps.atom_props.iter().map(|a| a.radius));
    let input_text = build_apbs_input_text(ndx_rec, ndx_lig, coord,
            &atom_radius, pbe_set, pba_set, &f_name, settings, fixed_boxes);
    let mem_mols = build_molecules(aps, coord, ndx_rec, ndx_lig);
    if settings.debug_mode {
        prepare_pqr(cur_frm, &times, &temp_dir, sys_name, coord, &ndx_rec, ndx_lig, aps);
        let apbs_input = temp_dir.join(format!("{}.apbs", f_name));
        fs::write(&apbs_input, &input_text).expect("Failed to write apbs input file.");
    }
    (f_name, input_text, mem_mols)
}

/// Runs the in-process APBS solver for a frame prepared by
/// [`prepare_pbsa_frame`] and reduces the raw calculation results to the
/// per-atom PB and SA terms.  `None` means the frame failed and counts as
/// zero.
fn solve_prepared_pbsa(cur_frm: usize, times: &Vec<f64>, f_name: &str, input_text: &str,
                       mem_mols: &MemMols, temp_dir: &PathBuf, aps: &AtomProperties,
                       ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                       pba_set: &PBASet, settings: &Settings) -> Option<(Array1<f64>, Array1<f64>)> {
    // solve the PB/SA calculations in-process with the built-in APBS
    // solver (apbs-rs), no external process is spawned.
    let solver_run = match apbs_runner::run_apbs_in_process_text(input_text, mem_mols) {
        Ok(run) => run,
        Err(e) => {
            println!("PBSA calculation failed at {} ns: {}", times[cur_frm], e);
            return None;
        }
    };
    if settings.debug_mode {
        let mut outfile = File::create(temp_dir.join(format!("{}.out", f_name)))
            .expect("Failed to create output file.");
        outfile.write_all(solver_run.log.as_bytes()).expect("Failed to write apbs output.");
    };

    let apbs_results = ApbsResults::from_solver_run(&solver_run);
    let com_pb_sol = apbs_results.com_pb_sol;
    let com_pb_vac = apbs_results.com_pb_vac;
    let rec_pb_sol = apbs_results.rec_pb_sol;
    let rec_pb_vac = apbs_results.rec_pb_vac;
    let lig_pb_sol = apbs_results.lig_pb_sol;
    let lig_pb_vac = apbs_results.lig_pb_vac;
    let com_sa = apbs_results.com_sa;
    let rec_sa = apbs_results.rec_sa;
    let lig_sa = apbs_results.lig_sa;

    // The SA term is the AMBER-style nonpolar contribution
    //   E_np = gamma * SASA + beta,
    // with gamma = surften (kJ/mol/A^2) and beta = surfoff (kJ/mol, the
    // `bconc` config field).  Beta is a per-molecule offset, so in the
    // per-atom decomposition it is spread evenly over the molecule's atoms
    // — adding it in full to every atom used to inflate the SA sum by
    // N * beta (thousands of kJ/mol for a protein).
    let sa_terms = |areas: &Vec<f64>| -> Vec<f64> {
        let offset = pba_set.bconc / (areas.len().max(1) as f64);
        areas.par_iter().map(|&sa| pba_set.gamma * sa + offset).collect()
    };
    let com_pb: Array1<f64> = Array1::from_vec(com_pb_sol) - Array1::from_vec(com_pb_vac);
    let com_sa: Array1<f64> = Array1::from_vec(sa_terms(&com_sa));
    let mut rec_pb: Array1<f64> = Array1::from_vec(rec_pb_sol) - Array1::from_vec(rec_pb_vac);
    let mut rec_sa: Array1<f64> = Array1::from_vec(sa_terms(&rec_sa));
    let mut lig_pb: Array1<f64> = Array1::from_vec(lig_pb_sol) - Array1::from_vec(lig_pb_vac);
    let mut lig_sa: Array1<f64> = Array1::from_vec(sa_terms(&lig_sa));

    let (pb, sa) = if let Some(ndx_lig) = ndx_lig {
        if ndx_rec.iter().min() < ndx_lig.iter().min() {
            rec_pb.append(Axis(0), lig_pb.view()).unwrap();
            rec_sa.append(Axis(0), lig_sa.view()).unwrap();
            (com_pb - rec_pb, com_sa - rec_sa)
        } else {
            lig_pb.append(Axis(0), rec_pb.view()).unwrap();
            lig_sa.append(Axis(0), rec_sa.view()).unwrap();
            (com_pb - lig_pb, com_sa - lig_sa)
        }
    } else {
        (rec_pb, rec_sa)
    };
    if pb.len() != aps.atom_props.len() || sa.len() != aps.atom_props.len() {
        println!("Warning: The number of PB/SA values does not match the number of atoms. \
            This may indicate an issue with the in-process APBS solver results.");
        return None;
    }
    Some((pb, sa))
}

/// Prints a prominent report of the frames whose PB/SA solve failed.
///
/// `exit_on_error` already decided to continue when this runs: the frames
/// are counted as zero, which is honest only if it is impossible to miss.
fn report_failed_pb_frames(failed_ns: &[f64], total: usize) {
    eprintln!();
    eprintln!("========================================================================");
    eprintln!("WARNING: PB/SA failed for {} of {} frames.", failed_ns.len(), total);
    eprintln!("Those frames are counted with zero PB/SA energy, so the PB/SA terms");
    eprintln!("and the average binding energy are NOT reliable.");
    let shown = failed_ns.iter().take(10)
        .map(|t| format!("{t}"))
        .collect::<Vec<_>>()
        .join(", ");
    if failed_ns.len() > 10 {
        eprintln!("Failed frames (ns): {} ... ({} more)", shown, failed_ns.len() - 10);
    } else {
        eprintln!("Failed frames (ns): {}", shown);
    }
    eprintln!("Set `exit_on_error = \"y\"` in settings.ini to stop instead.");
    eprintln!("========================================================================");
    eprintln!();
}

#[derive(Default)]
struct ApbsResults {
    com_pb_sol: Vec<f64>,
    com_pb_vac: Vec<f64>,
    rec_pb_sol: Vec<f64>,
    rec_pb_vac: Vec<f64>,
    lig_pb_sol: Vec<f64>,
    lig_pb_vac: Vec<f64>,
    com_sa: Vec<f64>,
    rec_sa: Vec<f64>,
    lig_sa: Vec<f64>,
}

impl ApbsResults {
    /// Bucket in-memory solver results into the per-complex PB/SA vectors.
    fn from_solver_run(run: &SolverRun) -> ApbsResults {
        let mut results = ApbsResults::default();
        for calc in &run.calcs {
            match calc.kind {
                SolverCalcKind::Elec => {
                    if calc.name.ends_with("com_SOL") {
                        results.com_pb_sol.extend_from_slice(&calc.per_atom);
                    } else if calc.name.ends_with("com_VAC") {
                        results.com_pb_vac.extend_from_slice(&calc.per_atom);
                    } else if calc.name.ends_with("rec_SOL") {
                        results.rec_pb_sol.extend_from_slice(&calc.per_atom);
                    } else if calc.name.ends_with("rec_VAC") {
                        results.rec_pb_vac.extend_from_slice(&calc.per_atom);
                    } else if calc.name.ends_with("lig_SOL") {
                        results.lig_pb_sol.extend_from_slice(&calc.per_atom);
                    } else if calc.name.ends_with("lig_VAC") {
                        results.lig_pb_vac.extend_from_slice(&calc.per_atom);
                    }
                }
                SolverCalcKind::Apolar => {
                    if calc.name.ends_with("com_SAS") {
                        results.com_sa.extend_from_slice(&calc.per_atom);
                    } else if calc.name.ends_with("rec_SAS") {
                        results.rec_sa.extend_from_slice(&calc.per_atom);
                    } else if calc.name.ends_with("lig_SAS") {
                        results.lig_sa.extend_from_slice(&calc.per_atom);
                    }
                }
            }
        }
        results
    }
}

fn transform_coordinate(base: &Array1<f64>, origin: &Array1<f64>, target_length: f64) -> Array1<f64> {
    let v_ch: Array1<f64> = origin - base;
    let cur_len = v_ch.iter().map(|d| d.powi(2)).sum::<f64>().sqrt();
    let lambda = target_length / cur_len;
    let new_v_ch: Array1<f64> = Array1::from_iter(v_ch.iter().map(|r| r * lambda));
    return base + new_v_ch
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::apbs_runner::{SolverCalcResult, SolverRun};

    #[test]
    fn bucket_solver_results_by_calc_name() {
        let run = SolverRun {
            calcs: vec![
                SolverCalcResult {
                    name: "sys_com_SOL".to_string(),
                    kind: SolverCalcKind::Elec,
                    per_atom: vec![11.0, 22.0],
                },
                SolverCalcResult {
                    name: "sys_com_VAC".to_string(),
                    kind: SolverCalcKind::Elec,
                    per_atom: vec![9.9, 8.8],
                },
                SolverCalcResult {
                    name: "sys_rec_SOL".to_string(),
                    kind: SolverCalcKind::Elec,
                    per_atom: vec![3.3],
                },
                SolverCalcResult {
                    name: "sys_rec_VAC".to_string(),
                    kind: SolverCalcKind::Elec,
                    per_atom: vec![2.2],
                },
                SolverCalcResult {
                    name: "sys_lig_SOL".to_string(),
                    kind: SolverCalcKind::Elec,
                    per_atom: vec![50.0],
                },
                SolverCalcResult {
                    name: "sys_lig_VAC".to_string(),
                    kind: SolverCalcKind::Elec,
                    per_atom: vec![7.7],
                },
                SolverCalcResult {
                    name: "sys_com_SAS".to_string(),
                    kind: SolverCalcKind::Apolar,
                    per_atom: vec![44.0, 45.0],
                },
                SolverCalcResult {
                    name: "sys_rec_SAS".to_string(),
                    kind: SolverCalcKind::Apolar,
                    per_atom: vec![6.6],
                },
                SolverCalcResult {
                    name: "sys_lig_SAS".to_string(),
                    kind: SolverCalcKind::Apolar,
                    per_atom: vec![7.7],
                },
            ],
            log: String::new(),
        };
        let r = ApbsResults::from_solver_run(&run);
        assert_eq!(r.com_pb_sol, vec![11.0, 22.0]);
        assert_eq!(r.com_pb_vac, vec![9.9, 8.8]);
        assert_eq!(r.rec_pb_sol, vec![3.3]);
        assert_eq!(r.rec_pb_vac, vec![2.2]);
        assert_eq!(r.lig_pb_sol, vec![50.0]);
        assert_eq!(r.lig_pb_vac, vec![7.7]);
        assert_eq!(r.com_sa, vec![44.0, 45.0]);
        assert_eq!(r.rec_sa, vec![6.6]);
        assert_eq!(r.lig_sa, vec![7.7]);
    }

    /// The GPU mode solves a whole batch of frames on concurrent worker
    /// threads.  The PB terms of a frame must not depend on whether the frame
    /// was solved sequentially or concurrently with the other frames of its
    /// batch.  (SA terms are not compared: the APOLAR path has a pre-existing
    /// concurrency flake, see prepare_apbs::sas_concurrency_detector.)
    #[test]
    fn batched_concurrent_pb_matches_sequential_solving() {
        let mut aps = aps_from_atoms(&[("CA", "ALA"), ("CB", "ALA"), ("OW", "SOL")], 0);
        aps.atom_props[0].charge = 0.4;
        aps.atom_props[1].charge = -0.2;
        aps.atom_props[2].charge = -0.2;
        let ndx_rec: BTreeSet<usize> = [0usize, 1].into_iter().collect();
        let ndx_lig: Option<BTreeSet<usize>> = Some([2usize].into_iter().collect());
        let pbe_set = PBESet::new(298.15);
        let pba_set = PBASet::new(298.15);
        let settings = Settings::new();
        let temp_dir = std::env::temp_dir();

        // Three slightly displaced frames, like consecutive trajectory frames.
        let frames: Vec<Array2<f64>> = (0..3).map(|f| {
            Array2::from_shape_vec((3, 3), vec![
                0.1 * f as f64, 0.0, 0.0,  4.1, 0.0, 0.0,  9.0 + 0.1 * f as f64, 0.0, 0.0,
            ]).unwrap()
        }).collect();
        let times: Vec<f64> = (0..3).map(|f| f as f64 * 0.1).collect();

        // Read every frame's structure up front, like the GPU batch path does.
        let prepared: Vec<PreparedPbsa> = frames.iter().enumerate().map(|(f, coord)| {
            prepare_pbsa_frame(&coord.view(), &times, f, &ndx_rec, &ndx_lig,
                               "batchchk", &temp_dir, &aps, &pbe_set, &pba_set, &settings, None)
        }).collect();

        // Sequential reference.
        let (aps_r, ndx_rec_r, ndx_lig_r, pba_set_r, settings_r, temp_dir_r, times_r) =
            (&aps, &ndx_rec, &ndx_lig, &pba_set, &settings, &temp_dir, &times);
        let sequential: Vec<Array1<f64>> = prepared.iter().enumerate()
            .map(|(f, (f_name, text, mols))| {
                solve_prepared_pbsa(f, times_r, f_name, text, mols, temp_dir_r, aps_r,
                                    ndx_rec_r, ndx_lig_r, pba_set_r, settings_r)
                    .expect("sequential solve failed").0
            }).collect();

        // All frames of the batch at the same time.
        let concurrent: Vec<Array1<f64>> = std::thread::scope(|scope| {
            let handles: Vec<_> = prepared.iter().enumerate()
                .map(|(f, (f_name, text, mols))| {
                    scope.spawn(move || {
                        solve_prepared_pbsa(f, times_r, f_name, text, mols, temp_dir_r, aps_r,
                                            ndx_rec_r, ndx_lig_r, pba_set_r, settings_r)
                            .expect("concurrent solve failed").0
                    })
                }).collect();
            handles.into_iter().map(|h| h.join().expect("worker panicked")).collect()
        });

        for (f, (seq, par)) in sequential.into_iter().zip(concurrent).enumerate() {
            assert_eq!(seq.len(), par.len());
            for (i, (&a, &b)) in seq.iter().zip(par.iter()).enumerate() {
                let tol = 1e-5_f64.max(a.abs() * 1e-4);
                assert!(
                    (a - b).abs() <= tol,
                    "frame {f} atom {i}: sequential {a:.6e} vs concurrent {b:.6e}"
                );
            }
        }
    }

    /// The SA offset beta (the `bconc` field) is a per-molecule constant of
    /// E_np = gamma * SASA + beta: it must enter the SA sum exactly once per
    /// molecule, spread evenly over the atoms.  Adding it in full to every
    /// atom inflated the SA of a protein by N * beta.
    #[test]
    fn sa_offset_enters_once_per_molecule() {
        let mut aps = aps_from_atoms(&[("CA", "ALA"), ("CB", "ALA"), ("OW", "SOL")], 0);
        aps.atom_props[0].charge = 0.4;
        aps.atom_props[1].charge = -0.2;
        aps.atom_props[2].charge = -0.2;
        // Solvation-only: all three atoms form the receptor, so the SA sum
        // is that one molecule's gamma * SASA + beta.
        let ndx_rec: BTreeSet<usize> = (0..3).collect();
        let ndx_lig: Option<BTreeSet<usize>> = None;
        let pbe_set = PBESet::new(298.15);
        let settings = Settings::new();
        let temp_dir = std::env::temp_dir();
        let coord = Array2::from_shape_vec((3, 3), vec![
            0.0, 0.0, 0.0,  4.1, 0.0, 0.0,  9.0, 0.0, 0.0,
        ]).unwrap();
        let times = vec![0.0];

        let sa_sum = |beta: f64| -> (f64, Array1<f64>) {
            let mut pba_set = PBASet::new(298.15);
            pba_set.bconc = beta;
            let (f_name, text, mols) = prepare_pbsa_frame(&coord.view(), &times, 0,
                &ndx_rec, &ndx_lig, "saoff", &temp_dir, &aps, &pbe_set, &pba_set,
                &settings, None);
            let (_pb, sa) = solve_prepared_pbsa(0, &times, &f_name, &text, &mols,
                &temp_dir, &aps, &ndx_rec, &ndx_lig, &pba_set, &settings)
                .expect("solve failed");
            (sa.sum(), sa)
        };

        let beta = 3.84982;
        let (sum0, sa0) = sa_sum(0.0);
        let (sum_b, sa_b) = sa_sum(beta);

        // The offset shifts the molecule's SA by exactly beta — not by
        // N * beta.
        assert!((sum_b - sum0 - beta).abs() < 1e-9,
            "offset must enter once per molecule: sum(beta) - sum(0) = {} (beta = {beta})",
            sum_b - sum0);
        // And it is spread evenly over the atoms.
        let per_atom = beta / 3.0;
        for i in 0..3 {
            assert!((sa_b[i] - sa0[i] - per_atom).abs() < 1e-9,
                "atom {i} carries beta/N: {} vs {per_atom}", sa_b[i] - sa0[i]);
        }
        // gamma * SASA alone stays physical for three exposed atoms.
        assert!(sum0 > 0.0 && sum0 < 50.0, "gamma * SASA of 3 atoms: {sum0}");
    }

    fn aps_from_atoms(atoms: &[(&str, &str)], resid: usize) -> AtomProperties {
        AtomProperties {
            c6: Array2::zeros((0, 0)),
            c12: Array2::zeros((0, 0)),
            at_map: HashMap::new(),
            radius_type: "mBondi".to_string(),
            atom_props: atoms
                .iter()
                .enumerate()
                .map(|(i, &(name, resname))| AtomProperty {
                    charge: 0.0,
                    radius: 1.4,
                    type_id: 0,
                    id: i,
                    name: name.to_string(),
                    at_type: "C".to_string(),
                    resname: resname.to_string(),
                    resid,
                })
                .collect(),
            exclusions: Vec::new(),
            pairs14: Vec::new(),
            fudge_qq: 1.0,
        }
    }

    /// `ala_mutate` keeps the backbone and CB, renames the side-chain gamma
    /// atom to HB3 with its coordinate rebuilt along CB -> Xg at 1.09 A, and
    /// deletes the rest of the side chain — on a per-atom subset, leaving
    /// every other frame coordinate untouched.
    #[test]
    fn ala_mutate_leu_rebuilds_hb_and_drops_rest_of_sidechain() {
        let aps = aps_from_atoms(
            &[("N", "LEU"), ("CA", "LEU"), ("C", "LEU"), ("O", "LEU"),
              ("CB", "LEU"), ("CG", "LEU"), ("CD1", "LEU")],
            0,
        );
        // Two frames; CB -> CG is 1.54 A along +z in both.
        let coordinates = Array3::from_shape_vec(
            (2, 7, 3),
            vec![
                0.0, 0.0, 0.0,  0.0, 0.0, 0.5,  0.0, 0.0, 1.0,  0.0, 0.0, 1.5,
                0.0, 0.0, 2.0,  0.0, 0.0, 3.54, 1.0, 0.0, 3.54,
                1.0, 2.0, 3.0,  1.0, 2.0, 3.5,  1.0, 2.0, 4.0,  1.0, 2.0, 4.5,
                1.0, 2.0, 5.0,  1.0, 2.0, 6.54, 2.0, 2.0, 6.54,
            ],
        )
        .unwrap();
        let exclude_list = ["N", "CA", "C", "O", "CB", "H", "HA", "HB1", "HB2"];
        let asr = Residue { id: 0, name: "LEU".to_string(), nr: 1 };
        let ndx_rec: BTreeSet<usize> = (0..7).collect();

        let (new_coordinates, new_aps, new_ndx_rec, new_ndx_lig) =
            ala_mutate(&aps, &asr, &exclude_list, &coordinates, &ndx_rec, &None);

        // CD1 is gone; CG survives as the new HB3.
        assert_eq!(new_coordinates.dim(), (2, 6, 3));
        let names: Vec<&str> = new_aps.atom_props.iter().map(|a| a.name.as_str()).collect();
        assert_eq!(names, ["N", "CA", "C", "O", "CB", "CG"]);
        assert_eq!(new_aps.atom_props.iter().map(|a| a.id).collect::<Vec<_>>(), (0..6).collect::<Vec<_>>());
        assert_eq!(new_ndx_rec, (0..6).collect::<BTreeSet<usize>>());
        assert_eq!(new_ndx_lig, None);

        // Backbone and CB coordinates are untouched and in the expected slots.
        for layer in 0..2 {
            for atom in 0..5 {
                for d in 0..3 {
                    assert_eq!(
                        new_coordinates[[layer, atom, d]],
                        coordinates[[layer, atom, d]],
                        "frame {layer} atom {atom} coord {d}"
                    );
                }
            }
        }
        // The new HB sits 1.09 A from CB along the old CB -> CG direction.
        for layer in 0..coordinates.shape()[0] {
            let cb = new_coordinates.slice(s![layer, 4, ..]);
            let hb = new_coordinates.slice(s![layer, 5, ..]);
            let dist: f64 = (0..3usize).map(|d| (hb[d] - cb[d]).powi(2)).sum::<f64>().sqrt();
            assert!((dist - 1.09).abs() < 1e-12, "frame {layer}: |HB-CB| = {dist}");
            let cg_old = coordinates.slice(s![layer, 5, ..]);
            let dot: f64 = (0..3usize)
                .map(|d| (hb[d] - cb[d]) * (cg_old[d] - cb[d]))
                .sum();
            assert!(
                dot > 0.0,
                "frame {layer}: HB must lie on the CB -> CG ray"
            );
        }
    }

    /// Proline keeps both ring atoms: CG becomes HB3 (along CB -> CG) and CD
    /// becomes H (along N -> CD).
    #[test]
    fn ala_mutate_pro_rebuilds_both_ring_hydrogens() {
        let aps = aps_from_atoms(
            &[("N", "PRO"), ("CA", "PRO"), ("C", "PRO"), ("O", "PRO"),
              ("CB", "PRO"), ("CG", "PRO"), ("CD", "PRO")],
            0,
        );
        let coordinates = Array3::from_shape_vec(
            (1, 7, 3),
            vec![
                0.0, 0.0, 0.0,  0.0, 0.0, 0.5,  0.0, 0.0, 1.0,  0.0, 0.0, 1.5,
                1.0, 0.0, 0.0,  1.0, 0.0, 1.54, 0.0, 0.0, 1.5,
            ],
        )
        .unwrap();
        let exclude_list = ["N", "CA", "C", "O", "CB", "H", "HA", "HB1", "HB2"];
        let asr = Residue { id: 0, name: "PRO".to_string(), nr: 1 };
        let ndx_rec: BTreeSet<usize> = (0..7).collect();

        let (new_coordinates, _new_aps, _, _) =
            ala_mutate(&aps, &asr, &exclude_list, &coordinates, &ndx_rec, &None);

        // Nothing is deleted: both ring atoms turn into hydrogens.
        assert_eq!(new_coordinates.dim(), (1, 7, 3));
        // HB3: 1.09 A from CB along the old CB -> CG direction ([1, 0, 1.09]).
        for d in 0..3 {
            let want = [1.0, 0.0, 1.09][d];
            assert!((new_coordinates[[0, 5, d]] - want).abs() < 1e-12);
        }
        // H: 1.07 A from N along the old N -> CD direction ([0, 0, 1.07]).
        for d in 0..3 {
            let want = [0.0, 0.0, 1.07][d];
            assert!((new_coordinates[[0, 6, d]] - want).abs() < 1e-12);
        }
    }

    /// 并行路径与串行路径给出相同的逐原子能量。并行路径曾经对每个受体原子
    /// 各分配一对 n_atoms 向量再逐个相加，原子多、配体小时反而比串行慢；现在
    /// 每一段连续的原子共用一组累加数组，段长有下限，各段结果相加。
    #[test]
    fn parallel_mm_paths_match_the_serial_sums() {
        let lj = |i: usize, j: usize| 1.0e-3 * ((i + j) % 5) as f64 + 1.0e-4;
        let mut aps = aps_from_atoms(&[], 0);
        aps.c6 = Array2::from_shape_fn((3, 3), |(i, j)| lj(i, j) * 1.0e-3);
        aps.c12 = Array2::from_shape_fn((3, 3), |(i, j)| lj(i, j));
        let coeff = Coefficients::new(&PBESet::new(298.15));
        let settings = Settings::new();

        let check = |what: &str, a: &Array1<f64>, b: &Array1<f64>| {
            assert_eq!(a.len(), b.len(), "{what}: length mismatch");
            for (i, (x, y)) in a.iter().zip(b.iter()).enumerate() {
                assert!(
                    (x - y).abs() <= 1e-10 * x.abs().max(y.abs()).max(1.0),
                    "{what} atom {i}: {x} vs {y}"
                );
            }
        };

        // 原子放在约 2 A 的网格上（带轻微错位），两两距离保持物理合理；前 3/5
        // 作受体，其余作配体。400 个原子时分成的段足够多，各段结果的相加
        // 也覆盖到。
        for n in [40usize, 400] {
            let props: Vec<(usize, f64, usize, f64, f64, f64)> = (0..n)
                .map(|i| {
                    (
                        i,
                        if i % 2 == 0 { 0.3 } else { -0.3 },
                        i % 3,
                        2.0 * (i % 5) as f64 + 0.1 * (i % 7) as f64,
                        2.0 * ((i / 5) % 2) as f64,
                        2.0 * (i / 10) as f64 + 0.05 * (i % 3) as f64,
                    )
                })
                .collect();
            let (rec, lig) = (&props[..n * 3 / 5], &props[n * 3 / 5..]);

            // 自相互作用用的排除表：排除对（组内编号）整理成每原子升序的 CSR。
            let excluded: Vec<(usize, usize)> = (0..n)
                .step_by(7)
                .map(|i| (i, (i + 3) % n))
                .chain((0..n).step_by(11).map(|i| (i, (i + 1) % n)))
                .collect();
            let mut by_atom: Vec<Vec<u32>> = vec![Vec::new(); n];
            for &(a, b) in &excluded {
                by_atom[a].push(b as u32);
                by_atom[b].push(a as u32);
            }
            for list in &mut by_atom {
                list.sort_unstable();
            }
            let mut excl_offsets = vec![0u32; n + 1];
            let mut excl_list: Vec<u32> = Vec::new();
            for (li, list) in by_atom.iter().enumerate() {
                excl_list.extend_from_slice(list);
                excl_offsets[li + 1] = excl_list.len() as u32;
            }

            // 单内核（默认设置）和多内核都要与串行一致。
            for r_cutoff_sq in [f64::INFINITY, 6.25] {
                let (ser_e, ser_v) = calc_mm_cpu(n, rec, lig, &aps, &coeff, &settings, r_cutoff_sq, false);
                for kernels in [1, 4] {
                    let (par_e, par_v) = crate::threads::install(kernels, ||
                        calc_mm_cpu(n, rec, lig, &aps, &coeff, &settings, r_cutoff_sq, true));
                    check("elec", &ser_e, &par_e);
                    check("vdw", &ser_v, &par_v);
                }

                let (ser_e, ser_v) = calc_mm_self_cpu(n, &props, &excl_offsets, &excl_list,
                                                      &aps, &coeff, &settings, r_cutoff_sq, false);
                for kernels in [1, 4] {
                    let (par_e, par_v) = crate::threads::install(kernels, ||
                        calc_mm_self_cpu(n, &props, &excl_offsets, &excl_list,
                                         &aps, &coeff, &settings, r_cutoff_sq, true));
                    check("self elec", &ser_e, &par_e);
                    check("self vdw", &ser_v, &par_v);
                }
            }
        }
    }
}
