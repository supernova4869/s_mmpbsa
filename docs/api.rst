=================
API Documentation
=================

This document provides detailed information about the internal structure and main functions of s_mmpbsa for developers, helping you understand, extend or modify the functionality of s_mmpbsa.

Project Structure
-----------------

.. code-block:: text

   s_mmpbsa/
   ├── src/                     # the s_mmpbsa binary
   │   ├── main.rs              # Program entry point, command line, config file, settings
   │   ├── fun_para_basic.rs    # "MM-PBSA Files" menu
   │   ├── fun_para_system.rs   # "Trajectory Parameters" menu, trajectory preprocessing
   │   ├── fun_para_mmpbsa.rs   # "MM-PBSA Parameters" menu
   │   ├── mmpbsa.rs            # MM-PBSA calculation, MM energies, alanine scanning
   │   ├── gpu.rs               # GPU (wgpu) MM pairwise kernel
   │   ├── analysis.rs          # Analysis menu, result files, figures
   │   ├── parameters.rs        # Config file, PB and SA parameter sets
   │   ├── settings.rs          # settings.ini
   │   ├── gmx.rs               # Gromacs tools, run in-process
   │   ├── threads.rs           # Thread pool of the MM-PBSA calculations
   │   ├── parse_tpr.rs         # Run input (tpr) file description
   │   ├── parse_ndx.rs         # NDX index files
   │   ├── parse_gro.rs         # GRO files
   │   ├── parse_pdb.rs         # PDB files
   │   ├── read_traj.rs         # Trajectory reader
   │   ├── atom_property.rs     # Per-atom charges, radii, LJ parameters, exclusions
   │   ├── atom_radius.rs       # Atom radius sets (dat/*.dat)
   │   ├── coefficients.rs      # Electrostatic screening coefficient
   │   ├── prepare_apbs.rs      # APBS input and grid of one frame
   │   ├── apbs_runner.rs       # In-process driver of the APBS solver
   │   └── utils.rs             # Utility functions
   ├── apbs/                    # Rust port of APBS (apbs-rs, workspace members)
   │   ├── apbs-generic/        # Data structures, input parser
   │   ├── apbs-mg/             # Multigrid PB solver
   │   └── apbs-pmgc/           # Solver kernels, GPU multigrid
   ├── gmx-rs-tools/            # Rust port of the Gromacs tools (workspace member)
   ├── dat/                     # Atom radius data (ff, amber, Bondi, mBondi, mBondi2)
   ├── examples/                # Example files
   ├── docs/                    # Documentation
   └── Cargo.toml               # Rust dependency management (workspace)

A run goes through the following stages: ``main`` parses the command line, loads ``settings.ini`` and the optional config file and reads the run input file (``gmx::load_tpr``); the three menu modules (``fun_para_basic``, ``fun_para_system``, ``fun_para_mmpbsa``) collect the files and parameters, ``fun_para_system`` preprocesses the trajectory, ``mmpbsa::fun_mmpbsa_calculations`` runs the calculation and ``analysis::analyze_controller`` offers the analysis of the results.

Main Modules
------------

The main modules of s_mmpbsa and their functions are described in detail below.

main Module
-----------

The main module is the program's entry point, responsible for handling command line parameters, initializing the environment and handing the work to the other modules.

**Main Functions**:
- Parse command line parameters with clap (``-f``, ``-s``, ``-n``, ``-a``, ``-c``, ``-v``)
- Read ``settings.ini`` and the optional ``config.yaml``, and start the thread pool and the GPU solver
- Enter the analysis mode (``-a``) by loading a saved ``.sm`` file
- Load the run input file and open the first interactive menu

**Core Functions**:

.. code-block:: rust

   // Program entry point
   fn main() {}

   // Display welcome message
   fn welcome(version: &str, today: &str) {}

   // Read settings.ini, start the thread pool and check the dat/ folder
   fn env_check() -> Settings {}

   // Verify that a file exists and has one of the expected extensions
   pub fn confirm_file_validity(file_name: &String, ext_list: Vec<&str>, tpr_path: &str) -> String {}

   // Resolve a path starting with "?" to the directory of the tpr file
   pub fn convert_ask_dir(p: &String, tpr_path: &str) -> String {}

Menu Modules (fun_para_basic, fun_para_system, fun_para_mmpbsa)
---------------------------------------------------------------

The three menu modules implement the interactive interface described in the :doc:`usage` chapter.

**fun_para_basic** (MM-PBSA Files):

.. code-block:: rust

   pub fn set_para_basic_tpr(tpr: TPR, trj_path: &Option<String>, tpr_path: &String,
                             ndx_path: &Option<String>, config: &Option<Config>,
                             settings: &mut Settings) {}

**fun_para_system** (Trajectory Parameters): collects the receptor and ligand groups and the time range, then ``prepare_system`` extracts the complex with ``gmx::trjconv`` and ``gmx::convert_tpr``, fits it and reads the coordinates (``read_traj::read_traj``). A ``pdb`` or ``gro`` input skips this preprocessing and is used as it is.

.. code-block:: rust

   pub fn set_para_trj(trj: &String, tpr: &mut TPR, ndx_name: &String, config: &Option<Config>,
                       tpr_path: &str, settings: &mut Settings) {}

   // Renumber the receptor and ligand atoms to be continuous, starting at 0
   pub fn normalize_index(ndx_rec: &BTreeSet<usize>,
                          ndx_lig: &Option<BTreeSet<usize>>)
       -> (BTreeSet<usize>, Option<BTreeSet<usize>>) {}

**fun_para_mmpbsa** (MM-PBSA Parameters): the calculation switches, the alanine scanning residues, the grid settings, the PB presets, and the ``PB_settings.yaml`` / ``SA_settings.yaml`` files. With a config file (``-c``) the calculation starts directly and the program exits after saving the results.

.. code-block:: rust

   pub fn set_para_mmpbsa(time_list: &Vec<f64>, time_list_ie: &Vec<f64>, coordinates_ie: &Array3<f64>,
                          tpr: &TPR, ndx: &Index, config: &Option<Config>, aps: &mut AtomProperties,
                          ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                          receptor_grp: usize, ligand_grp: Option<usize>,
                          residues: &Vec<Residue>, settings: &mut Settings) {}

mmpbsa Module
-------------

The mmpbsa module implements the core functionality of MM-PBSA calculations, including the MM energies, the PB/SA calculation of every frame and alanine scanning.

**Main Functions**:
- Run the MM part of the whole trajectory (the interaction entropy frames first, when enabled), then the PB/SA terms frame by frame
- Calculate the MM energies on the CPU (serial or rayon-parallel) or on the GPU
- Prepare and solve the PB/SA calculation of a frame and reduce it to per-atom PB and SA terms
- Implement alanine scanning
- Report the frames whose PB/SA calculation failed

**Core Functions**:

.. code-block:: rust

   // Execute the MM-PBSA calculation of the wild type and every alanine mutant,
   // save MMPBSA_<sys_name>.sm and return all results
   pub fn fun_mmpbsa_calculations(time_list: &Vec<f64>, time_list_ie: &Vec<f64>,
                                  coordinates_ie: &Array3<f64>, temp_dir: &PathBuf,
                                  sys_name: &str, aps: &AtomProperties,
                                  ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                                  ala_list: &Vec<i32>, residues: &Vec<Residue>, temperature: f64,
                                  pbe_set: &PBESet, pba_set: &PBASet, settings: &Settings)
       -> SMResults {}

   // Calculate one system (the wild type or a mutant)
   fn calculate_mmpbsa(...) -> SMResult {}

   // Mutate one residue to alanine: keep the backbone and CB, rebuild HB3, drop the rest of the side chain
   fn ala_mutate(aps: &AtomProperties, asr: &Residue, exclude_list: &[&str], coordinates: &Array3<f64>,
                 ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>)
       -> (Array3<f64>, AtomProperties, BTreeSet<usize>, Option<BTreeSet<usize>>) {}

   // Receptor-ligand MM energies of one frame: unscaled per-atom (electrostatic, van der Waals) terms
   fn calc_mm(ndx_rec: &BTreeSet<usize>, ndx_lig: &BTreeSet<usize>, aps: &AtomProperties,
              coord: &ArrayView2<f64>, r_cutoff_sq: f64, coeff: &Coefficients, settings: &Settings,
              use_parallel: bool, use_mm_gpu: bool, ctx: &Option<&crate::gpu::GpuContext>)
       -> (Array1<f64>, Array1<f64>) {}

   // The same for one group without a ligand (intra-receptor non-bonded energy,
   // with the bonded exclusions and the explicit 1-4 pairs of the run input file)
   fn calc_mm_self(...) -> (Array1<f64>, Array1<f64>) {}

   // PB/SA terms of one frame: None when the frame failed
   fn calc_pbsa(...) -> Option<(Array1<f64>, Array1<f64>)> {}

The GPU kernel is only used above 10 million receptor-ligand atom pairs (``GPU_MM_PAIR_THRESHOLD``); below that, or when the GPU is not usable, the CPU implementation runs. Every calculation (the wild type and each mutant) runs on the thread pool of the current kernel number, see the threads module.

gpu Module
----------

The gpu module implements the MM pairwise kernel as a wgpu compute shader, for the receptor-ligand (``calc_mm_gpu``) and the single-group (``calc_mm_self_gpu``) sums.

.. code-block:: rust

   // The shared GPU context of the requested precision: false = fp64, true = fp32;
   // None when no suitable GPU is found
   pub fn mm_context(f32_mode: bool) -> Option<&'static GpuContext> {}

   pub fn calc_mm_gpu(ctx: &GpuContext, n_atoms: usize, rec_props: &[AtomEntry], lig_props: &[AtomEntry],
                      c6: &ndarray::Array2<f64>, c12: &ndarray::Array2<f64>, r_cutoff_sq: f64,
                      use_screen: bool, lambda_d: f64) -> Result<(Array1<f64>, Array1<f64>), String> {}

threads Module
--------------

The threads module runs the MM-PBSA calculations on a thread pool of the current kernel number. rayon's global pool is created once when the program starts and cannot be resized, so the calculations use a pool of their own, which is rebuilt whenever ``n_kernels`` (``settings.ini``, changeable in the MM-PBSA Files menu with option ``-4``) differs from the previous calculation. The parallel parts of a calculation (the MM pairwise sums, the SA terms and the kernels of the PB solver) all run on this pool.

.. code-block:: rust

   // Run a calculation on the pool of `n_kernels` threads
   pub fn install<R: Send>(n_kernels: usize, op: impl FnOnce() -> R + Send) -> R {}

analysis Module
---------------

The analysis module implements the analysis menu and writes the result files (energy tables, pdb files with energies in the B-factor column) and the figure of the binding energy over time, which is drawn with ``plotters`` and skipped on musl targets. The B-factor figure is rendered by PyMOL through a generated pml script; when no PyMOL is configured (``pymol_path`` in ``settings.ini``), the pdb and pml files are still written and only the rendering is skipped.

**Core Data Structures and Functions**:

.. code-block:: rust

   // All results of a run: the wild type followed by every alanine mutant
   pub struct SMResults {
       pub sm_results: Vec<SMResult>,
   }

   // The results of one system
   pub struct SMResult {
       pub temperature: f64,                 // K
       pub mutation: String,                 // "", or e.g. "-D29A" for an alanine mutant
       pub atom_names: Vec<String>,          // Atom names
       pub atom_res: Vec<usize>,             // Residue of every atom
       pub residues: Vec<Residue>,           // Residue list
       pub ndx_lig: Option<BTreeSet<usize>>, // Ligand atoms
       pub times: Vec<f64>,                  // Time points of the PB/SA calculation (ns)
       pub times_ie: Vec<f64>,               // Time points of the interaction entropy frames (ns)
       pub coordinates: Array3<f64>,         // Coordinates of the PB/SA frames (A)
       pub dh: Array1<f64>,                  // Enthalpy change: mm + pb + sa
       pub mm: Array1<f64>,                  // MM energy: elec + vdw
       pub pb: Array1<f64>,                  // PB (polar solvation) energy
       pub sa: Array1<f64>,                  // SA (nonpolar solvation) energy
       pub elec: Array1<f64>,                // Electrostatic interaction energy
       pub vdw: Array1<f64>,                 // Van der Waals interaction energy
       pub mm_ie: Option<Array1<f64>>,       // MM energies of the interaction entropy frames
       pub dh_atom: Array2<f64>,             // Per-atom terms of the above, one row per frame
       pub mm_atom: Array2<f64>,
       pub pb_atom: Array2<f64>,
       pub sa_atom: Array2<f64>,
       pub elec_atom: Array2<f64>,
       pub vdw_atom: Array2<f64>,
   }

   // Build the per-frame sums from the per-atom terms
   pub fn SMResult::new(...) -> SMResult {}

   // Serialize the results to MMPBSA_<name>.sm (Python pickle format)
   pub fn SMResults::to_bin(&self, target: &Path) {}

   // Load a saved result file (analysis mode, -a)
   pub fn SMResults::from(result_serialize: &str) -> Result<SMResults, serde_pickle::Error> {}

   // The analysis menu, shown after a calculation and in the analysis mode
   pub fn analyze_controller(sm_results: &SMResults, sys_name: &str, settings: &Settings) {}

   // Frames inside a time period [tmin, tmax]
   fn get_time_index(time_range: &Vec<f64>, tmin: f64, tmax: f64) -> Vec<usize> {}

parameters Module
-----------------

The parameters module defines the config file and the PB and SA parameter sets, all read and written as YAML.

.. code-block:: rust

   // The config file passed with -c
   pub struct Config {
       pub program_set: ProgramSet,  // sys_name, files, calculation switches, GPU, pb_fast_path, ala_scan_range
       pub mm_set: MMSet,            // groups, time range, interval, cutoff, entropy, radii, fix_pbc
       pub pbe_set: PBESet,          // PB parameters
       pub pba_set: PBASet,          // SA parameters
   }

   pub fn Config::new() -> Config {}
   pub fn Config::load<T: AsRef<Path>>(file: T) -> Result<Config, serde_yaml::Error> {}
   // Writes the commented template of `s_mmpbsa -c`
   pub fn Config::save<T: AsRef<Path>>(&self, file: T) {}

   // PB parameters; the enums PBSolver, Bcfl, Srfm, Chgm and CalcEnergy
   // are the choices accepted in the YAML files
   pub struct PBESet { /* temp, pdie, sdie, pb_solver, bcfl, srfm, chgm, swin, srad,
                          sdens, ions, calc_energy, cfac, fadd, df */ }
   pub fn PBESet::new(temp: f64) -> PBESet {}
   pub fn PBESet::load<T: AsRef<Path>>(file: T) -> Result<PBESet, serde_yaml::Error> {}
   // Writes the commented PB_settings.yaml of the MM-PBSA Parameters menu
   pub fn PBESet::save<T: AsRef<Path>>(&self, file: T) {}

   // SA parameters (temp, srfm, swin, srad, gamma, press, bconc, sdens, dpos, grid, ...)
   pub fn PBASet::new(temp: f64) -> PBASet {}
   pub fn PBASet::load<T: AsRef<Path>>(file: T) -> Result<PBASet, serde_yaml::Error> {}
   pub fn PBASet::save<T: AsRef<Path>>(&self, file: T) {}

   // The named PB presets of the menu: Default, FastScreening, FineMesh, Nonlinear
   pub fn PbePreset::all() -> [(PbePreset, &'static str, &'static str); 4] {}
   pub fn PbePreset::apply(&self, pbe: &mut PBESet) {}

settings Module
---------------

The settings module is responsible for the ``settings.ini`` file: where it is looked up (current directory first, then the directory of the executable) and how it is read.

**Main Functions**:
- Read settings.ini
- Provide the default settings (``Settings::new``)
- Locate the settings file and the executable

.. code-block:: rust

   pub struct Settings { /* elec_screen, inter_entropy, radius_type, r_cutoff, fix_pbc, calc_mm,
                            calc_pbsa, gmx_path, cfac, fadd, df, pymol_path, n_kernels,
                            debug_mode, exit_on_error, use_gpu, gpu_precision, pb_fast_path,
                            last_opened */ }

   pub fn Settings::new() -> Settings {}
   pub fn Settings::from(settings_file: &PathBuf) -> Settings {}

   // The settings.ini in use: the one of the current directory, else the one
   // next to the executable, else None
   pub fn get_settings_in_use() -> Option<PathBuf> {}

   // The settings.ini next to the executable
   pub fn get_base_settings() -> PathBuf {}

gmx Module
------------

The gmx module provides the Gromacs tools s_mmpbsa needs. They come from the ``gmx-rs-tools`` crate of the workspace and run in-process; the Gromacs program named by ``gmx_path`` in ``settings.ini`` is only executed as a fallback when an in-process tool fails, and it is off by default.

**Main Functions**:

.. code-block:: rust

   // Load the system description of a run input file (every tpx version
   // Gromacs accepts, i.e. 58 and later); `gmx dump` is only the fallback
   pub fn load_tpr(tpr_path: &str, settings: &Settings) -> TPR {}

   // Generate the default index groups of a run input file
   pub fn make_ndx(options: &[&str], wd: &Path, settings: &Settings, f: &str, n: &str, o: &str) {}

   // Extract and manipulate a trajectory (trjconv)
   pub fn trjconv(options: &[&str], wd: &Path, settings: &Settings, f: &str, s: &str, n: &str, o: &str, others: &[&str], verbose: bool) {}

   // Write a subset run input file (convert-tpr)
   pub fn convert_tpr(options: &[&str], wd: &Path, settings: &Settings, s: &str, n: &str, o: &str) {}

parse_tpr Module
----------------

The parse_tpr module describes the system of a run input file: the molecule types and blocks, the Lennard-Jones parameters, the atoms with their charges, the residues, the reference temperature, the coordinates, the bonded exclusions and the explicit 1-4 pairs.

**Main Functions**:
- ``TPR::from_run_input``: read a run input file with the gmx-rs-tools reader, for every tpx version Gromacs itself accepts
- ``TPR::from``: parse the text output of ``gmx dump -s``, the fallback path
- Provide access to the topology data

.. code-block:: rust

   pub struct TPR {
       pub name: String,
       pub n_atoms: usize,
       pub molecule_blocks_num: usize,
       pub molecule_blocks: Vec<MolBlock>,
       pub atom_types_num: usize,
       pub lj_sr_params: Vec<LJType>,   // LJ parameters of every atom type pair
       pub molecule_types: Vec<MoleculeType>,
       pub temp: f64,                    // Reference temperature (K), 0 when the file has none
       pub coordinates: Array2<f64>,     // Coordinates of the run input file (A)
       pub fudge_qq: f64,                // Electrostatic 1-4 scaling factor of the force field
       pub exclusions: Vec<Vec<usize>>,  // Bonded exclusions per atom
       pub pairs: Vec<Pair14>,           // Explicit 1-4 pairs with their own LJ parameters
   }

   pub fn TPR::from_run_input(tpr_path: &str) -> Result<TPR, String> {}
   pub fn TPR::from(dump: &str) -> TPR {}

parse_ndx Module
----------------

The parse_ndx module is responsible for parsing Gromacs NDX index files and extracting the groups.

**Core Data Structures and Functions**:

.. code-block:: rust

   // One index group; the atom indexes start at 0
   pub struct IndexGroup {
       pub name: String,
       pub indexes: BTreeSet<usize>,
   }

   pub struct Index {
       pub groups: Vec<IndexGroup>,
   }

   pub fn Index::from(index_file: &String) -> Index {}
   pub fn Index::new(groups: Vec<IndexGroup>) -> Index {}
   pub fn Index::to_ndx<P: AsRef<Path>>(&self, file_name: P) {}

read_traj, parse_gro and parse_pdb Modules
------------------------------------------

``read_traj`` reads a trajectory with the streaming reader of gmx-rs-tools (``CoordinateReader``), so no Gromacs installation is needed. ``parse_gro`` and ``parse_pdb`` read a single structure, which is then calculated as one frame.

.. code-block:: rust

   // Frame times (ps) and coordinates (n_frames, n_atoms, 3) in nm
   pub fn read_traj(trj: &str) -> (Vec<f64>, Array3<f64>) {}

   pub struct GRO {
       pub title: String,
       pub atom_num: usize,
       pub atoms: Vec<GroAtom>,
       pub box_vec: Vec<f64>,
   }
   pub fn GRO::from<P: AsRef<Path>>(filename: P) -> GRO {}

   pub struct PDB { pub models: Vec<PDBModel> }
   pub fn PDB::from<P: AsRef<Path>>(fname: P) -> PDB {}

atom_property, atom_radius and coefficients Modules
---------------------------------------------------

These modules hold what the energy calculation needs per atom.

.. code-block:: rust

   pub struct AtomProperties {
       pub c6: Array2<f64>,                 // LJ parameters, [type_id, type_id]
       pub c12: Array2<f64>,
       pub at_map: HashMap<String, usize>,  // Atom type name -> type id
       pub radius_type: String,
       pub atom_props: Vec<AtomProperty>,   // One entry per atom
       pub exclusions: Vec<Vec<usize>>,     // From the run input file
       pub pairs14: Vec<Pair14>,
       pub fudge_qq: f64,
   }

   pub struct AtomProperty {
       pub charge: f64,
       pub radius: f64,
       pub type_id: usize,
       pub id: usize,
       pub name: String,
       pub at_type: String,
       pub resname: String,
       pub resid: usize,
   }

   // Build the properties of the atoms of the receptor-ligand complex
   pub fn AtomProperties::from_tpr(tpr: &TPR, ndx_com: &BTreeSet<usize>) -> AtomProperties {}

   // Apply an atom radius set: "ff", "amber", "Bondi", "mBondi" or "mBondi2"
   pub fn AtomProperties::apply_radius(&mut self, radius_type: &str, at_list: &Vec<String>) {}

   // Debye-Hückel screening factor exp(-r / lambda_d), or 1 when switched off
   pub fn screening_method(r: f64, coeff: &Coefficients, use_screen: bool) -> f64 {}

prepare_apbs and apbs_runner Modules
------------------------------------

These modules drive the built-in APBS solver (the apbs-rs crates under ``apbs/``); no external APBS program or sub-process is used.

**prepare_apbs**: builds the APBS input of one frame in memory and the grid of the molecules. With ``pb_fast_path`` on, ``union_mesh_edges`` gives the grid shared by every frame.

.. code-block:: rust

   // The APBS input text of one frame: complex, receptor and ligand, each with a
   // solvated (SOL) and a vacuum (VAC) ELEC calculation and an APOLAR (SAS) one
   pub fn build_apbs_input_text(ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                                coord: &ArrayView2<f64>, atom_radius: &Array1<f64>, pbe_set: &PBESet,
                                pba_set: &PBASet, f_name: &str, settings: &Settings,
                                fixed_boxes: Option<&MeshBoxes>) -> String {}

   // The molecules the input refers to as `mol 1/2/3`, straight from the coordinates
   pub fn build_molecules(aps: &AtomProperties, coord: &ArrayView2<f64>,
                          ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>) -> MemMols {}

   // Grid bounds of one frame: (receptor, ligand, complex)
   pub fn gen_mesh_edges(...) -> MeshBoxes {}

   // The union of the bounds of every frame (the shared grid of pb_fast_path)
   pub fn union_mesh_edges(boxes: &[MeshBoxes]) -> MeshBoxes {}

**apbs_runner**: the front-end routines of APBS, running the ELEC and APOLAR calculations of an input in-process and returning the per-atom values (``run_apbs_in_process_text``); it also keeps the potentials of the previous frame for the warm start of ``pb_fast_path``.

utils Module
------------

The utils module provides various general utility functions for use by other modules: parsing residue ranges (``range2list``), reading interactive input (``get_input``, ``get_input_selection``), building file names (``append_new_name``), amino acid helpers (``resname_3to1``, ``is_amino``), the residue layers around the ligand (``get_residue_range_ca``) and the common style of the progress bars (``set_style``).

Built-in Crates
---------------

- **apbs-generic**, **apbs-mg**, **apbs-pmgc** (``apbs/``): the Rust port of APBS (apbs-rs), version 3.4.1, BSD-2-Clause. The PB equation is solved by the multigrid solver of ``apbs-mg`` with the kernels of ``apbs-pmgc``; the GPU multigrid path is ``apbs_pmgc::gpu_mg``. Like gmx-rs-tools they are workspace members maintained in this repository.
- **gmx-rs-tools** (``gmx-rs-tools/``): the Rust port of the Gromacs tools ``dump``, ``trjconv``, ``convert-tpr`` and ``make_ndx``, with the XTC, TRR, GRO, PDB, index and run input file formats. It is a workspace member maintained in this repository; ``gmx-rs-tools/README.md`` and ``gmx-rs-tools/NOTES.md`` document it.

Key Data Structures
-------------------

The results are stored in ``SMResults`` / ``SMResult`` (see the analysis module) and saved to ``MMPBSA_<name>.sm`` in the Python pickle format. The settings of a run come from two sources: ``Settings`` (``settings.ini``) and, when a config file is passed with ``-c``, ``Config``, whose values override the corresponding settings.

Using s_mmpbsa as a Library
---------------------------

s_mmpbsa is a binary crate: ``Cargo.toml`` declares no library target and the modules of ``src/`` are private, so its functions cannot be called from another Rust program directly. Use the program through its command line instead: a config file (``s_mmpbsa -c config.yaml``) runs a calculation without the interactive menus, and the analysis mode (``s_mmpbsa -a MMPBSA_<name>.sm``) re-analyzes the saved results. The saved ``.sm`` file is a Python pickle that can be loaded for further analysis:

.. code-block:: python

   import pickle

   with open("MMPBSA_system.sm", "rb") as f:
       results = pickle.load(f)["sm_results"]  # one entry per system: wild type, mutants

   wild_type = results[0]
   print(wild_type["mutation"], wild_type["times"], wild_type["dh"]["data"])

(The layout of the file follows the program version; the analysis mode of the same version is the supported way to read it.)

Extending s_mmpbsa
------------------

If you want to extend the functionality of s_mmpbsa, you can consider the following aspects:

1. **Add new energy calculation methods**: the MM energies are calculated in the mmpbsa module, the PB/SA terms in the built-in APBS solver (driven by the prepare_apbs and apbs_runner modules).

2. **Support new input file formats**: trajectory and structure files are read by the gmx-rs-tools crate; a new format is picked up by ``read_traj`` and by the trajectory preprocessing of the fun_para_system module.

3. **Enhance analysis functionality**: you can add new analysis methods and visualization functions in the analysis module.

4. **Optimize performance**: you can optimize the calculation core to improve calculation speed and memory usage efficiency.

5. **Add new solvation models**: the PB parameters are defined in the parameters module and passed to the built-in APBS solver; other models would need a new solver next to it.

Contribution Guidelines
-----------------------

If you want to contribute to the s_mmpbsa project, please follow these steps:

1. Fork the GitHub repository
2. Create your feature branch
3. Commit your changes
4. Push to your branch
5. Create a new Pull Request

Before submitting code, please make sure that your code complies with the project's coding standards and passes all tests (``cargo test --workspace``).

More Information
----------------

- :doc:`usage`: Usage Guide
- :doc:`installation`: Installation Instructions
- :doc:`faq`: Frequently Asked Questions
