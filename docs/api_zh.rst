=======
API文档
=======

本文档为开发者提供s_mmpbsa的内部结构和主要功能的详细信息，帮助您理解、扩展或修改s_mmpbsa的功能。

项目结构
--------

.. code-block:: text

   s_mmpbsa/
   ├── src/                     # s_mmpbsa 可执行程序
   │   ├── main.rs              # 程序入口点、命令行、配置文件、设置
   │   ├── fun_para_basic.rs    # "MM-PBSA Files" 菜单
   │   ├── fun_para_system.rs   # "Trajectory Parameters" 菜单、轨迹预处理
   │   ├── fun_para_mmpbsa.rs   # "MM-PBSA Parameters" 菜单
   │   ├── mmpbsa.rs            # MM-PBSA计算、MM能量、丙氨酸扫描
   │   ├── gpu.rs               # GPU（wgpu）MM 逐对计算内核
   │   ├── analysis.rs          # 分析菜单、结果文件、图表
   │   ├── parameters.rs        # 配置文件、PB 和 SA 参数集
   │   ├── settings.rs          # settings.ini
   │   ├── gmx.rs               # Gromacs 工具，进程内运行
   │   ├── threads.rs           # MM-PBSA 计算所用的线程池
   │   ├── parse_tpr.rs         # run input（tpr）文件的体系描述
   │   ├── parse_ndx.rs         # NDX 索引文件
   │   ├── parse_gro.rs         # GRO 文件
   │   ├── parse_pdb.rs         # PDB 文件
   │   ├── read_traj.rs         # 轨迹读取
   │   ├── atom_property.rs     # 按原子的电荷、半径、LJ 参数、排除表
   │   ├── atom_radius.rs       # 原子半径集（dat/*.dat）
   │   ├── coefficients.rs      # 静电屏蔽系数
   │   ├── prepare_apbs.rs      # 单帧的 APBS 输入与网格
   │   ├── apbs_runner.rs       # APBS 求解器的进程内驱动
   │   └── utils.rs             # 工具函数
   ├── apbs/                    # APBS 的 Rust 移植版（apbs-rs，workspace 成员）
   │   ├── apbs-generic/        # 数据结构、输入解析
   │   ├── apbs-mg/             # 多重网格 PB 求解器
   │   └── apbs-pmgc/           # 求解内核、GPU 多重网格
   ├── gmx-rs-tools/            # Gromacs 工具的 Rust 移植版（workspace 成员）
   ├── dat/                     # 原子半径数据（ff、amber、Bondi、mBondi、mBondi2）
   ├── examples/                # 示例文件
   ├── docs/                    # 文档
   └── Cargo.toml               # Rust 依赖管理（workspace）

一次运行依次经过以下阶段：``main`` 解析命令行，载入 ``settings.ini`` 和可选的配置文件并读取run input文件（``gmx::load_tpr`` ）；三个菜单模块（``fun_para_basic`` 、``fun_para_system`` 、``fun_para_mmpbsa`` ）收集文件和参数，``fun_para_system`` 对轨迹做预处理，``mmpbsa::fun_mmpbsa_calculations`` 执行计算，``analysis::analyze_controller`` 提供结果分析。

主要模块
--------

下面详细介绍s_mmpbsa的主要模块及其功能。

main模块
--------

main模块是程序的入口点，负责处理命令行参数、初始化环境，并把工作交给其他模块。

**主要功能**:
- 用 clap 解析命令行参数（``-f`` 、``-s`` 、``-n`` 、``-a`` 、``-c`` 、``-v`` ）
- 读取 ``settings.ini`` 和可选的 ``config.yaml`` ，启动线程池和 GPU 求解器
- 进入分析模式（``-a`` ），载入已保存的 ``.sm`` 文件
- 载入run input文件并打开第一个交互菜单

**核心函数**:

.. code-block:: rust

   // 程序入口点
   fn main() {}

   // 显示欢迎信息
   fn welcome(version: &str, today: &str) {}

   // 读取 settings.ini，启动线程池并检查 dat/ 文件夹
   fn env_check() -> Settings {}

   // 检查文件是否存在且扩展名符合预期
   pub fn confirm_file_validity(file_name: &String, ext_list: Vec<&str>, tpr_path: &str) -> String {}

   // 把以 "?" 开头的路径解析为 tpr 文件所在目录下的路径
   pub fn convert_ask_dir(p: &String, tpr_path: &str) -> String {}

菜单模块（fun_para_basic、fun_para_system、fun_para_mmpbsa）
------------------------------------------------------------

三个菜单模块实现了 :doc:`usage_zh` 章节所述的交互界面。

**fun_para_basic** （MM-PBSA Files）：

.. code-block:: rust

   pub fn set_para_basic_tpr(tpr: TPR, trj_path: &Option<String>, tpr_path: &String,
                             ndx_path: &Option<String>, config: &Option<Config>,
                             settings: &mut Settings) {}

**fun_para_system** （Trajectory Parameters）：收集受体组、配体组和时间范围，随后 ``prepare_system`` 用 ``gmx::trjconv`` 和 ``gmx::convert_tpr`` 提取复合物、进行拟合并读取坐标（``read_traj::read_traj`` ）。``pdb`` 或 ``gro`` 输入跳过这一预处理，原样使用。

.. code-block:: rust

   pub fn set_para_trj(trj: &String, tpr: &mut TPR, ndx_name: &String, config: &Option<Config>,
                       tpr_path: &str, settings: &mut Settings) {}

   // 将受体和配体原子重新编号为从 0 开始的连续编号
   pub fn normalize_index(ndx_rec: &BTreeSet<usize>,
                          ndx_lig: &Option<BTreeSet<usize>>)
       -> (BTreeSet<usize>, Option<BTreeSet<usize>>) {}

**fun_para_mmpbsa** （MM-PBSA Parameters）：计算开关、丙氨酸扫描残基、网格设置、PB 预设，以及 ``PB_settings.yaml`` / ``SA_settings.yaml`` 文件。使用配置文件（``-c`` ）时直接开始计算，程序在保存结果后退出。

.. code-block:: rust

   pub fn set_para_mmpbsa(time_list: &Vec<f64>, time_list_ie: &Vec<f64>, coordinates_ie: &Array3<f64>,
                          tpr: &TPR, ndx: &Index, config: &Option<Config>, aps: &mut AtomProperties,
                          ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                          receptor_grp: usize, ligand_grp: Option<usize>,
                          residues: &Vec<Residue>, settings: &mut Settings) {}

mmpbsa模块
----------

mmpbsa模块实现了MM-PBSA计算的核心功能，包括MM能量、每一帧的PB/SA计算和丙氨酸扫描。

**主要功能**:
- 先对整条轨迹计算MM部分（开启时先算相互作用熵帧），再逐帧计算PB/SA项
- 在CPU上（串行或 rayon 并行）或在GPU上计算MM能量
- 准备并求解一帧的PB/SA计算，归约为按原子的PB和SA项
- 实现丙氨酸扫描
- 报告PB/SA计算失败的帧

**核心函数**:

.. code-block:: rust

   // 执行野生型和每个丙氨酸突变体的 MM-PBSA 计算，
   // 保存 MMPBSA_<sys_name>.sm 并返回全部结果
   pub fn fun_mmpbsa_calculations(time_list: &Vec<f64>, time_list_ie: &Vec<f64>,
                                  coordinates_ie: &Array3<f64>, temp_dir: &PathBuf,
                                  sys_name: &str, aps: &AtomProperties,
                                  ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                                  ala_list: &Vec<i32>, residues: &Vec<Residue>, temperature: f64,
                                  pbe_set: &PBESet, pba_set: &PBASet, settings: &Settings)
       -> SMResults {}

   // 计算一个体系（野生型或一个突变体）
   fn calculate_mmpbsa(...) -> SMResult {}

   // 将一个残基突变为丙氨酸：保留主链和 CB，重建 HB3，删除侧链的其余部分
   fn ala_mutate(aps: &AtomProperties, asr: &Residue, exclude_list: &[&str], coordinates: &Array3<f64>,
                 ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>)
       -> (Array3<f64>, AtomProperties, BTreeSet<usize>, Option<BTreeSet<usize>>) {}

   // 一帧的受体-配体 MM 能量：未缩放的按原子（静电、范德华）项
   fn calc_mm(ndx_rec: &BTreeSet<usize>, ndx_lig: &BTreeSet<usize>, aps: &AtomProperties,
              coord: &ArrayView2<f64>, r_cutoff_sq: f64, coeff: &Coefficients, settings: &Settings,
              use_parallel: bool, use_mm_gpu: bool, ctx: &Option<&crate::gpu::GpuContext>)
       -> (Array1<f64>, Array1<f64>) {}

   // 同上，但用于没有配体的单个组（受体内部的非键能量，
   // 带有 run input 文件中的成键排除和显式 1-4 对）
   fn calc_mm_self(...) -> (Array1<f64>, Array1<f64>) {}

   // 一帧的 PB/SA 项：该帧失败时为 None
   fn calc_pbsa(...) -> Option<(Array1<f64>, Array1<f64>)> {}

GPU内核仅在受体-配体原子对超过一千万时使用（``GPU_MM_PAIR_THRESHOLD`` ）；低于该值或GPU不可用时，运行CPU实现。每次计算（野生型和各突变体）都在当前内核数对应的线程池中运行，见 threads 模块。

gpu模块
----------

gpu模块以 wgpu 计算着色器实现MM逐对计算内核，用于受体-配体（``calc_mm_gpu`` ）和单组（``calc_mm_self_gpu`` ）求和。

.. code-block:: rust

   // 所请求精度的共享 GPU 上下文：false = fp64，true = fp32；
   // 找不到合适的 GPU 时为 None
   pub fn mm_context(f32_mode: bool) -> Option<&'static GpuContext> {}

   pub fn calc_mm_gpu(ctx: &GpuContext, n_atoms: usize, rec_props: &[AtomEntry], lig_props: &[AtomEntry],
                      c6: &ndarray::Array2<f64>, c12: &ndarray::Array2<f64>, r_cutoff_sq: f64,
                      use_screen: bool, lambda_d: f64) -> Result<(Array1<f64>, Array1<f64>), String> {}

threads模块
-------------

threads模块让MM-PBSA计算运行在当前内核数的线程池中。rayon 的全局线程池在程序启动时创建一次，之后无法调整大小，因此计算使用一个独立的线程池：只要 ``n_kernels`` （``settings.ini`` 中设置，也可在MM-PBSA Files菜单用选项 ``-4`` 修改）与上一次计算不同，该线程池就会重建。计算中的并行部分（MM逐对求和、SA项和PB求解器内核）都运行在这个线程池上。

.. code-block:: rust

   // 在 n_kernels 个线程的线程池上执行一次计算
   pub fn install<R: Send>(n_kernels: usize, op: impl FnOnce() -> R + Send) -> R {}

analysis模块
---------------

analysis模块实现分析菜单，写出结果文件（能量表格、B因子列填有能量的pdb文件）以及结合能随时间变化的图；该图用 ``plotters`` 绘制，在 musl 目标上跳过。B因子图片由 PyMOL 通过生成的 pml 脚本渲染；未配置 PyMOL 时（``settings.ini`` 中的 ``pymol_path`` ），仍写出 pdb 和 pml 文件，只跳过渲染。

**核心数据结构和函数**:

.. code-block:: rust

   // 一次运行的全部结果：野生型，随后是每个丙氨酸突变体
   pub struct SMResults {
       pub sm_results: Vec<SMResult>,
   }

   // 一个体系的结果
   pub struct SMResult {
       pub temperature: f64,                 // K
       pub mutation: String,                 // ""，丙氨酸突变体如 "-D29A"
       pub atom_names: Vec<String>,          // 原子名称
       pub atom_res: Vec<usize>,             // 每个原子所在的残基
       pub residues: Vec<Residue>,           // 残基列表
       pub ndx_lig: Option<BTreeSet<usize>>, // 配体原子
       pub times: Vec<f64>,                  // PB/SA 计算的时间点 (ns)
       pub times_ie: Vec<f64>,               // 相互作用熵帧的时间点 (ns)
       pub coordinates: Array3<f64>,         // PB/SA 帧的坐标 (A)
       pub dh: Array1<f64>,                  // 焓变：mm + pb + sa
       pub mm: Array1<f64>,                  // MM 能量：elec + vdw
       pub pb: Array1<f64>,                  // PB（极性溶剂化）能量
       pub sa: Array1<f64>,                  // SA（非极性溶剂化）能量
       pub elec: Array1<f64>,                // 静电相互作用能
       pub vdw: Array1<f64>,                 // 范德华相互作用能
       pub mm_ie: Option<Array1<f64>>,       // 相互作用熵帧的 MM 能量
       pub dh_atom: Array2<f64>,             // 上述各项的按原子值，每帧一行
       pub mm_atom: Array2<f64>,
       pub pb_atom: Array2<f64>,
       pub sa_atom: Array2<f64>,
       pub elec_atom: Array2<f64>,
       pub vdw_atom: Array2<f64>,
   }

   // 由按原子项得到每帧的能量和
   pub fn SMResult::new(...) -> SMResult {}

   // 将结果序列化到 MMPBSA_<name>.sm（Python pickle 格式）
   pub fn SMResults::to_bin(&self, target: &Path) {}

   // 载入已保存的结果文件（分析模式，-a）
   pub fn SMResults::from(result_serialize: &str) -> Result<SMResults, serde_pickle::Error> {}

   // 分析菜单，在计算之后和分析模式中显示
   pub fn analyze_controller(sm_results: &SMResults, sys_name: &str, settings: &Settings) {}

   // 位于时间段 [tmin, tmax] 内的帧
   fn get_time_index(time_range: &Vec<f64>, tmin: f64, tmax: f64) -> Vec<usize> {}

parameters模块
-----------------

parameters模块定义配置文件以及PB和SA参数集，均以 YAML 读写。

.. code-block:: rust

   // 用 -c 传入的配置文件
   pub struct Config {
       pub program_set: ProgramSet,  // sys_name、文件、计算开关、GPU、pb_fast_path、ala_scan_range
       pub mm_set: MMSet,            // 分组、时间范围、间隔、截断、熵、半径、fix_pbc
       pub pbe_set: PBESet,          // PB 参数
       pub pba_set: PBASet,          // SA 参数
   }

   pub fn Config::new() -> Config {}
   pub fn Config::load<T: AsRef<Path>>(file: T) -> Result<Config, serde_yaml::Error> {}
   // 写出 `s_mmpbsa -c` 的带注释模板
   pub fn Config::save<T: AsRef<Path>>(&self, file: T) {}

   // PB 参数；枚举 PBSolver、Bcfl、Srfm、Chgm 和 CalcEnergy
   // 即 YAML 文件中接受的取值
   pub struct PBESet { /* temp、pdie、sdie、pb_solver、bcfl、srfm、chgm、swin、srad、
                          sdens、ions、calc_energy、cfac、fadd、df */ }
   pub fn PBESet::new(temp: f64) -> PBESet {}
   pub fn PBESet::load<T: AsRef<Path>>(file: T) -> Result<PBESet, serde_yaml::Error> {}
   // 写出 MM-PBSA Parameters 菜单的带注释 PB_settings.yaml
   pub fn PBESet::save<T: AsRef<Path>>(&self, file: T) {}

   // SA 参数（temp、srfm、swin、srad、gamma、press、bconc、sdens、dpos、grid 等）
   pub fn PBASet::new(temp: f64) -> PBASet {}
   pub fn PBASet::load<T: AsRef<Path>>(file: T) -> Result<PBASet, serde_yaml::Error> {}
   pub fn PBASet::save<T: AsRef<Path>>(&self, file: T) {}

   // 菜单中的具名 PB 预设：Default、FastScreening、FineMesh、Nonlinear
   pub fn PbePreset::all() -> [(PbePreset, &'static str, &'static str); 4] {}
   pub fn PbePreset::apply(&self, pbe: &mut PBESet) {}

settings模块
------------

settings模块负责 ``settings.ini`` 文件：查找位置（先当前目录，后可执行文件所在目录）及其读取方式。

**主要功能**:
- 读取 settings.ini
- 提供默认设置（``Settings::new`` ）
- 定位设置文件和可执行文件

.. code-block:: rust

   pub struct Settings { /* elec_screen、inter_entropy、radius_type、r_cutoff、fix_pbc、calc_mm、
                            calc_pbsa、gmx_path、cfac、fadd、df、pymol_path、n_kernels、
                            debug_mode、exit_on_error、use_gpu、gpu_precision、pb_fast_path、
                            last_opened */ }

   pub fn Settings::new() -> Settings {}
   pub fn Settings::from(settings_file: &PathBuf) -> Settings {}

   // 正在使用的 settings.ini：当前目录的文件，否则为可执行文件旁边的文件，都没有则为 None
   pub fn get_settings_in_use() -> Option<PathBuf> {}

   // 可执行文件旁边的 settings.ini
   pub fn get_base_settings() -> PathBuf {}

gmx模块
------------

gmx模块提供s_mmpbsa所需的Gromacs工具。这些工具来自内置的 gmx-rs-tools crate，在进程内运行；``settings.ini`` 中 ``gmx_path`` 指定的Gromacs程序仅在每个进程内工具失败时作为后备执行，且默认不启用。

**主要函数**:

.. code-block:: rust

   // 载入run input文件描述的体系（Gromacs 自身接受的全部 tpx 版本，即 58 及以后）；
   // `gmx dump` 仅作后备
   pub fn load_tpr(tpr_path: &str, settings: &Settings) -> TPR {}

   // 生成run input文件的默认索引分组
   pub fn make_ndx(options: &[&str], wd: &Path, settings: &Settings, f: &str, n: &str, o: &str) {}

   // 提取与处理轨迹（trjconv）
   pub fn trjconv(options: &[&str], wd: &Path, settings: &Settings, f: &str, s: &str, n: &str, o: &str, others: &[&str], verbose: bool) {}

   // 写出子集run input文件（convert-tpr）
   pub fn convert_tpr(options: &[&str], wd: &Path, settings: &Settings, s: &str, n: &str, o: &str) {}

parse_tpr模块
-------------

parse_tpr模块描述run input文件的体系：分子类型和分子块、Lennard-Jones参数、带电荷的原子、残基、参考温度、坐标、成键排除和显式1-4对。

**主要功能**:
- ``TPR::from_run_input`` ：用内置的 gmx-rs-tools 读取器读取run input文件，支持Gromacs自身接受的所有tpx版本
- ``TPR::from`` ：解析 ``gmx dump -s`` 的文本输出，即后备路径
- 提供对拓扑数据的访问接口

.. code-block:: rust

   pub struct TPR {
       pub name: String,
       pub n_atoms: usize,
       pub molecule_blocks_num: usize,
       pub molecule_blocks: Vec<MolBlock>,
       pub atom_types_num: usize,
       pub lj_sr_params: Vec<LJType>,   // 每个原子类型对的 LJ 参数
       pub molecule_types: Vec<MoleculeType>,
       pub temp: f64,                    // 参考温度 (K)，文件中没有时为 0
       pub coordinates: Array2<f64>,     // run input 文件的坐标 (A)
       pub fudge_qq: f64,                // 力场的静电 1-4 缩放因子
       pub exclusions: Vec<Vec<usize>>,  // 每个原子的成键排除
       pub pairs: Vec<Pair14>,           // 带自身 LJ 参数的显式 1-4 对
   }

   pub fn TPR::from_run_input(tpr_path: &str) -> Result<TPR, String> {}
   pub fn TPR::from(dump: &str) -> TPR {}

parse_ndx模块
-------------

parse_ndx模块负责解析Gromacs的NDX索引文件并提取分组。

**核心数据结构和函数**:

.. code-block:: rust

   // 一个索引分组；原子编号从 0 开始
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

read_traj、parse_gro 和 parse_pdb 模块
--------------------------------------

``read_traj`` 用 gmx-rs-tools 的流式读取器（``CoordinateReader`` ）读取轨迹，因此不需要安装Gromacs。``parse_gro`` 和 ``parse_pdb`` 读取单个结构，随后作为一帧计算。

.. code-block:: rust

   // 帧时间 (ps) 和坐标 (n_frames, n_atoms, 3)，单位 nm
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

atom_property、atom_radius 和 coefficients 模块
-----------------------------------------------

这些模块保存能量计算所需的按原子数据。

.. code-block:: rust

   pub struct AtomProperties {
       pub c6: Array2<f64>,                 // LJ 参数，[type_id, type_id]
       pub c12: Array2<f64>,
       pub at_map: HashMap<String, usize>,  // 原子类型名 -> 类型 id
       pub radius_type: String,
       pub atom_props: Vec<AtomProperty>,   // 每个原子一项
       pub exclusions: Vec<Vec<usize>>,     // 来自 run input 文件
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

   // 构建受体-配体复合物中原子的属性
   pub fn AtomProperties::from_tpr(tpr: &TPR, ndx_com: &BTreeSet<usize>) -> AtomProperties {}

   // 应用一个原子半径集："ff"、"amber"、"Bondi"、"mBondi" 或 "mBondi2"
   pub fn AtomProperties::apply_radius(&mut self, radius_type: &str, at_list: &Vec<String>) {}

   // 德拜-休克尔屏蔽因子 exp(-r / lambda_d)，关闭时为 1
   pub fn screening_method(r: f64, coeff: &Coefficients, use_screen: bool) -> f64 {}

prepare_apbs 和 apbs_runner 模块
--------------------------------

这些模块驱动内置的 APBS 求解器（``apbs/`` 下的 apbs-rs crate）；不使用外部APBS程序或子进程。

**prepare_apbs** ：在内存中构建一帧的 APBS 输入以及分子的网格。开启 ``pb_fast_path`` 时，``union_mesh_edges`` 给出所有帧共用的网格。

.. code-block:: rust

   // 一帧的 APBS 输入文本：复合物、受体和配体，各有一次溶剂化（SOL）和
   // 一次真空（VAC）的 ELEC 计算，以及一次 APOLAR（SAS）计算
   pub fn build_apbs_input_text(ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>,
                                coord: &ArrayView2<f64>, atom_radius: &Array1<f64>, pbe_set: &PBESet,
                                pba_set: &PBASet, f_name: &str, settings: &Settings,
                                fixed_boxes: Option<&MeshBoxes>) -> String {}

   // 输入中以 `mol 1/2/3` 引用的分子，直接由坐标构建
   pub fn build_molecules(aps: &AtomProperties, coord: &ArrayView2<f64>,
                          ndx_rec: &BTreeSet<usize>, ndx_lig: &Option<BTreeSet<usize>>) -> MemMols {}

   // 一帧的网格边界：(受体, 配体, 复合物)
   pub fn gen_mesh_edges(...) -> MeshBoxes {}

   // 所有帧边界的并集（pb_fast_path 的共用网格）
   pub fn union_mesh_edges(boxes: &[MeshBoxes]) -> MeshBoxes {}

**apbs_runner** ：APBS 的前端例程，在进程内运行一个输入的 ELEC 和 APOLAR 计算并返回按原子的数值（``run_apbs_in_process_text`` ）；它还保存上一帧的势，用于 ``pb_fast_path`` 的热启动。

utils模块
---------

utils模块提供了各种通用工具函数，供其他模块使用：解析残基范围（``range2list`` ）、读取交互输入（``get_input`` 、``get_input_selection`` ）、构造文件名（``append_new_name`` ）、氨基酸相关辅助函数（``resname_3to1`` 、``is_amino`` ）、配体周围的残基层（``get_residue_range_ca`` ）以及进度条的统一样式（``set_style`` ）。

内置crate
------------

- **apbs-generic** 、**apbs-mg** 、**apbs-pmgc** （``apbs/`` ）：APBS 的 Rust 移植版（apbs-rs），版本3.4.1，BSD-2-Clause 许可。PB方程由 ``apbs-mg`` 的多重网格求解器和 ``apbs-pmgc`` 的求解内核求解；GPU多重网格路径为 ``apbs_pmgc::gpu_mg`` 。与 gmx-rs-tools 一样，它们是本仓库内维护的 workspace 成员。
- **gmx-rs-tools** （``gmx-rs-tools/`` ）：Gromacs 工具 ``dump`` 、``trjconv`` 、``convert-tpr`` 和 ``make_ndx`` 的 Rust 移植版，包含 XTC、TRR、GRO、PDB、索引和run input文件格式。它是本仓库内维护的 workspace 成员，说明见 ``gmx-rs-tools/README.md`` 和 ``gmx-rs-tools/NOTES.md`` 。

关键数据结构
------------

结果保存在 ``SMResults`` / ``SMResult`` 中（见analysis模块），并以 Python pickle 格式写入 ``MMPBSA_<name>.sm`` 。一次运行的设置有两个来源：``Settings`` （``settings.ini`` ），以及用 ``-c`` 传入配置文件时的 ``Config`` ，后者的值覆盖对应的设置。

将s_mmpbsa作为库使用
--------------------

s_mmpbsa 是一个二进制crate：``Cargo.toml`` 没有声明库目标，``src/`` 中的模块都是私有的，因此其他Rust程序无法直接调用它的函数。请通过命令行使用本程序：配置文件（``s_mmpbsa -c config.yaml`` ）可以不带交互菜单地运行计算，分析模式（``s_mmpbsa -a MMPBSA_<name>.sm`` ）可以对已保存的结果重新分析。保存的 ``.sm`` 文件是 Python pickle，可以载入后做进一步分析：

.. code-block:: python

   import pickle

   with open("MMPBSA_system.sm", "rb") as f:
       results = pickle.load(f)["sm_results"]  # 每个体系一项：野生型、突变体

   wild_type = results[0]
   print(wild_type["mutation"], wild_type["times"], wild_type["dh"]["data"])

（文件的布局随程序版本而定；建议使用同一版本的分析模式读取。）

扩展s_mmpbsa
------------

如果您想扩展s_mmpbsa的功能，可以考虑以下几个方面：

1. **添加新的能量计算方法** ：MM能量在 mmpbsa 模块中计算，PB/SA项由内置的 APBS 求解器计算（由 prepare_apbs 和 apbs_runner 模块驱动）。

2. **支持新的输入文件格式** ：轨迹和结构文件由内置的 gmx-rs-tools crate 读取；新格式需在 ``read_traj`` 以及 fun_para_system 模块的轨迹预处理中接入。

3. **增强分析功能** ：可以在analysis模块中添加新的分析方法和可视化功能。

4. **优化性能** ：可以优化计算核心，提高计算速度和内存使用效率。

5. **添加新的溶剂化模型** ：PB参数在 parameters 模块中定义并传给内置的 APBS 求解器；其他模型需要在其旁边加入新的求解器。

贡献指南
--------

如果您想为s_mmpbsa项目做出贡献，请遵循以下步骤：

1. Fork GitHub仓库
2. 创建您的特性分支
3. 提交您的更改
4. 推送到您的分支
5. 创建新的Pull Request

在提交代码前，请确保您的代码符合项目的编码规范，并且通过了所有测试（``cargo test --workspace`` ）。

更多信息
--------

- :doc:`usage_zh`：使用指南
- :doc:`installation_zh`：安装说明
- :doc:`faq_zh`：常见问题解答
