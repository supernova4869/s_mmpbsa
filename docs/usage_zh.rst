========
使用指南
========

本文档详细介绍s_mmpbsa的各项功能和使用方法，帮助您充分利用该工具进行结合自由能计算。

命令行选项
----------

``s_mmpbsa -h`` 打印的选项：

.. code-block:: text

   Usage: s_mmpbsa [OPTIONS]

   Options:
     -f <md.xtc>                   input xtc file path
     -s <md.tpr>                   input tpr file path
     -n <index.ndx>                input ndx file path
     -a, --analyze <ANALYZE>       enter analysis mode
     -c, --config [<config.yaml>]  assign config file path
     -v, --version                 show version info
     -h, --help                    Print help

- ``-s`` ：run input（tpr）文件。程序不接受位置参数，请用 ``-s`` 传入；省略 ``-s`` 时，s_mmpbsa会在启动时询问tpr文件路径（输入 ``o`` 可直接载入上次打开的文件）。
- ``-f`` ：轨迹文件（``xtc``、``trr``，或以 ``gro``/``pdb`` 给出的单个结构）；``-n`` ：索引文件。两者都是可选项，也可以在第一个交互菜单中指定。
- ``-a`` ：要分析的已完成的计算所保存的结果文件（``MMPBSA_<name>.sm`` ）；见 :ref:`analysis-mode-zh`。
- 不带参数的 ``-c`` 会在当前目录写出一个带注释的模板 ``config.yaml`` 然后退出；``-c config.yaml`` 则跳过交互菜单直接完成整个计算（见 :ref:`config-file-zh`）。
- ``-v`` （或 ``--version`` ）显示带有版本号的欢迎信息后退出。

交互式命令行界面
----------------

s_mmpbsa的交互式界面分为以下四个阶段：

1. **MM-PBSA Files** ：载入run input文件、轨迹文件和索引文件
2. **Trajectory Parameters** ：选择受体组、配体组、时间范围和时间间隔
3. **MM-PBSA Parameters** ：设置计算参数
4. **MM-PBSA analysis** ：分析并可视化结果

在菜单中输入 ``-10`` 返回上一步（在MM-PBSA Files菜单输入 ``-10`` 则退出程序）。菜单选择项后可以带 ``#`` 注释。

MM-PBSA Files
-------------

.. code-block:: text

   -10 Exit program
    -5 Toggle whether to enable GPU calculations
    -4 Set number of parallel kernels
    -3 Toggle whether to do PBSA calculations
    -2 Toggle whether to do MM calculations
    -1 Toggle whether to use debug mode
     0 Go to next step
     1 Assign trajectory file (xtc, trr, pdb, gro)
     2 Assign index file (ndx)

1. **指定轨迹文件** （选项1）：默认值为 ``?md.xtc`` ，其中 ``?`` 表示与tpr文件相同的目录。轨迹文件（``xtc`` 、``trr`` ）会在下一步中进行处理；``gro`` 或 ``pdb`` 文件则原样使用，作为单个结构（对于含多个MODEL的 ``pdb`` 文件，每个MODEL作为一帧），例如用于给对接构象重新打分。对于这类单结构输入，时间范围、时间间隔和PBC处理均不起作用。
2. **指定索引文件** （选项2）：默认值为 ``?index.ndx`` 。如果该文件不存在，s_mmpbsa会根据tpr文件生成默认的索引分组。
3. **进入下一步** （选项0）：两个文件都指定后可用。
4. 各开关的初始状态来自 ``settings.ini`` （``use_gpu`` 、``n_kernels`` 、``mm``/``pbsa`` 、``debug_mode`` ）。用选项 ``-4`` 设置的内核数作用于随后的计算。

Trajectory Parameters
---------------------

.. code-block:: text

   -10 Return
    -1 Toggle whether to fix PBC conditions
     0 Go to next step
     1 Select receptor group
     2 Select ligand group
     3 Set start time to analyze
     4 Set end time to analyze
     5 Set time interval
     6 Set IE sampling rate multiple

1. **选择受体组** （选项1）和 **选择配体组** （选项2）：程序会列出各分组及其编号，输入一个编号即可。在选择配体组时直接回车表示不选择配体，此时计算变为仅受体本身的溶剂化能计算（菜单显示 ``solvation only`` ）。
2. **设置起始时间/结束时间/时间间隔** （选项3、4、5），单位均为ns：起始时间默认为0，结束时间默认为轨迹末尾（直接回车），时间间隔默认为1 ns，即每1 ns分析一帧。
3. **设置IE采样倍数** （选项6）仅在开启相互作用熵方法时显示：熵计算所用的帧按"时间间隔 / 倍数"采样（默认为10，例如时间间隔为1 ns时每0.1 ns采样一帧）。
4. **切换是否修复PBC** （选项-1）：开启时，提取出的轨迹用 ``-pbc cluster -center`` 组装复合物并居中；关闭时只还原完整分子（``-pbc whole`` ）。随后进行拟合（rot+trans）以去除整体的旋转和平动。
5. **进入下一步** （选项0）会对轨迹进行处理并写出中间文件：

   - ``.MMPBSA_<traj>_pbc.xtc`` （开启PBC修复）或 ``.MMPBSA_<traj>_whole.xtc`` （关闭）：提取出的受体-配体复合物轨迹
   - ``.MMPBSA_<tpr>.tpr`` 和 ``.MMPBSA_<index>.ndx`` ：提取出的复合物的run input文件和索引文件
   - ``.MMPBSA_<traj>.xtc`` ：计算所用的轨迹
   - ``.MMPBSA_<traj>_struct.gro`` ：其初始结构

   s_mmpbsa会打印提示 ``vmd .MMPBSA_<traj>_struct.gro .MMPBSA_<traj>.xtc`` ：处理后的轨迹可能与实际情况有偏差，请在信任计算结果之前，用VMD等可视化软件仔细检查。

MM-PBSA Parameters
------------------

.. code-block:: text

   -10 Return
    -4 Output PBSA parameters
    -3 Output LJ parameters
    -2 Output initial structure (in tpr)
    -1 Output atomic properties
     0 Start MM-PBSA calculation
     1 Whether use electric screening method
     2 Whether use interaction entropy method
     3 Select residues list for alanine scanning
     4 Select atom radius type
     5 Input atom distance cutoff for MM calculation (A)
     6 Input coarse grid expand factor (cfac)
     7 Input fine grid expand amount (fadd)
     8 Input fine mesh spacing (df)
     9 Load a PB parameter preset
    10 Prepare PB parameters for APBS
    11 Prepare SA parameters for APBS

1. **静电屏蔽方法** （选项1，默认开启）：静电项按移动离子的德拜-休克尔因子进行屏蔽（J. Chem. Inf. Model. 2021, 61, 2454）。
2. **相互作用熵方法** （选项2，默认开启）：用相互作用熵（IE）方法计算熵项-TΔS（J. Chem. Phys. 2017, 146, 124124）。关闭后不再需要密集采样的IE帧，计算会快很多。
3. **丙氨酸扫描残基列表** （选项3）：见 :ref:`alanine-scanning-zh`。
4. **原子半径类型** （选项4）：``0`` ff（由力场得到的半径）、``1`` amber、``2`` Bondi、``3`` mBondi（默认）、``4`` mBondi2。半径用于PB和SA计算。
5. **MM计算的原子距离截断** （选项5）：距离超过该值（Å）的受体-配体原子对将被跳过；默认值 ``0`` 表示不截断。
6. **粗网格扩展因子、细网格扩展量、细网格间距** （选项6、7、8）：PB网格设置 ``cfac`` （默认1.5）、``fadd`` （默认5 Å）和 ``df`` （默认0.5 Å），用于每一帧。``df`` 越小精度越高、速度越慢。
7. **PB参数预设** （选项9）：``default`` （线性PB、mdh边界、smol表面、spl4电荷、df = 0.5 Å）、``fast`` （粗网格，df = 1.0 Å，用于快速扫描体系）、``fine`` （密网格，df = 0.25 Å）和 ``npbe`` （非线性PB方程，用于高电荷体系）。``fast`` 、``fine`` 和 ``npbe`` 只修改各自的字段（网格间距或PB方程），您设置的其他参数保持不变；``default`` 将PB参数重置为默认值，但保留温度和网格填充（``cfac`` 、``fadd`` ）。
8. **为APBS准备PB参数/SA参数** （选项10和11）：在当前目录写出 ``PB_settings.yaml`` （带注释）和 ``SA_settings.yaml`` 。编辑该文件后，在s_mmpbsa中按回车即可重新载入；拼写错误的取值会被拒绝，并列出有效选项。见 :ref:`pb-sa-parameters-zh`。
9. **输出** （选项-1至-4）：把原子属性（``.paras_atom_properties.txt`` ）、初始结构（``.init_coordinate.txt`` ）、Lennard-Jones参数（``.paras_LJ.txt`` ）和全部PBSA参数（``.paras_pbsa.txt`` ）写到当前目录，例如用于检查原子电荷和半径。

.. _pb-sa-parameters-zh:

PB和SA参数
~~~~~~~~~~

PB和SA参数中的温度取自run input文件（第一个温度耦合组的参考温度；tpr文件中没有温度时为298.15 K）。

``PB_settings.yaml`` （以下取值为默认值）：

.. list-table::
   :header-rows: 1

   * - 键
     - 含义
   * - ``temp``
     - 温度（K）
   * - ``pdie`` / ``sdie``
     - 溶质（2）/ 溶剂（78.4）介电常数
   * - ``pb_solver``
     - PB方程：``lpbe`` （线性，推荐）或 ``npbe`` （非线性）
   * - ``bcfl``
     - 边界条件：``zero`` 、``sdh`` 、``mdh`` （默认）、``focus`` 、``mem`` 、``map``
   * - ``srfm``
     - 表面定义：``mol`` 、``smol`` （默认）、``spline`` 、``spline3`` 、``spline4`` 、``sacc``
   * - ``chgm``
     - 电荷映射：``tril`` 、``spl2`` 、``spl4`` （默认）
   * - ``swin`` / ``srad`` / ``sdens``
     - 样条窗口（0.3 Å）、探针半径（1.4 Å）、表面密度（10）
   * - ``ions``
     - 移动离子，每种离子一个 ``charge`` （e）/ ``conc`` （M）/ ``radius`` （Å）块；默认为0.15 M的+1（0.95 Å）和-1（1.81 Å）离子
   * - ``calc_energy``
     - ``no`` 、``total`` 或 ``comps`` ；s_mmpbsa需要 ``comps`` 的按原子数值
   * - ``cfac`` / ``fadd`` / ``df``
     - 网格设置；使用配置文件时取自此处，交互模式下取自选项6、7、8

``SA_settings.yaml`` ：

.. list-table::
   :header-rows: 1

   * - 键
     - 含义
   * - ``temp``
     - 温度（K）
   * - ``srfm``
     - 溶剂表面或体积模型：``sacc`` （默认）、``mol`` 、``smol`` 、``spline`` 、``spline3`` 、``spline4``
   * - ``swin`` / ``srad`` / ``sdens``
     - 样条窗口（0.3 Å）、探针半径（1.4 Å）、表面点密度（10）
   * - ``gamma``
     - 表面张力，0.0226778 kJ/mol/Å²（AMBER的 ``surften`` ）
   * - ``bconc``
     - 非极性项的偏移量，3.84982 kJ/mol（AMBER的 ``surfoff`` ）：SA项为 ``gamma × SASA + bconc`` ，每个分子加入一次
   * - ``press``
     - 体积项的压力，0 kJ/mol/Å³
   * - ``dpos`` / ``grid``
     - 体积积分网格间距（0.2 Å）和显式积分网格（保持 ``[0.1, 0.1, 0.1]`` ）
   * - ``calc_force`` / ``calc_energy``
     - 非极性力（``false`` ）和非极性能量输出（``comps`` ）

执行计算
--------

MM-PBSA Parameters菜单的选项 **0** 会询问体系名称（默认为 ``system`` ）并开始计算。进度条显示当前时间、当前ΔH和预计剩余时间。MM部分（开启时先计算相互作用熵）先对整条轨迹计算完毕，然后逐帧求解PB/SA项。

计算完成后生成：

- ``MMPBSA_<name>.sm`` ：全部结果（分析模式需要该文件）。该文件为Python pickle格式，也可以用 ``pickle.load`` 载入，对其中保存的能量做进一步分析。
- ``.MMPBSA_time_cost_<name>.txt`` ：计算的耗时（秒）
- 开启 ``debug_mode`` 时，PB/SA计算的中间文件（PQR文件、APBS输入和求解器输出）保存在 ``<name>/`` 目录中

随后s_mmpbsa进入分析菜单。如果某一帧的PB/SA计算失败，程序会报告错误，该帧按零计入并给出醒目的警告（在 ``settings.ini`` 中设置 ``exit_on_error = "y"`` 可改为以非零退出码停止）；如果所有帧都失败，则计算中止。

.. _analysis-menu-zh:

结果分析
--------

.. code-block:: text

   -1 Write residue-wised binding energy at specific time to pdb file
    0 Exit program
    1 View binding energy summary
    2 Output binding energy by trajectory
    3 Output binding energy by residue at specific time
    4 Output ligand binding energy by atom at specific time

对于"输出的时间段"，可以输入单个时间点（如 ``40`` ）或用 ``-`` 分隔的时间段（如 ``3-5`` ）；直接回车则使用全部帧（平均值）。所有能量单位均为kJ/mol。

.. list-table::
   :header-rows: 1

   * - 选项
     - 输入
     - 结果
   * - ``-1``
     - 时间
     - ``MMPBSA_binding_energy_<name>.pdb`` ：每个原子的B因子列填入其反号（即取负）的按原子结合能，并在所选时间（范围）内取平均；坐标为所选范围内的最后一帧。同时写出 ``MMPBSA_binding_energy_<name>.pml`` ，当 ``settings.ini`` 中 ``pymol_path`` 指定的PyMOL可用时，由PyMOL渲染图片（``MMPBSA_binding_energy_<name>.png`` ）；未配置PyMOL时只写出pdb和pml文件，可之后在PyMOL中运行该脚本。
   * - ``1``
     - 时间段
     - 屏幕上的摘要：ΔH、ΔMM、ΔPB、ΔSA、Δelec和ΔvdW（平均值 ± 标准差），开启相互作用熵时还有-TΔS、ΔG和Ki；写入 ``MMPBSA_<name>(<t0>-<t1>ns).csv`` 。
   * - ``2``
     - 无
     - ``MMPBSA_<name>_traj.csv`` ：每一帧的能量项；``MMPBSA_<name>_ΔH_traj.png`` ：ΔH曲线（musl静态Linux版本不绘图）。
   * - ``3``
     - 时间段、残基范围
     - ``MMPBSA_<name>_res_<range>.csv`` ：所选时间点下每个残基（其原子之和）的结合能。残基范围的输入形式如 ``1-3, 5`` ；回车选择全部残基，输入 ``?`` 可列出残基。
   * - ``4``
     - 无
     - ``MMPBSA_<name>_ligand.pdb`` ：第一帧中配体原子的按原子结合能（不取反）填入B因子列。仅溶剂化能计算中没有配体，不可用。
   * - ``0``
     - 无
     - 退出程序。

.. _analysis-mode-zh:

分析模式
--------

分析模式可以对已保存的计算结果重新分析，而无需重新计算：

.. code-block:: bash

   s_mmpbsa -a MMPBSA_<name>.sm

体系名称取自文件名，无需其他输入，直接进入上述分析菜单。丙氨酸扫描的结果（野生型和全部突变体）保存在同一个文件中，因此每个分析选项都会作用于每一个体系；突变体的输出带有突变名称后缀，例如 ``MMPBSA_<name>-D29A(0-10ns).csv`` 。

.. _alanine-scanning-zh:

丙氨酸扫描
----------

s_mmpbsa可以将蛋白质残基突变为丙氨酸，在一次运行中计算野生型和每个突变体的结合自由能。MM-PBSA Parameters菜单的选项 **3** 打开残基选择：

.. code-block:: text

   -1 Clear residues list
    0 Return
    1 Select residues within the first layer (0-4 A)
    2 Select residues within the second layer (4-6 A)
    3 Select residues within the third layer (6-8 A)
    4 Select residues within specific distance
    5 Directly input residues list

- 选项1至3按受体残基Cα原子到配体的距离选择残基（分层，ACS Catal. 2024, 14, 15, 11447–11456）；选项4要求输入距离；选项5要求输入残基列表，如 ``12,30-35`` 。
- 默认不突变任何残基。只有标准氨基酸会被突变（甘氨酸和丙氨酸本身除外）；所选残基在菜单中显示为如 ``D29A, D130A`` 的形式。
- 选项 **-1** 清空列表，选项 **0** 返回MM-PBSA Parameters菜单，在那里用选项 **0** 开始计算：先计算野生型，再依次计算每个突变体。

野生型和突变体的能量保存在同一个 ``MMPBSA_<name>.sm`` 文件中，因此突变的结合能变化即分析输出中突变体与野生型之差（例如 ``MMPBSA_<name>-D29A(0-10ns).csv`` 与 ``MMPBSA_<name>(0-10ns).csv`` ）。

.. _config-file-zh:

使用配置文件的批量模式
----------------------

无需交互菜单即可完成整个计算：

.. code-block:: bash

   # 在当前目录写出带注释的模板，然后退出
   s_mmpbsa -c

   # 编辑config.yaml，然后运行（无需交互输入）
   s_mmpbsa -c config.yaml

   # 之后分析结果
   s_mmpbsa -a MMPBSA_<name>.sm

模板中对每个字段都有说明。模板按其自身当前的取值写出（例如 ``use_gpu: true`` 和 ``pb_fast_path: false`` ），而配置文件中的值会覆盖 ``settings.ini`` 中对应的条目，请按需修改。最重要的几项：

``program_set``
   ``sys_name`` ；``tpr`` 、``trj`` 和 ``ndx`` （索引文件不存在时会自动生成）；``calc_mm`` 和 ``calc_pbsa`` ；``debug`` ；``use_gpu`` 、``gpu_precision`` 和 ``pb_fast_path`` ；``show_progress`` （轨迹处理的进度条）；``ala_scan_range`` （丙氨酸扫描的残基，如 ``"12,30-35"`` ；为空表示不扫描）。
``mm_set``
   ``rec_grp`` 和 ``lig_grp`` ，索引分组的 **名称** （``lig_grp`` 为空表示仅计算溶剂化能）；``start_time`` 、``end_time`` 和 ``dt`` ，单位ns；``ie_multiple`` ；``cutoff`` （``.inf`` 表示不截断）；``electric_screening`` ；``interaction_entropy`` ；``fix_pbc`` ；``radius_type`` （``ff`` 、``amber`` 、``Bondi`` 、``mBondi`` 或 ``mBondi2`` ）。
``pbe_set`` 和 ``pba_set``
   PB和SA参数，键与 ``PB_settings.yaml`` 和 ``SA_settings.yaml`` 相同（见 :ref:`pb-sa-parameters-zh`）。

配置文件中的值会覆盖 ``settings.ini`` 中对应的条目（``debug_mode`` 、``use_gpu`` 、``gpu_precision`` 、``pb_fast_path`` 、``mm``/``pbsa`` 、``r_cutoff`` 、``fix_pbc`` 、``do_elec_screen`` 、``do_inter_entropy`` 、``radius_type`` 、``cfac``/``fadd``/``df`` ）；线程数（``n_kernels`` ）和 ``exit_on_error`` 仍然取自 ``settings.ini`` 。拼写错误的取值会报告错误并列出有效选项，s_mmpbsa会提示编辑文件后按回车重新载入。计算完成后保存结果并退出程序。

settings.ini
------------

s_mmpbsa在启动时读取 ``settings.ini`` ：优先使用当前目录下的文件，否则使用可执行文件所在目录下的文件；两者都不存在时使用内置默认值。该文件为TOML语法，随程序发布的文件中每一行都带有注释。

.. list-table::
   :header-rows: 1

   * - 键
     - 默认值
     - 含义
   * - ``do_elec_screen``
     - ``"y"``
     - MM项的静电屏蔽；MM-PBSA Parameters选项1的初始状态
   * - ``do_inter_entropy``
     - ``"y"``
     - 相互作用熵；MM-PBSA Parameters选项2的初始状态
   * - ``radius_type``
     - ``3``
     - 原子半径集：``0`` ff、``1`` amber、``2`` Bondi、``3`` mBondi、``4`` mBondi2
   * - ``r_cutoff``
     - ``0``
     - MM计算的截断距离（Å），``0`` 表示不截断
   * - ``fix_pbc``
     - ``"y"``
     - 先修正轨迹的周期性边界条件；即 Trajectory Parameters 菜单选项 ``-1`` 的初始状态
   * - ``mm`` / ``pbsa``
     - ``"y"``
     - 是否计算MM项 / PB/SA项（也接受旧名称 ``calc_mm`` 和 ``calc_pbsa`` ）
   * - ``cfac`` / ``fadd`` / ``df``
     - ``1.5`` / ``5`` / ``0.5``
     - PB网格：粗网格扩展因子、细网格填充（Å）、细网格间距（Å）
   * - ``n_kernels``
     - ``16``
     - 一次计算使用的并行线程数；MM-PBSA Files菜单的选项 ``-4`` 可为随后的计算修改它
   * - ``use_gpu``
     - ``"n"``
     - 在GPU上运行MM逐对计算内核和PB多重网格求解器，不可用时自动回退到CPU
   * - ``gpu_precision``
     - ``"fp64"``
     - GPU浮点精度：``"fp64"`` （双精度，需要GPU支持 ``SHADER_F64`` ）或 ``"fp32"`` （单精度，所有GPU包括AMD均可）
   * - ``pb_fast_path``
     - ``"n"``
     - 优化的PB路径：所有帧共用一个网格、并行系数填充、GPU缓冲区复用、缓存延拓权重（默认关闭）
   * - ``gmx_path``
     - 空
     - Gromacs程序，仅当内置工具无法处理某个run input文件时作为后备使用；默认为空（不启用）
   * - ``pymol_path``
     - ``"pymol"``
     - 用于渲染B因子图片的PyMOL可执行文件
   * - ``debug_mode``
     - ``"n"``
     - 保留中间文件
   * - ``exit_on_error``
     - ``"n"``
     - PB/SA计算某一帧失败时以非零退出码停止，而不是按零计入
   * - ``last_opened``
     - 无
     - 上次打开的tpr文件，由程序自动更新（在tpr提示处输入 ``o`` 可重新使用）

"默认值"一列为随程序发布的 ``settings.ini`` 中的取值。键缺省时改用内置默认值，与之不同的只有 ``n_kernels`` （1）；完全找不到 ``settings.ini`` 时 ``pymol_path`` 也未设置，因此请把随程序发布的文件放在可执行文件旁边。

计算结果解读
------------

s_mmpbsa报告以下能量项（单位均为kJ/mol）：

- **ΔH** ：焓变，``ΔH = ΔMM + ΔPB + ΔSA``
- **ΔMM** ：受体与配体之间的分子力学相互作用能，``ΔMM = Δelec + ΔvdW``
- **Δelec** / **ΔvdW** ：静电（开启屏蔽方法时含屏蔽因子）和范德华相互作用能
- **ΔPB** ：极性溶剂化贡献（PB能量差 ``溶剂 − 真空`` ）
- **ΔSA** ：非极性溶剂化贡献，由溶剂可及表面积得到（``gamma × SASA`` 加上每个分子的常数偏移）
- **-TΔS** ：相互作用熵方法的熵贡献（仅在开启时计算）
- **ΔG** ：``ΔG = ΔH - TΔS`` ；以及 **Ki** ：对应的抑制常数，单位nM，``Ki = exp(ΔG/RT) × 10⁹``

各数值均为 ``复合物 − (受体 + 配体)`` 之差。结合自由能的负值越大，表示结合越强。

在仅计算溶剂化能（没有配体组）时，ΔH为受体组自身的非键能量与其溶剂化能之和，不计算熵项。

注意事项
--------

1. **轨迹质量** ：请用可视化软件检查处理后的轨迹（``.MMPBSA_<traj>_struct.gro`` 和 ``.MMPBSA_<traj>.xtc`` ），对于多链结合体系尤其如此。

2. **索引文件** ：确保索引文件包含正确的受体和配体组。分组编号从0开始。

3. **参数选择** ：对于不同的系统，可能需要调整参数以获得更准确的结果。

4. **并行计算** ：在settings.ini中设置适当的 ``n_kernels`` 值可以利用多核CPU加速计算；MM-PBSA Files菜单的选项 ``-4`` 可为随后的计算修改该值。

5. **结果验证** ：建议与实验数据或其他计算方法的结果进行比较，验证计算结果的可靠性。

更多信息
--------

- :doc:`quick_start_zh`：快速入门指南
- :doc:`installation_zh`：安装说明
- :doc:`api_zh`：API文档（适用于开发者）
- :doc:`faq_zh`：常见问题解答
