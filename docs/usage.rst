========
Usage
========

This document details the functions and usage methods of s_mmpbsa, to help you make full use of this tool for binding free energy calculations.

Command Line Options
--------------------

The options printed by ``s_mmpbsa -h``:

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

- ``-s``: the run input (tpr) file. There is no positional argument: pass it with ``-s``. When ``-s`` is omitted, s_mmpbsa asks for the tpr path first (enter ``o`` to load the last-opened file).
- ``-f``: the trajectory file (``xtc``, ``trr``, or a single structure as ``gro``/``pdb``), and ``-n``: the index file. Both are optional and can also be assigned in the first interactive menu.
- ``-a``: the saved result file of a finished calculation (``MMPBSA_<name>.sm``) to analyze; see :ref:`analysis-mode`.
- ``-c`` without a value writes a commented template ``config.yaml`` to the current directory and exits. ``-c config.yaml`` runs the whole calculation without the interactive menus (see :ref:`config-file`).
- ``-v`` (or ``--version``) prints the banner with the version number and exits.

Interactive Command Line Interface
----------------------------------

s_mmpbsa's interactive interface consists of four stages:

1. **MM-PBSA Files**: load the run input, trajectory and index files
2. **Trajectory Parameters**: select the receptor and ligand groups, the time range and the interval
3. **MM-PBSA Parameters**: set the parameters of the calculation
4. **MM-PBSA analysis**: analyze and visualize the results

Entering ``-10`` at a menu goes back one step (``-10`` at the MM-PBSA Files menu exits the program). Menu selections may carry ``#`` comments.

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

1. **Assign trajectory file** (option 1): the default is ``?md.xtc``, where ``?`` means the same directory as the tpr file. A trajectory (``xtc``, ``trr``) is processed in the next step; a ``gro`` or ``pdb`` file is used as it is, as a single structure (for a ``pdb`` file with several models, each model is one frame), e.g. to rescore a docking pose. No time range, interval or PBC fixing applies to such a single-structure input.
2. **Assign index file** (option 2): the default is ``?index.ndx``. If the file does not exist, the default index groups are generated from the tpr file.
3. **Go to next step** (option 0): available once both files are assigned.
4. The toggles start from the values in ``settings.ini`` (``use_gpu``, ``n_kernels``, ``mm``/``pbsa``, ``debug_mode``). A kernel number set with option ``-4`` is used by the calculation that follows.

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

1. **Select receptor group** (option 1) and **select ligand group** (option 2): the groups are listed with their numbers, input one number. Pressing Enter at the ligand group selects no ligand, and the calculation becomes a solvation energy calculation of the receptor alone (the menu then shows "solvation only").
2. **Set start time / end time / time interval** (options 3, 4 and 5), all in ns: the start time defaults to 0, the end time defaults to the end of the trajectory (press Enter), and the interval defaults to 1 ns, i.e. one frame is analyzed every 1 ns.
3. **Set IE sampling rate multiple** (option 6) is only shown when the interaction entropy method is on: the frames used by the entropy calculation are sampled every "interval / multiple" (default 10, e.g. every 0.1 ns for an interval of 1 ns).
4. **Toggle whether to fix PBC conditions** (option -1): when on, the extracted trajectory is assembled and centered with ``-pbc cluster -center``; when off, only whole molecules are restored (``-pbc whole``). The result is then fitted (rot+trans) to remove the overall rotation and translation.
5. **Go to next step** (option 0) processes the trajectory and writes the intermediate files:

   - ``.MMPBSA_<traj>_pbc.xtc`` (PBC fixing on) or ``.MMPBSA_<traj>_whole.xtc`` (off): the extracted receptor-ligand complex
   - ``.MMPBSA_<tpr>.tpr`` and ``.MMPBSA_<index>.ndx``: run input file and index of the extracted complex
   - ``.MMPBSA_<traj>.xtc``: the trajectory the calculation runs on
   - ``.MMPBSA_<traj>_struct.gro``: its initial structure

   s_mmpbsa prints the hint ``vmd .MMPBSA_<traj>_struct.gro .MMPBSA_<traj>.xtc``: the processed trajectory may deviate from reality, so check it with a visualization program such as VMD before trusting the results.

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

1. **Electric screening method** (option 1, on by default): the electrostatic term is screened by the Debye-Hückel factor of the mobile ions (J. Chem. Inf. Model. 2021, 61, 2454).
2. **Interaction entropy method** (option 2, on by default): calculates the entropy term -TΔS with the interaction entropy (IE) method (J. Chem. Phys. 2017, 146, 124124). Turning it off speeds the calculation up a lot, since the densely sampled IE frames are then not needed.
3. **Residues list for alanine scanning** (option 3): see :ref:`alanine-scanning`.
4. **Atom radius type** (option 4): ``0`` ff (radii derived from the force field), ``1`` amber, ``2`` Bondi, ``3`` mBondi (default), ``4`` mBondi2. The radii are used by the PB and SA calculations.
5. **Atom distance cutoff for MM calculation** (option 5): receptor-ligand pairs farther apart than this distance (Å) are skipped; the default ``0`` means no cutoff.
6. **Coarse grid expand factor, fine grid expand amount, fine mesh spacing** (options 6, 7 and 8): the PB grid settings ``cfac`` (default 1.5), ``fadd`` (default 5 Å) and ``df`` (default 0.5 Å), used for every frame. A smaller ``df`` is more accurate and slower.
7. **PB parameter preset** (option 9): ``default`` (linear PB, mdh boundary, smol surface, spl4 charges, df = 0.5 Å), ``fast`` (coarse mesh, df = 1.0 Å, for quickly scanning a system), ``fine`` (dense mesh, df = 0.25 Å) and ``npbe`` (nonlinear PB equation, for highly charged systems). ``fast``, ``fine`` and ``npbe`` only change their own field (the mesh spacing or the PB equation); everything else you configured is kept. ``default`` resets the PB parameters to their defaults, keeping the temperature and the grid padding (``cfac``, ``fadd``).
8. **Prepare PB parameters / SA parameters for APBS** (options 10 and 11): write ``PB_settings.yaml`` (commented) and ``SA_settings.yaml`` to the current directory. Edit the file, then press ENTER in s_mmpbsa to reload it; a misspelled value is rejected with the list of the valid choices. See :ref:`pb-sa-parameters`.
9. **Output** (options -1 to -4): write the atomic properties (``.paras_atom_properties.txt``), the initial structure (``.init_coordinate.txt``), the Lennard-Jones parameters (``.paras_LJ.txt``) and all PBSA parameters (``.paras_pbsa.txt``) to the current directory, e.g. to check the atom charges and radii.

.. _pb-sa-parameters:

PB and SA parameters
~~~~~~~~~~~~~~~~~~~~

The temperature of the PB and SA parameters is taken from the run input file (the reference temperature of the first coupling group, 298.15 K when the tpr file carries none).

``PB_settings.yaml`` (the values below are the defaults):

.. list-table::
   :header-rows: 1

   * - Key
     - Meaning
   * - ``temp``
     - temperature (K)
   * - ``pdie`` / ``sdie``
     - solute (2) / solvent (78.4) dielectric constant
   * - ``pb_solver``
     - PB equation: ``lpbe`` (linear, recommended) or ``npbe`` (nonlinear)
   * - ``bcfl``
     - boundary condition: ``zero``, ``sdh``, ``mdh`` (default), ``focus``, ``mem``, ``map``
   * - ``srfm``
     - surface definition: ``mol``, ``smol`` (default), ``spline``, ``spline3``, ``spline4``, ``sacc``
   * - ``chgm``
     - charge mapping: ``tril``, ``spl2``, ``spl4`` (default)
   * - ``swin`` / ``srad`` / ``sdens``
     - spline window (0.3 Å), solvent probe radius (1.4 Å), surface density (10)
   * - ``ions``
     - mobile ions, one ``charge`` (e) / ``conc`` (M) / ``radius`` (Å) block per species; 0.15 M of +1 (0.95 Å) and -1 (1.81 Å) ions by default
   * - ``calc_energy``
     - ``no``, ``total`` or ``comps``; s_mmpbsa needs the per-atom values of ``comps``
   * - ``cfac`` / ``fadd`` / ``df``
     - grid settings; with a config file they are taken from here, in the interactive mode from the options 6, 7 and 8

``SA_settings.yaml``:

.. list-table::
   :header-rows: 1

   * - Key
     - Meaning
   * - ``temp``
     - temperature (K)
   * - ``srfm``
     - model of the solvent surface or volume: ``sacc`` (default), ``mol``, ``smol``, ``spline``, ``spline3``, ``spline4``
   * - ``swin`` / ``srad`` / ``sdens``
     - spline window (0.3 Å), probe radius (1.4 Å), surface point density (10)
   * - ``gamma``
     - surface tension, 0.0226778 kJ/mol/Å² (AMBER ``surften``)
   * - ``bconc``
     - offset of the nonpolar term, 3.84982 kJ/mol (AMBER ``surfoff``): the SA term is ``gamma × SASA + bconc``, added once per molecule
   * - ``press``
     - pressure of the volume term, 0 kJ/mol/Å³
   * - ``dpos`` / ``grid``
     - spacing of the volume integration grid (0.2 Å) and the explicit integration grid (keep ``[0.1, 0.1, 0.1]``)
   * - ``calc_force`` / ``calc_energy``
     - apolar forces (``false``) and apolar energy output (``comps``)

Executing the Calculation
-------------------------

Option **0** of the MM-PBSA Parameters menu asks for the system name (default ``system``) and runs the calculation. A progress bar shows the current time, the current ΔH and the estimated remaining time. The MM part (interaction entropy first, when enabled) runs for the whole trajectory before the PB/SA terms, which are solved frame by frame.

When the calculation finishes:

- ``MMPBSA_<name>.sm``: all results (needed by the analysis mode). The file is written in the Python pickle format, so it can also be loaded with ``pickle.load`` for a further analysis of the stored energies.
- ``.MMPBSA_time_cost_<name>.txt``: the wall time of the calculation in seconds
- with ``debug_mode`` on, the intermediate PQR files, APBS inputs and solver outputs of the PB/SA calculation in the ``<name>/`` directory

s_mmpbsa then enters the analysis menu. If a PB/SA frame fails, the error is reported and the frame counts as zero with a prominent warning (set ``exit_on_error = "y"`` in ``settings.ini`` to stop with a non-zero exit code instead); if every frame fails, the calculation is aborted.

.. _analysis-menu:

Result Analysis
---------------

.. code-block:: text

   -1 Write residue-wised binding energy at specific time to pdb file
    0 Exit program
    1 View binding energy summary
    2 Output binding energy by trajectory
    3 Output binding energy by residue at specific time
    4 Output ligand binding energy by atom at specific time

For "the time period to output", input a single time point (e.g. ``40``) or a period split by ``-`` (e.g. ``3-5``); pressing Enter uses all the frames (the average). All energies are in kJ/mol.

.. list-table::
   :header-rows: 1

   * - Option
     - Input
     - Result
   * - ``-1``
     - time
     - ``MMPBSA_binding_energy_<name>.pdb``: the B-factor column of every atom is filled with its inverted (i.e. negated) per-atom binding energy, averaged over the selected time (range); the coordinates are those of the last selected frame. The companion ``MMPBSA_binding_energy_<name>.pml`` renders the figure with PyMOL (``MMPBSA_binding_energy_<name>.png``), when the PyMOL named by ``pymol_path`` in ``settings.ini`` is available; without a configured PyMOL only the pdb and pml files are written, so the script can be run in PyMOL later.
   * - ``1``
     - time period
     - the summary on the screen: ΔH, ΔMM, ΔPB, ΔSA, Δelec and ΔvdW (average ± standard deviation), and with the interaction entropy on also -TΔS, ΔG and Ki; written to ``MMPBSA_<name>(<t0>-<t1>ns).csv``.
   * - ``2``
     - -
     - ``MMPBSA_<name>_traj.csv``: the energy terms of every frame; ``MMPBSA_<name>_ΔH_traj.png``: the ΔH curve (not drawn on musl static Linux builds).
   * - ``3``
     - time period, residue range
     - ``MMPBSA_<name>_res_<range>.csv``: the binding energy of every residue (sum of its atoms) at the selected time points. The residue range is input as e.g. ``1-3, 5``; Enter selects all residues and ``?`` lists them.
   * - ``4``
     - -
     - ``MMPBSA_<name>_ligand.pdb``: the ligand atoms of the first frame with their per-atom binding energy (not inverted) in the B-factor column. Not available in a solvation-only calculation.
   * - ``0``
     - -
     - exit the program.

.. _analysis-mode:

Analysis Mode
-------------

The analysis mode re-analyzes the saved results of a finished calculation without recalculating:

.. code-block:: bash

   s_mmpbsa -a MMPBSA_<name>.sm

The system name is taken from the file name, no other input is needed, and the analysis menu described above opens directly. The results of an alanine scanning (the wild type and all the mutants) are stored in the same file, so every analysis option is applied to each of them; the outputs of a mutant carry the mutation as a suffix, e.g. ``MMPBSA_<name>-D29A(0-10ns).csv``.

.. _alanine-scanning:

Alanine Scanning
----------------

s_mmpbsa can mutate protein residues to alanine and calculate the binding free energies of the wild type and of every mutant in one run. Option **3** of the MM-PBSA Parameters menu opens the selection of the residues:

.. code-block:: text

   -1 Clear residues list
    0 Return
    1 Select residues within the first layer (0-4 A)
    2 Select residues within the second layer (4-6 A)
    3 Select residues within the third layer (6-8 A)
    4 Select residues within specific distance
    5 Directly input residues list

- Options 1 to 3 select the receptor residues by the distance of their Cα atom to the ligand (layers, ACS Catal. 2024, 14, 15, 11447–11456); option 4 asks for the distance; option 5 asks for a residue list such as ``12,30-35``.
- No residue is mutated by default. Only the standard amino acids are mutated (glycine and alanine themselves are excluded); the selected residues are shown in the menu as e.g. ``D29A, D130A``.
- Option **-1** clears the list, option **0** returns to the MM-PBSA Parameters menu, where option **0** starts the calculation of the wild type followed by every mutant.

The energies of the wild type and the mutants are stored in one ``MMPBSA_<name>.sm`` file, so the binding energy change of a mutation is the difference between the mutant and the wild type in the analysis outputs (e.g. ``MMPBSA_<name>-D29A(0-10ns).csv`` vs. ``MMPBSA_<name>(0-10ns).csv``).

.. _config-file:

Batch Mode with a Config File
-----------------------------

A whole calculation can be run without the interactive menus:

.. code-block:: bash

   # Write a commented template to the current directory and exit
   s_mmpbsa -c

   # Edit config.yaml, then run it (no interactive input)
   s_mmpbsa -c config.yaml

   # Analyze the results afterwards
   s_mmpbsa -a MMPBSA_<name>.sm

The template documents every field. It is written with its own current values, among them ``use_gpu: true`` and ``pb_fast_path: false``, and the values of the config file override the corresponding ``settings.ini`` entries, so adjust them to your needs. The most important ones:

``program_set``
   ``sys_name``; ``tpr``, ``trj`` and ``ndx`` (the index file is generated when missing); ``calc_mm`` and ``calc_pbsa``; ``debug``; ``use_gpu``, ``gpu_precision`` and ``pb_fast_path``; ``show_progress`` (the progress bars of the trajectory processing); ``ala_scan_range`` (residues for the alanine scanning, e.g. ``"12,30-35"``; empty = none).
``mm_set``
   ``rec_grp`` and ``lig_grp``, the **names** of the index groups (an empty ``lig_grp`` means a solvation-only calculation); ``start_time``, ``end_time`` and ``dt`` in ns; ``ie_multiple``; ``cutoff`` (``.inf`` = no cutoff); ``electric_screening``; ``interaction_entropy``; ``fix_pbc``; ``radius_type`` (``ff``, ``amber``, ``Bondi``, ``mBondi`` or ``mBondi2``).
``pbe_set`` and ``pba_set``
   The PB and SA parameters, the same keys as ``PB_settings.yaml`` and ``SA_settings.yaml`` (see :ref:`pb-sa-parameters`).

The values of the config file override the corresponding ``settings.ini`` entries (``debug_mode``, ``use_gpu``, ``gpu_precision``, ``pb_fast_path``, ``mm``/``pbsa``, ``r_cutoff``, ``fix_pbc``, ``do_elec_screen``, ``do_inter_entropy``, ``radius_type``, ``cfac``/``fadd``/``df``); the number of threads (``n_kernels``) and ``exit_on_error`` are still taken from ``settings.ini``. A misspelled value is reported with the list of the valid choices, and s_mmpbsa asks to edit the file and press ENTER to reload it. After the calculation, the results are saved and the program exits.

settings.ini
------------

s_mmpbsa reads ``settings.ini`` at start-up, from the current directory first and otherwise from the directory of the executable; when neither exists, built-in defaults are used. The file is in TOML syntax and every line of the shipped file carries a comment.

.. list-table::
   :header-rows: 1

   * - Key
     - Default
     - Meaning
   * - ``do_elec_screen``
     - ``"y"``
     - electrostatic screening of the MM term; the initial state of the MM-PBSA Parameters option 1
   * - ``do_inter_entropy``
     - ``"y"``
     - interaction entropy; the initial state of the MM-PBSA Parameters option 2
   * - ``radius_type``
     - ``3``
     - atom radius set: ``0`` ff, ``1`` amber, ``2`` Bondi, ``3`` mBondi, ``4`` mBondi2
   * - ``r_cutoff``
     - ``0``
     - cutoff distance (Å) of the MM calculation, ``0`` = no cutoff
   * - ``fix_pbc``
     - ``"y"``
     - fix the periodic boundary conditions of the trajectory first; the initial state of the Trajectory Parameters option ``-1``
   * - ``mm`` / ``pbsa``
     - ``"y"``
     - whether to calculate the MM term / the PB/SA term (the legacy names ``calc_mm`` and ``calc_pbsa`` are also accepted)
   * - ``cfac`` / ``fadd`` / ``df``
     - ``1.5`` / ``5`` / ``0.5``
     - PB grid: coarse grid expansion factor, fine grid padding (Å), fine mesh spacing (Å)
   * - ``n_kernels``
     - ``16``
     - number of parallel threads of a calculation; option ``-4`` of the MM-PBSA Files menu changes it for the calculation that follows
   * - ``use_gpu``
     - ``"n"``
     - run the MM pairwise kernel and the PB multigrid solver on the GPU, with automatic fallback to the CPU
   * - ``gpu_precision``
     - ``"fp64"``
     - GPU float precision: ``"fp64"`` (double, needs the ``SHADER_F64`` GPU feature) or ``"fp32"`` (single, works on every GPU including AMD ones)
   * - ``pb_fast_path``
     - ``"n"``
     - optimized PB paths: one shared grid over all frames, parallel coefficient fill, GPU buffer reuse, cached prolongation weights (off unless turned on)
   * - ``gmx_path``
     - empty
     - a GROMACS program, only used as a fallback when the built-in tools cannot handle a run input file; empty (off) by default
   * - ``pymol_path``
     - ``"pymol"``
     - the PyMOL executable that renders the B-factor figures
   * - ``debug_mode``
     - ``"n"``
     - keep the intermediate files
   * - ``exit_on_error``
     - ``"n"``
     - stop with a non-zero exit code when a frame of the PB/SA calculation fails, instead of counting it as zero
   * - ``last_opened``
     - -
     - the last opened tpr file, updated by the program (enter ``o`` at the tpr prompt to reuse it)

The **Default** column lists the values of the ``settings.ini`` shipped with the program. For an absent key the built-in default is used instead, which differs only for ``n_kernels`` (1); when no ``settings.ini`` is found at all, ``pymol_path`` is unset as well, so keep the shipped file next to the executable.

Interpretation of Calculation Results
-------------------------------------

s_mmpbsa reports the following energy terms (all in kJ/mol):

- **ΔH**: enthalpy change, ``ΔH = ΔMM + ΔPB + ΔSA``
- **ΔMM**: molecular mechanics interaction energy between the receptor and the ligand, ``ΔMM = Δelec + ΔvdW``
- **Δelec** / **ΔvdW**: electrostatic (with the screening factor, when enabled) and van der Waals interaction energies
- **ΔPB**: polar solvation contribution (the PB energy difference ``solvent − vacuum``)
- **ΔSA**: nonpolar solvation contribution from the solvent-accessible surface area (``gamma × SASA`` plus a constant offset per molecule)
- **-TΔS**: entropy contribution of the interaction entropy method (only when it is enabled)
- **ΔG**: ``ΔG = ΔH - TΔS``, and **Ki**: the corresponding inhibition constant in nM, ``Ki = exp(ΔG/RT) × 10⁹``

The values are the differences ``complex − (receptor + ligand)``. A larger negative value of the binding free energy indicates stronger binding.

In a solvation-only calculation (no ligand group), ΔH is the sum of the non-bonded energy of the receptor group and its solvation energy, and the entropy terms are not calculated.

Notes
-----

1. **Trajectory quality**: check the processed trajectory (``.MMPBSA_<traj>_struct.gro`` and ``.MMPBSA_<traj>.xtc``) with a visualization program, particularly for a multi-chain binder.

2. **Index file**: ensure that the index file contains the correct receptor and ligand groups. The group numbers start from 0.

3. **Parameter selection**: for different systems, parameters may need to be adjusted to obtain more accurate results.

4. **Parallel computing**: an appropriate ``n_kernels`` value in settings.ini utilizes the CPU cores of the calculations; option ``-4`` of the MM-PBSA Files menu changes the number for the calculation that follows.

5. **Result verification**: it is recommended to compare with experimental data or results from other calculation methods to verify the reliability of calculation results.

More Information
----------------

- :doc:`quick_start`: Quick Start Guide
- :doc:`installation`: Installation Instructions
- :doc:`api`: API Documentation (for developers)
- :doc:`faq`: Frequently Asked Questions
