==========================
Frequently Asked Questions
==========================

This document answers common questions that users may encounter when using s_mmpbsa, helping you quickly solve difficulties encountered during use.

Installation Issues
-------------------

Q: s_mmpbsa reports that Gromacs is needed for my run input file. How to solve this?

A: s_mmpbsa does not need a Gromacs installation: its built-in reader decodes every run input (tpr) file Gromacs itself accepts, tpx version 58 and later (Gromacs 4.0 and later, including the files written before Gromacs 2021). The ``gmx_path`` setting is empty (turned off) by default, and a Gromacs program is only used as a fallback when the built-in tools cannot handle a file. In that case, pick one of:

1. Set ``gmx_path`` in s_mmpbsa's settings.ini to the Gromacs program, for example ``gmx_path = "gmx"`` when ``gmx`` is on the PATH, or an absolute path such as ``gmx_path = "/opt/gromacs/bin/gmx"``
2. Or re-convert the run input file once with ``gmx convert-tpr -s old.tpr -o new.tpr`` (on a machine that has Gromacs) and use the converted file; no Gromacs is needed afterwards

The settings.ini file is looked up in the current directory first and otherwise in the directory of the s_mmpbsa executable, on Windows and Linux systems alike.

Q: Do I need to install APBS?

A: No. APBS (Adaptive Poisson-Boltzmann Solver) is not an external dependency of s_mmpbsa: the PB and SA calculations are performed by a Rust port of the APBS solver compiled into the s_mmpbsa executable. There is no APBS path to configure; the PB and SA settings are edited through ``PB_settings.yaml`` and ``SA_settings.yaml`` (or a config file).

Q: On Windows systems, when running s_mmpbsa, an "Entry point not found" error occurs. How to solve this?

A: This issue is usually because the necessary Visual C++ Redistributable runtime library is missing. You can download and install Visual C++ Redistributable for Visual Studio 2019 or a higher version from the Microsoft official website to solve this problem.

Usage Issues
------------

Q: How to prepare input files for s_mmpbsa?

A: s_mmpbsa requires the following input files:

1. **tpr file**: Generated using Gromacs' grompp command, by any Gromacs version
2. **Trajectory file**: Trajectory file generated using Gromacs' mdrun command (``xtc`` or ``trr``). A single structure (``gro`` or ``pdb``, e.g. a docking pose) can be used as well; it is then calculated as one frame.
3. **ndx file**: Index file containing receptor and ligand groups, can be created using Gromacs' make_ndx command. When no index file is given, s_mmpbsa generates the default index groups from the tpr file.

s_mmpbsa extracts the receptor-ligand complex, fixes the periodic boundary conditions (``-pbc cluster -center``) and removes the overall rotation and translation (``-fit rot+trans``) itself, so the trajectory does not have to be pre-processed. If you prefer to preprocess it anyway, for example with:

.. code-block:: bash

   gmx trjconv -s md.tpr -f md.xtc -o md_centered.xtc -pbc mol -center -ur compact

the processed trajectory can be assigned directly, and the PBC fixing can be switched off with option -1 of the Trajectory Parameters page. Either way, check the trajectory s_mmpbsa actually calculated (``.MMPBSA_<traj>_struct.gro`` and ``.MMPBSA_<traj>.xtc``, see the hint printed by the program) with a visualization program such as VMD.

Q: How to choose an appropriate time interval?

A: The choice of time interval depends on your simulation length and computing resources. For shorter simulations (below 100 ns), you can choose a smaller time interval (such as 0.5-1 ns); for longer simulations (above 100 ns), you can choose a larger time interval (such as 1-2 ns).

Generally speaking, it is recommended to analyze at least 10-20 time points to obtain good statistical results. A too small time interval will increase the calculation amount, while a too large time interval may lose important dynamic information.

In addition, the program uses the Interaction Entropy (IE) method to calculate the entropy term. The time interval required for calculating IE is generally smaller, defaulting to 1/10 of the MMPBSA step size (the "IE sampling rate multiple" of the Trajectory Parameters page).

Q: How to improve calculation speed?

A: You can improve the calculation speed of s_mmpbsa through the following methods:

1. Increase the number of parallel threads (``n_kernels`` in settings.ini, or option ``-4`` of the MM-PBSA Files menu, which applies to the calculation that follows)
2. Set ``use_gpu = "y"`` in settings.ini to run the MM pairwise kernel and the PB multigrid solver on the GPU
3. Increase the time interval to reduce the number of analyzed frames
4. Use the ``fast`` PB parameter preset (mesh spacing of 1.0 Å) for a quick scan; a larger grid spacing is faster but less accurate
5. Use a smaller cutoff distance of the MM calculation (``r_cutoff``) to reduce the number of calculated interaction pairs
6. Turn the interaction entropy method off when the entropy term is not needed, which skips the densely sampled IE frames

Q: How to run s_mmpbsa without the interactive menus?

A: Run ``s_mmpbsa -c`` once to write a commented template ``config.yaml``, edit it, and run ``s_mmpbsa -c config.yaml``. The calculation then runs without any interactive input, saves the results to ``MMPBSA_<name>.sm`` and exits; analyze them afterwards with ``s_mmpbsa -a MMPBSA_<name>.sm``. The interactive input can also be piped to the program, e.g. ``s_mmpbsa -s md.tpr -f md.xtc -n index.ndx < input.txt``.

Q: What is calculated when no ligand group is selected?

A: Pressing Enter at the ligand group starts a solvation-only calculation: the MM term is the non-bonded energy of the receptor group itself, the PB and SA terms are its solvation energy, and the entropy term is not calculated.

Q: How to interpret calculation results?

A: s_mmpbsa's calculation results mainly include the following energy terms (kJ/mol):

- **ΔH**: enthalpy change, ``ΔMM + ΔPB + ΔSA``
- **ΔMM**: molecular mechanics interaction energy, the sum of the following two terms
- **ΔE_vdw**: Van der Waals interaction energy, usually negative, representing attractive forces
- **ΔE_elec**: Electrostatic interaction energy (screened by the mobile ions when the screening method is on), may be positive or negative
- **ΔG_polar** (ΔPB): Polar solvation free energy, usually positive for the binding of a ligand, representing solvation penalty
- **ΔG_nonpolar** (ΔSA): Non-polar solvation free energy, usually negative, representing hydrophobic effect
- **-TΔS**: entropy contribution of the interaction entropy method, and **ΔG**: ``ΔH - TΔS``, together with the corresponding **Ki**

The calculated values of binding free energy should be qualitatively compared with experimental values to verify the reliability of calculation results.

Technical Issues
----------------

Q: An "out of memory" error occurs during calculation. How to solve this?

A: The out of memory issue usually occurs when dealing with large systems, because every analyzed frame is held in memory at the same time. You can solve it through the following methods:

1. Increase the time interval to reduce the number of frames
2. Analyze a shorter time range (start time and end time of the Trajectory Parameters page), or split the trajectory file and perform calculations in batches
3. Reduce the "IE sampling rate multiple", or turn the interaction entropy method off, to reduce the number of densely sampled IE frames
4. Increase the system's physical memory or virtual memory

Q: How to handle systems with metal ions?

A: For systems with metal ions, you need to pay special attention to the following points:

1. Ensure that the force field parameters for metal ions are correct
2. When calculating PB energy, you may need to adjust the charge and radius parameters of metal ions
3. Consider the special impact of metal ions on solvation energy

Q: How to select the residues of an alanine scanning, or exclude certain residues?

A: No residue is mutated by default. At the MM-PBSA Parameters page, option 3 opens the selection: pick the receptor residues around the ligand by layers (option 1: 0-4 Å, option 2: 4-6 Å, option 3: 6-8 Å, option 4: a distance you input) or input the residue numbers directly (option 5, e.g. ``12,30-35``); option -1 clears the list. Only the residues in the list are mutated, so the other residues are excluded automatically, and only the standard amino acids are mutated. With a config file, the list is given by ``ala_scan_range``.

Q: Does s_mmpbsa support GPU acceleration?

A: Yes. Setting ``use_gpu = "y"`` in settings.ini (or ``use_gpu: true`` under ``program_set`` in the config.yaml passed with ``-c``) runs the MM pairwise kernel and the linear PB multigrid solver on the GPU. The MM kernel is only used above 10 million receptor-ligand atom pairs, smaller systems stay on the CPU. The precision is selected with ``gpu_precision``: ``"fp64"`` (default) needs a GPU with 64-bit float shader support, while ``"fp32"`` works on every GPU including AMD ones (where it is the only usable GPU mode); an AMD GPU switches to ``"fp32"`` automatically. When no suitable GPU is found (or a solve fails), s_mmpbsa automatically falls back to the CPU. The nonlinear PB solver (npbe) and the apolar surface-area calculation always run on the CPU.

Q: A warning says that the PB/SA calculation failed for some frames. What happens to them?

A: The failed frames are counted with zero PB/SA energy, and the warning lists them, because the PB/SA terms and the average binding energy of such a run are not reliable. Check the reported solver error (enable ``debug_mode`` in settings.ini to keep the intermediate files) and the PB settings. Set ``exit_on_error = "y"`` in settings.ini to stop with a non-zero exit code at the first run with failed frames instead; a run whose frames all failed is always aborted.

Result Analysis Issues
----------------------

Q: How to compare s_mmpbsa's results with those of other software?

A: When comparing s_mmpbsa's results with those of other software (such as g_mmpbsa, gmx_mmpbsa, etc.), you need to pay attention to the following points:

1. Ensure that the same force field parameters and topology files are used
2. Ensure that the same trajectory files and time intervals are used
3. Ensure that the same solvation model parameters (such as dielectric constant, salt concentration, etc.) are used
4. Note the energy unit handling of different software (some use kcal/mol, some use kJ/mol)

Q: How to visualize s_mmpbsa's results?

A: s_mmpbsa provides the following methods to visualize results, all in the analysis menu after a calculation (or started with ``s_mmpbsa -a MMPBSA_<name>.sm``):

1. Option -1 generates pdb files containing residue binding energy information (the B-factor column carries the inverted per-atom binding energy), which can be opened with software such as PyMOL and colored by B factor; the companion pml script lets PyMOL draw the figure automatically
2. Option 2 outputs the energy change over time (``MMPBSA_<name>_traj.csv``) and draws the curve of ΔH (``MMPBSA_<name>_ΔH_traj.png``); the data can be re-plotted with software such as Excel and Origin
3. Option 3 outputs residue binding energy data (``MMPBSA_<name>_res_<range>.csv``), which can be visualized in heat maps, etc.

Q: The calculation results of residue binding energy do not match expectations. How to handle this?

A: If the calculation results of residue binding energy do not match expectations, you can consider the following points:

1. Check the quality of input files and ensure that trajectory files have been correctly processed with PBC
2. Check the index file and ensure that the selection of receptor and ligand groups is correct
3. Adjust MM-PBSA parameters, such as cutoff distance, grid spacing, etc.
4. Consider using different solvation model parameters
5. Increase the number of sampling points to improve statistical accuracy

Other Issues
------------

Q: Does s_mmpbsa support trajectory files from other molecular dynamics software?

A: s_mmpbsa only supports Gromacs files: the run input (tpr) file is always required, the trajectory is read from ``xtc`` or ``trr`` files, and a single structure can be given as a ``gro`` or ``pdb`` file.

Q: How to obtain the latest version of s_mmpbsa?

A: You can obtain the latest version of s_mmpbsa through the following methods:

1. Download the precompiled executable file from the GitHub release page: https://github.com/supernova4869/s_mmpbsa/releases/latest
2. Download the source code from the GitHub repository (https://github.com/supernova4869/s_mmpbsa) and compile it yourself with ``cargo build --release``

Q: How to report bugs or suggest new features?

A: You can report bugs or suggest new features through the following methods:

1. Submit bug reports or feature requests on the Issues page of the GitHub repository: https://github.com/supernova4869/s_mmpbsa/issues
2. Send an email to the developer (zhangjiaxing7137@tju.edu.cn)
3. Join the QQ group (group number: 864191465) for discussion

Q: How to cite s_mmpbsa?

A: If you use s_mmpbsa in academic research, please cite the introduction paper of s_mmpbsa:

.. code-block:: text

   Zhang, J.; Gu, T.; Li, C.; Qi, W. s_mmpbsa: A Lite and Cross-Platform MM-PBSA Program. Molecules 2026, 31, 1683. https://doi.org/10.3390/molecules31101683

More Information
----------------

- :doc:`usage`: Usage Guide
- :doc:`installation`: Installation Instructions
- :doc:`api`: API Documentation
- :doc:`quick_start`: Quick Start Guide
