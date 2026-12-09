===========
Quick Start
===========

This document provides the basic usage process of s_mmpbsa to help you quickly get started with this tool for binding free energy calculations.

Starting s_mmpbsa
-----------------

After installation, you can start s_mmpbsa in the following ways:

.. code-block:: bash

   # Run directly in the command line (the tpr file path is asked for)
   s_mmpbsa

   # Or specify the tpr file path directly
   s_mmpbsa -s md.tpr

After starting, you will see the welcome message of s_mmpbsa and then enter the interactive interface.

Basic Workflow
--------------

s_mmpbsa's basic workflow includes the following steps:

1. Load input files (tpr, trajectory and ndx files)
2. Set trajectory parameters (select receptor and ligand groups)
3. Set MM-PBSA parameters
4. Execute calculation
5. Analyze results

We will detail the operation method of each step below.

Loading Input Files
-------------------

The run input (tpr) file is always needed; the trajectory (``xtc``, ``trr``) and the index (``ndx``) file are assigned in the first menu, the **MM-PBSA Files** page:

.. code-block:: bash

   # Input tpr file path (asked for when s_mmpbsa starts without -s)
   md.tpr

   # Assign trajectory file (option 1)
   1
   md_centered.xtc  # Press Enter to use the default md.xtc in the directory of the tpr file

   # Assign index file (option 2)
   2
   index.ndx  # Press Enter to use the default index.ndx; it is generated from the tpr file when missing

   # Go to the next step (option 0)
   0

Setting Trajectory Parameters
-----------------------------

On the **Trajectory Parameters** page, select the receptor and ligand groups:

.. code-block:: bash

   # Select receptor group (option 1)
   1
   1  # Input the number of the receptor group, e.g. 1 for Protein

   # Select ligand group (option 2)
   2
   13  # Input the number of the ligand group, e.g. 13; press Enter for no ligand

   # Set time interval (option 5), usually analyze once every 1 ns (the default)
   5
   1  # Time interval, unit is ns

   # Go to the next step (option 0)
   0

The start time and the end time (options 3 and 4) default to the whole trajectory. Option 0 then extracts the receptor-ligand complex, fixes the periodic boundary conditions (``-pbc cluster -center``) and removes the overall rotation and translation; the hint printed afterwards shows how to check the processed trajectory with VMD.

Setting MM-PBSA Parameters
--------------------------

Next, set the relevant parameters for the MM-PBSA calculation. Under normal circumstances the defaults can be used:

.. code-block:: bash

   # Load a PB parameter preset (option 9): default / fast / fine / npbe
   9

   # Edit the PB parameters (option 10): a commented PB_settings.yaml is written,
   # edit it and press ENTER in s_mmpbsa to reload
   10

   # Edit the SA parameters (option 11): a SA_settings.yaml is written, edit it and press ENTER
   11

   # Start the calculation (option 0)
   0

Executing Calculation
---------------------

After choosing option 0, input the system name and wait for the calculation:

.. code-block:: bash

   # Input system name (default is system)
   [Press Enter to use the default name or input a custom name]

   # Wait for calculation to complete
   # A progress bar and the current energy value will be displayed during calculation
   # The results are saved to MMPBSA_<name>.sm

Analyzing Results
-----------------

After calculation is complete, the **MM-PBSA analysis** page opens:

.. code-block:: bash

   # Generate pdb file containing residue binding energy information (option -1)
   -1
   [Press Enter to use all the frames (average) or input a time point / period, e.g. 40 or 3-5]

   # View result summary (option 1)
   1
   [Press Enter to use all the frames or input a time period]

   # Output energy change data over time (option 2)
   2

   # Output residue binding energy at specific time points (option 3)
   3
   [Press Enter to use all the frames or input a time period]
   [Press Enter to output all residues or input a range, e.g. 1-3, 5]

   # Output binding energy of ligand atoms (option 4)
   4

   # Exit program (option 0)
   0

Using Analysis Mode
-------------------

s_mmpbsa also provides a special analysis mode, which can re-analyze the saved results of a finished calculation without recalculating:

.. code-block:: bash

   # Start analysis mode with the result file of the calculation
   s_mmpbsa -a MMPBSA_system.sm

   # The MM-PBSA analysis page opens directly
   # Subsequent analysis operations are the same as after normal calculation completion

Example: Calculating Protein-Ligand Binding Energy
--------------------------------------------------

The following is a complete example of calculating protein-ligand binding energy, assuming 1 is the Protein group and 13 is the ligand group:

.. code-block:: bash

   # Start s_mmpbsa and load files
   s_mmpbsa -s md.tpr
   1
   md_centered.xtc
   2
   index.ndx
   0

   # Set trajectory parameters
   1
   1  # Assume 1 is the Protein group
   2
   13  # Assume 13 is the ligand group
   5
   1
   0

   # Set MM-PBSA parameters (use default values)
   0

   # Execute calculation
   protein_ligand  # System name

   # Analyze results
   -1
   [time point for the pdb file: Enter = average of all the frames]
   1
   [time period of the summary: Enter = all the frames]
   2
   3
   [time period: Enter = all the frames]
   [residue range: Enter = all the residues]
   4
   0

Usage Tips
----------

1. **Trajectory preparation**: s_mmpbsa fixes the periodic boundary conditions and removes the overall rotation and translation of the extracted complex itself, so a pre-processed trajectory is not required. Still check the processed trajectory (``.MMPBSA_<traj>_struct.gro`` and ``.MMPBSA_<traj>.xtc``) with a visualization program such as VMD before trusting the results.

2. **Index file**: ensure that the index file contains correct receptor and ligand groups. If there is no ready-made index file, press Enter at option 2 of the MM-PBSA Files page and the default groups are generated from the tpr file.

3. **Time interval**: for long MD simulations, you can appropriately increase the time interval to reduce the calculation amount. Usually analyzing once every 1-2 ns can obtain good statistical results.

4. **Parallel computing**: setting an appropriate ``n_kernels`` value in settings.ini, or with option ``-4`` of the MM-PBSA Files menu, can utilize multi-core CPU to accelerate calculation; ``use_gpu = "y"`` additionally runs the MM pairwise kernel and the PB multigrid solver on the GPU.

5. **Result visualization**: the generated pdb file can be opened with software such as PyMOL to view the distribution of residue binding energy (colored by B factor).

Frequently Asked Questions
--------------------------

How to handle large systems?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

For large systems, you can try the following optimization measures:

- Increase the time interval to reduce the number of analyzed frames
- Increase the ``n_kernels`` value in settings.ini to utilize more CPU cores
- Turn on the GPU calculation (``use_gpu = "y"``)
- Use a smaller cutoff distance for the MM calculation (option 5 of the MM-PBSA Parameters page, or ``r_cutoff`` in settings.ini)

How to improve calculation accuracy?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Methods to improve calculation accuracy include:

- Ensure good trajectory quality and correct PBC handling
- Increase the number of sampling points, i.e., reduce the time interval
- Use a finer PB mesh (the ``fine`` preset, or a smaller ``df``)
- Adjust PB parameters, such as the solute dielectric constant, salt concentration, etc.

How to interpret calculation results?
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

A larger negative value of binding free energy indicates stronger binding. The summary (analysis option 1) gives the following energy terms, all in kJ/mol:

- ΔH: enthalpy change, ``ΔMM + ΔPB + ΔSA``
- ΔMM: molecular mechanics interaction energy (``Δelec + ΔvdW``)
- ΔPB / ΔSA: polar / nonpolar solvation contribution
- -TΔS: entropy contribution of the interaction entropy method
- ΔG: binding free energy, ``ΔH - TΔS``
- Ki: the corresponding inhibition constant in nM

For more detailed information, please refer to the :doc:`usage` chapter.
