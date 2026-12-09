============
Installation
============

This document introduces the installation steps, environment requirements and configuration methods of s_mmpbsa to help users quickly set up the running environment.

System Requirements
-------------------

Operating System
~~~~~~~~~~~~~~~~

s_mmpbsa supports the following operating systems:

- **Windows**: Windows 7/8/10/11
- **Linux**: Ubuntu, Debian, CentOS, Rocky and other mainstream Linux distributions

Hardware Requirements
~~~~~~~~~~~~~~~~~~~~~

- **Processor**: Multi-core processor (4 cores or more recommended)
- **Memory**: At least 4GB RAM (8GB or more recommended for large systems)
- **Disk space**: At least 500MB available space
- **GPU** (optional, for the acceleration, see ``use_gpu`` below): the ``"fp64"`` precision needs a GPU with 64-bit float shader support, the ``"fp32"`` precision works on every GPU

Software Dependencies
---------------------

s_mmpbsa's core functionality does not require any external program:

- **Gromacs**: Not required. The run input (tpr) files are read, and the trajectory handling (``gmx dump``, ``gmx trjconv``, ``gmx convert-tpr`` and ``gmx make_ndx``) is performed, by the Rust port of the Gromacs tools (gmx-rs-tools) compiled into the s_mmpbsa executable. Every run input file Gromacs itself accepts is decoded directly: tpx version 58 and later, i.e. Gromacs 4.0 and later, including the files written before Gromacs 2021. A Gromacs program is only used as a fallback when the built-in tools cannot handle a file (see ``gmx_path`` below).
- **APBS**: Not required. Poisson-Boltzmann and surface-area calculations are performed by the Rust-ported APBS solver (apbs-rs), compiled directly into the s_mmpbsa executable.
- **Python / matplotlib**: Not required. The energy figures are drawn by the built-in plotting backend of s_mmpbsa.

Optional dependencies:

- **fontconfig** (Linux): the built-in plotting backend loads its fonts through fontconfig. On Ubuntu/Debian install it with ``sudo apt install libfontconfig1``; to compile s_mmpbsa from source, the ``libfontconfig1-dev`` package is needed. The figure of the binding energy over time is not drawn on the musl static Linux build (the CSV file is still written).
- **PyMOL**: Used to draw the B-factor colored structures (analysis option -1). When the program named by ``pymol_path`` in ``settings.ini`` is not found, the pdb and pml files are still written and the message ``The configured PyMOL '...' not found.`` is printed; without any ``settings.ini`` (no PyMOL configured) the two files are written as well and only the rendering is skipped.

The ``dat/`` folder with the atom radius data and the ``settings.ini`` file belong next to the executable: s_mmpbsa stops with an error when the ``dat/`` folder is not found.

Installation Methods
--------------------

Windows System
~~~~~~~~~~~~~~~

1. **Download s_mmpbsa**

   Download the latest version of the Windows executable file from the GitHub release page:

   .. code-block:: powershell

      # Download s_mmpbsa.exe from GitHub
      # Visit: https://github.com/supernova4869/s_mmpbsa/releases/latest

2. **Add to System Path**

   Add the folder containing s_mmpbsa.exe to the system environment variable PATH so that s_mmpbsa can be run from any location.

3. **Install Optional Dependencies (If Needed)**

   Install PyMOL to let s_mmpbsa draw the B-factor figures.

Linux System
~~~~~~~~~~~~

1. **Download s_mmpbsa**

   .. code-block:: bash

      # Download the latest version from GitHub
      wget https://github.com/supernova4869/s_mmpbsa/releases/latest/download/s_mmpbsa

      # Add execution permission
      chmod +x s_mmpbsa

2. **Add to System Path**

   .. code-block:: bash

      # Add the folder containing s_mmpbsa to the environment variable PATH so that s_mmpbsa can be run from any location.
      export PATH=$PATH:/path/to/s_mmpbsa/

3. **Install Optional Dependencies (If Needed)**

   .. code-block:: bash

      # Ubuntu/Debian systems: fontconfig for the plotting backend
      sudo apt -y install libfontconfig1

   PyMOL can be installed as well, for the B-factor figures.

Verifying Installation
----------------------

After installation is complete, you can verify whether s_mmpbsa is installed correctly by the following methods:

.. code-block:: bash

   # Show the welcome message and the version number
   s_mmpbsa --version

   # Or run s_mmpbsa directly
   s_mmpbsa

If the installation is successful, you will see the welcome message and version number of s_mmpbsa.

Configuring s_mmpbsa
--------------------

s_mmpbsa's configuration file is ``settings.ini``, which contains various setting parameters of the program. You can modify these parameters as needed to optimize program performance or adjust calculation settings.

Configuration File Location
~~~~~~~~~~~~~~~~~~~~~~~~~~~

- The configuration file is usually located in the directory where the s_mmpbsa executable file is located
- The program will check the location of ``settings.ini`` when it starts, with priority: current directory > program directory.
- If ``settings.ini`` is not found, the program will use default settings (a single thread and no PyMOL), so keep the shipped file next to the executable.

Main Configuration Parameters
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

The configuration file contains the following main parameters (the complete list is in the :doc:`usage` chapter):

- **gmx_path**: Path to a Gromacs program, only used as a fallback when the built-in tools cannot handle a run input file. It is empty by default, which disables it.
- **n_kernels**: Number of threads used for parallel computing; option ``-4`` of the MM-PBSA Files menu changes it for the calculation that follows.
- **debug_mode**: Whether to enable debug mode (y/n). When enabled, intermediate files will not be deleted. Off by default.
- **exit_on_error**: Whether to stop with a non-zero exit code when a frame of the PB/SA calculation fails (y/n). Off by default: the run then continues, the failed frames are counted as zero PB/SA energy and a prominent warning is printed; the average binding energy of such a run is not reliable.
- **r_cutoff**: Cutoff distance for the MM interaction. 0 means no cutoff.
- **do_elec_screen**: Whether to use the electrostatic screening method in the MM calculation (y/n), on by default.
- **do_inter_entropy**: Whether to calculate the interaction entropy (y/n), on by default.
- **use_gpu**, **gpu_precision**, **pb_fast_path**: GPU acceleration, its float precision (``fp64`` or ``fp32``) and the optimized PB paths.

Frequently Asked Questions
--------------------------

Gromacs Not Found
~~~~~~~~~~~~~~~~~

s_mmpbsa does not need a Gromacs installation: the built-in reader decodes every run input (tpr) file Gromacs itself accepts, tpx version 58 and later (Gromacs 4.0+), and the trajectory tools run in-process as well. The ``gmx_path`` setting is empty (turned off) by default.

Only when the built-in tools cannot handle a file does s_mmpbsa report that it needs Gromacs. Either set ``gmx_path`` in settings.ini then:

1. ``gmx_path`` is set to the Gromacs program, e.g. ``gmx_path = "gmx"`` when ``gmx`` is on the PATH, or an absolute path such as ``gmx_path = "/opt/gromacs/bin/gmx"``
2. The program can be started (check the path, if it is an absolute one)

or re-convert the run input file once with ``gmx convert-tpr -s old.tpr -o new.tpr`` (using any machine that has Gromacs) and use the converted file.

APBS Related Errors
~~~~~~~~~~~~~~~~~~~

The APBS solver is part of the s_mmpbsa binary and needs no installation. If a PB/SA calculation fails, check the reported solver error (the ``.apbs``/``.pqr`` intermediate files are kept in the ``<system name>/`` directory when ``debug_mode`` is enabled), the PB settings (``PB_settings.yaml``) and the PB grid settings (``cfac``, ``fadd``, ``df``). Frames that fail are counted as zero energy and listed in a warning; set ``exit_on_error = "y"`` to stop the run instead.

Plotting Related Errors
~~~~~~~~~~~~~~~~~~~~~~~

No Python environment is needed for the figures. If the binding energy figure is missing on Linux, install fontconfig (``libfontconfig1``); if the B-factor figures are missing, check that PyMOL is installed and that ``pymol_path`` in settings.ini names it.

Performance Issues
~~~~~~~~~~~~~~~~~~

If the calculation speed is slow, you can try:

1. Increase the value of the n_kernels parameter in settings.ini to utilize more CPU cores
2. Set ``use_gpu = "y"`` in settings.ini to run the MM pairwise kernel and the PB multigrid solver on the GPU
3. For large systems, consider increasing the calculation time interval (i.e., reducing the number of analyzed frames)

Getting Help
------------

If you encounter any problems during the installation process, you can:

- Check the issues page in the GitHub repository: https://github.com/supernova4869/s_mmpbsa/issues
- Contact the developer: zhangjiaxing7137@tju.edu.cn
- Join the QQ group: 864191465
