:orphan:

Welcome to s_mmpbsa Documentation
=================================

**s_mmpbsa** is an efficient tool for calculating biomolecular binding free energy, specifically designed for analyzing Gromacs trajectories using the Molecular Mechanics Poisson-Boltzmann Surface Area (MM-PBSA) method.

.. toctree::
   :maxdepth: 2
   :caption: Content Overview

   introduction
   installation
   quick_start
   usage
   api
   faq

Introduction
------------

**s_mmpbsa** provides a user-friendly interface (similar to `Multiwfn`) for calculating binding free energy from Gromacs trajectories. Compared to other similar tools, it offers advantages such as easy installation, efficient operation, cross-platform compatibility, and supports advanced features like charge screening effects and conformational entropy calculation.

Main Features
-------------

- **MD Simulation Binding Energy Calculation**: Calculate binding free energy between biomolecules from molecular dynamics simulation results
- **Molecular Docking Result Rescoring**: Provide more accurate binding energy predictions for molecular docking results
- **Protein-Ligand Complex Alanine Scanning**: Analyze the contribution of key residues in proteins to binding

Features
--------

- Open source and free, under the LGPL license
- Minimal environment dependencies: the Gromacs tools and the PB/SA solver are built into the executable, and the figures are drawn without any Python environment
- Developed in Rust language for excellent performance
- Interactive operation, no need to write parameter files; batch use with a config file is supported as well
- Optional GPU acceleration of the MM pairwise kernel and the PB multigrid solver, with automatic fallback to the CPU
- Considers charge screening effects, as described in literature [J. Chem. Inf. Model. 2021, 61, 2454]
- Considers conformational entropy, as described in literature [J. Chem. Phys. 2017, 146, 124124]
- Can store analysis results for further reproducible analysis

Getting Started
---------------

Please refer to the :doc:`installation` chapter to install s_mmpbsa, and then check the :doc:`quick_start` chapter to learn the basic usage workflow.

For detailed usage instructions, please refer to the :doc:`usage` chapter, which contains usage methods and examples of various functions.

Getting Help
------------

If you encounter any problems during use or have any suggestions for improvement, please contact the developer or join the QQ group:

- **Developer**: Dr. Jiaxing Zhang (zhangjiaxing7137@tju.edu.cn, Tianjin University)
- **QQ Group**: 864191465

Citation
--------

The introduction paper of s_mmpbsa has been published. If you use s_mmpbsa in your research work, please cite it as follows:

.. code-block:: text

   Zhang, J.; Gu, T.; Li, C.; Qi, W. s_mmpbsa: A Lite and Cross-Platform MM-PBSA Program. Molecules 2026, 31, 1683. https://doi.org/10.3390/molecules31101683

Index and Tables
----------------

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`
