====
安装
====

本文档介绍s_mmpbsa的安装步骤、环境要求和配置方法，帮助用户快速搭建运行环境。

系统要求
--------

操作系统
~~~~~~~~

s_mmpbsa支持以下操作系统：

- **Windows** ：Windows 7/8/10/11
- **Linux** ：Ubuntu、Debian、CentOS、Rocky等主流Linux发行版

硬件要求
~~~~~~~~

- **处理器** ：多核处理器（推荐4核及以上）
- **内存** ：至少4GB RAM（大型系统推荐8GB及以上）
- **磁盘空间** ：至少500MB可用空间
- **GPU** （可选，用于GPU加速，见下文的 ``use_gpu`` ）：``"fp64"`` 精度需要GPU支持64位浮点着色器，``"fp32"`` 精度适用于所有GPU

软件依赖
--------

s_mmpbsa的核心功能不依赖任何外部程序：

- **Gromacs** ：不需要。run input（tpr）文件的读取以及轨迹处理（``gmx dump`` 、``gmx trjconv`` 、``gmx convert-tpr`` 、``gmx make_ndx`` ）由编译进s_mmpbsa可执行文件的Gromacs工具Rust移植版（gmx-rs-tools）完成。Gromacs自身能接受的所有run input文件都可以直接解析：tpx版本58及以后，即Gromacs 4.0及以后的版本，包括Gromacs 2021之前写出的文件。只有当内置工具无法处理某个文件时，才会使用Gromacs程序作为后备（见下文的 ``gmx_path`` ）。
- **APBS** ：不需要。泊松-玻尔兹曼与表面积计算由Rust移植的APBS求解器（apbs-rs）完成，直接编译进s_mmpbsa可执行文件中。
- **Python / matplotlib** ：不需要。能量图表由s_mmpbsa内置的绘图后端绘制。

可选依赖：

- **fontconfig** （Linux）：内置绘图后端通过fontconfig加载字体。在Ubuntu/Debian上用 ``sudo apt install libfontconfig1`` 安装；如果要从源码编译s_mmpbsa，则需要 ``libfontconfig1-dev`` 包。musl静态Linux版本不绘制结合能随时间变化的图（CSV文件仍会写出）。
- **PyMOL** ：用于绘制B因子着色的结构（分析选项-1）。当 ``settings.ini`` 中 ``pymol_path`` 指定的程序找不到时，pdb和pml文件仍会写出，并打印 ``The configured PyMOL '...' not found.`` ；完全没有 ``settings.ini`` 时（未配置PyMOL）同样写出这两个文件，只跳过渲染。

存放原子半径数据的 ``dat/`` 文件夹和 ``settings.ini`` 文件应放在可执行文件旁边：找不到 ``dat/`` 文件夹时s_mmpbsa会报错退出。

部署方法
--------

Windows系统
~~~~~~~~~~~

1. **下载s_mmpbsa**

   从GitHub发布页面下载最新版本的Windows可执行文件：

   .. code-block:: powershell

      # 从GitHub下载s_mmpbsa.exe
      # 访问: https://github.com/supernova4869/s_mmpbsa/releases/latest

2. **添加到系统路径**

   将s_mmpbsa.exe所在的文件夹添加到系统环境变量PATH中，以便在任何位置都能运行s_mmpbsa。

3. **安装可选依赖（如需要）**

   安装PyMOL，让s_mmpbsa绘制B因子图片。

Linux系统
~~~~~~~~~

1. **下载s_mmpbsa**

   .. code-block:: bash

      # 从GitHub下载最新版本
      wget https://github.com/supernova4869/s_mmpbsa/releases/latest/download/s_mmpbsa

      # 添加执行权限
      chmod +x s_mmpbsa

2. **添加到系统路径**

   .. code-block:: bash

      # 将s_mmpbsa所在的文件夹添加到环境变量PATH中，以便在任何位置都能运行s_mmpbsa。
      export PATH=$PATH:/path/to/s_mmpbsa/

3. **安装可选依赖（如需要）**

   .. code-block:: bash

      # Ubuntu/Debian系统：绘图后端所需的fontconfig
      sudo apt -y install libfontconfig1

   如需B因子图片，也可以安装PyMOL。

验证安装
--------

安装完成后，可以通过以下方式验证s_mmpbsa是否正确安装：

.. code-block:: bash

   # 显示欢迎信息和版本号
   s_mmpbsa --version

   # 或者直接运行s_mmpbsa
   s_mmpbsa

如果安装成功，您将看到s_mmpbsa的欢迎信息和版本号。

配置s_mmpbsa
------------

s_mmpbsa的配置文件为 ``settings.ini`` ，该文件包含了程序的各种设置参数。您可以根据需要修改这些参数以优化程序性能或调整计算设置。

配置文件位置
~~~~~~~~~~~~

- 配置文件通常位于s_mmpbsa可执行文件所在的目录
- 程序启动时会自行检查 ``settings.ini`` 的文件位置，优先级：当前目录 > 程序所在目录。
- 若找不到 ``settings.ini`` ，程序将使用默认设置（单线程且未配置PyMOL），因此请把随程序发布的文件放在可执行文件旁边。

主要配置参数
~~~~~~~~~~~~

配置文件中包含以下主要参数（完整列表见 :doc:`usage_zh` 章节）：

- **gmx_path** ：Gromacs程序的路径，仅当内置工具无法处理某个run input文件时作为后备使用。默认为空，即不启用。
- **n_kernels** ：并行计算使用的线程数；MM-PBSA Files菜单的选项 ``-4`` 可为随后的计算修改它。
- **debug_mode** ：是否启用调试模式(y/n)。启用后，中间文件不会删除。默认关闭。
- **exit_on_error** ：PB/SA计算某一帧失败时是否以非零退出码停止(y/n)。默认关闭：此时程序继续运行，失败帧按零计入并打印显著警告；此类运行的平均结合能不可靠。
- **r_cutoff** ：MM相互作用的截断距离。0为不截断。
- **do_elec_screen** ：MM计算中是否使用静电屏蔽方法(y/n)，默认开启。
- **do_inter_entropy** ：是否计算相互作用熵(y/n)，默认开启。
- **use_gpu** 、**gpu_precision** 、**pb_fast_path** ：GPU加速、其浮点精度（``fp64`` 或 ``fp32`` ）以及优化的PB路径。

常见问题
----------

找不到Gromacs
~~~~~~~~~~~~~

s_mmpbsa不需要安装Gromacs：内置读取器可以解析Gromacs自身接受的所有run input（tpr）文件（tpx版本58及以后，即Gromacs 4.0+），轨迹工具也在进程内运行。``gmx_path`` 默认为空（不启用）。

只有当内置工具无法处理某个文件时，s_mmpbsa才会提示需要Gromacs。此时可以在settings.ini中设置 ``gmx_path`` ：

1. ``gmx_path`` 指向Gromacs程序，例如 ``gmx`` 已在PATH中时设置为 ``gmx_path = "gmx"`` ，或使用绝对路径如 ``gmx_path = "/opt/gromacs/bin/gmx"``
2. 该程序可以正常启动（若为绝对路径，请检查路径是否正确）

或者在有Gromacs的机器上执行一次 ``gmx convert-tpr -s old.tpr -o new.tpr`` 转换该文件，之后使用转换后的文件即可。

APBS相关错误
~~~~~~~~~~~~

APBS求解器是s_mmpbsa可执行文件的一部分，无需安装。若PB/SA计算失败，请查看报错信息（启用 ``debug_mode`` 时中间文件 ``.apbs``/``.pqr`` 保存在 ``<体系名称>/`` 目录中），并检查PB设置（``PB_settings.yaml`` ）和PB网格设置（``cfac`` 、``fadd`` 、``df`` ）。失败的帧按零计入并在警告中列出；在settings.ini中设置 ``exit_on_error = "y"`` 可改为停止运行。

绘图相关错误
~~~~~~~~~~~~

绘制图表不需要Python环境。如果在Linux上缺少结合能随时间变化的图，请安装fontconfig（``libfontconfig1`` ）；如果缺少B因子图片，请确认已安装PyMOL，且settings.ini中的 ``pymol_path`` 指向它。

性能问题
~~~~~~~~

如果计算速度较慢，可以尝试：

1. 在settings.ini中增加n_kernels参数的值，利用更多CPU核心
2. 在settings.ini中设置 ``use_gpu = "y"`` ，在GPU上运行MM逐对计算内核和PB多重网格求解器
3. 对于大型系统，考虑增加计算的时间间隔（即减少分析的帧数）

获取帮助
--------

如果您在安装过程中遇到任何问题，可以：

- 查看GitHub仓库中的问题页面：https://github.com/supernova4869/s_mmpbsa/issues
- 联系开发者：zhangjiaxing7137@tju.edu.cn
- 加入QQ群：864191465
