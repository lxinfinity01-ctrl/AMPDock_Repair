# 运行依赖与验收

用根目录的 **start_gui.cmd** 启动 Windows 本机工作台。直接使用 **python gui/launch.py** 也可启动。发布目录中的主工作台会首次自动初始化。下面的工具应在接收方机器上安装，各自在本机生成验收记录。

## 对接引擎

- **LightDock 0.9.4** 使用 **AMP_Docking_Ubuntu_2204** WSL 发行版。将 LightDock 官方示例的两个 PDB 文件放在本地目录，使用 [登记脚本](AMP_Bacterial_Docking/tools/setup_lightdock_wsl.py) 安装或登记。打开单组对接页执行「运行官方验证」。运行输出用于本机确认引擎可用。
- **HADDOCK3** 使用同一个 WSL 发行版和 Linux 的 **ampdock** 用户。先执行 [安装脚本](AMP_Bacterial_Docking/tools/install_haddock3.py)，再用安装好的 HADDOCK Python 执行 [官方示例准备脚本](AMP_Bacterial_Docking/tools/haddock_example_setup.py)。两个脚本均接受包内 **AMP_Bacterial_Docking** 的 WSL 路径作为第一个参数。Windows 侧运行 **python AMP_Bacterial_Docking/tools/haddock_local_cli.py example** 保存官方验收结果。发布版把原生计算放在 WSL 的 Linux 临时目录，完成后将产物写回当前研究的结果目录。
- **Hex 8.0.0** 仅在 Windows 上提供现有的厂商示例入口。按照厂商的许可安装对应版本，将 **exe**、**data** 和 **examples** 放进包内 **AMP_Bacterial_Docking/tools/hex-8.0.0-windows**，运行 **python AMP_Bacterial_Docking/tools/register_hex_windows.py**，再在网页「引擎验收」中试跑。
- **Repair 计算** 使用根目录 [软件配置](software/) 中的环境。用 **start_gui.cmd --check** 检查 Repair 侧的本机依赖。Repair 网页任务的可选组合由其登记和输入文件共同决定。

## 结构预测

在 WSL 的 **ampdock** 用户下准备 **/home/ampdock/.local/share/ampdock/alphafold2-cpu**。这个目录下的 **colabfold-cpu-1.6.3/bin/python** 安装 ColabFold 1.6.3 的 CPU 运行环境。按上游要求获取 AlphaFold2 pTM 单体权重，将配套参数放到 **weights_monomer_only/params**。发布版使用现有 ColabFold worker 检查权重、运行预测并导入符合要求的模型。参数文件和下载完成标记需要来自接收方的本地安装。

## 深度分析、质控与出图

- **成熟结构质控** 使用 WSL 的 **/home/ampdock/.venvs/amp-qc_20261029/bin/python**。在这个环境中安装适用于 Python 3.10 的 cctbx/MolProbity 和对应化学数据。工具列表及 Reduce、Probe 的来源见根目录 [依赖清单](software/tooling.yml)。
- **正式分子图** 可使用 [渲染环境准备脚本](AMP_Bacterial_Docking/tools/prepare_molecular_renderer.py)。在 WSL 的 LightDock Python 中执行该脚本，加 **--install** 将 PyMOL 依赖安装到包内被 Git 忽略的 **.runtime/pymol-linux**，然后运行不带参数的命令确认 PyMOL 能加载。浏览器交互式分子查看器由包内资源提供。
- **扩展分析** 从接收方环境查找 PRODIGY、PDBe Arpeggio、GROMACS 和 gmx_MMPBSA。安装到系统 PATH 或按深度分析页面显示的路径部署。可用状态由工作台探测。当前界面中的 HPEPDOCK 和 CABSdock 仍遵循原工作流的外部服务交接方式。
