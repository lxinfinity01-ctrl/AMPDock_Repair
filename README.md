# AMPDock Repair

此目录提供 AMPDock 主工作台和 Repair 项目归档。发布包包含运行网页所需的源码、前端资源和工作流配置，以及计算入口和引擎适配代码。

## 网页入口

使用 Python 3.10 或更新版本。在 Windows 双击 **start_gui.cmd**，浏览器地址以启动窗口显示为准。也可以从目录根部运行 **python gui/launch.py**。

启动器默认使用包内的 **AMP_Bacterial_Docking**，首次启动会为接收方创建一个空工作区。可以在网页新建研究、导入自己的文件，并进入批量一对一对接、分析、历史记录和 Repair 归档。本地工作目录会由 Git 忽略。你的候选、受体、计算结果和历史批次来自各自的本地工作区。

## 工作台功能

| 页面或流程 | 在接收方机器上的使用条件 |
| --- | --- |
| 研究工作台、新建对接、批量一对一对接、历史、项目设置、数据与日志 | Python 3.10 或更新版本。第一次启动会创建空工作区，用户可以创建研究、导入自己的输入和导出记录。 |
| 候选序列、靶点登记、结构审核、批量规划 | 用户输入与相应结构文件。在线检索和下载需要访问对应的公共数据库。 |
| 单组对接、批量实算、原生模型与结果导出 | 安装 LightDock 或 HADDOCK3，完成官方示例验收，再使用已准备、通过审核的研究输入。 |
| 结构预测 | 本机 WSL 的 ColabFold 1.6.3 CPU 环境及兼容的 AlphaFold2 pTM 单体权重。 |
| 深度分析、成熟质控、正式出图 | 各工作流调用自己的工具。质控使用 cctbx/MolProbity 等，正式出图使用 PyMOL。部分打分和模拟工具需要独立安装。 |
| Repair 项目归档 | 打开页面可浏览归档布局。已有结构、评分和批次列表来自各自的本地 Repair 数据。 |

引擎、模型权重与第三方服务的配置见 [运行依赖与验收](RUNTIME.md)。

## 计算与环境

Repair 页提交任务时调用 **run_combo.sh**，并使用 **lightdock_run.py**、**consensus_refine.py** 和 **prodigy_score.py**。Windows 使用 WSL。Linux 可以直接运行 Bash。先在网页点击「检查环境」。Python 环境配置见 [environment.yml](environment.yml)，依赖、工具来源和安装脚本见 [software](software/)。

Repair 网页的计算入口只列出 [gui/jobs.py](gui/jobs.py) 中登记、且本机输入文件齐备的组合。protocols 目录中的 YAML 是协议配置，其中的 smoke 目录引用指向原项目的验证样例。工具清单中的原始环境快照也可在原项目查阅。

主工作台的真实计算需要接收方安装对应的 WSL 引擎并完成官方示例验收。结构预测还需要本地的 ColabFold 运行环境和模型权重。首次打开网页时，引擎会按照接收方的环境显示可用状态。引擎程序、权重以及原机器的验收记录请由接收方单独准备。

在 Windows 上接入 LightDock 时，现有适配器使用名为 **AMP_Docking_Ubuntu_2204** 的 WSL 发行版。把 LightDock 官方示例的 **2UUY_rec.pdb** 和 **2UUY_lig.pdb** 放在同一个本地目录。用下面的命令安装并登记引擎，再在网页的对接页面运行「官方验证」。已经安装时可以省略 **--install**。

```powershell
python AMP_Bacterial_Docking/tools/setup_lightdock_wsl.py "官方示例所在目录" --install
```

HADDOCK3 的安装和官方示例准备脚本在 [主工作台 tools](AMP_Bacterial_Docking/tools/) 中，运行该引擎前也需要在接收方机器上完成验收。

## Agent 调用

有本机终端权限的 Agent 可以在配置好的计算环境中调用脚本。**python lightdock_run.py --help** 可查看已有的命令行入口。受体、配体及运行目录由调用方提供。

网页服务监听本机地址，任务提交接口用于工作台会话。通过远程 API 或 MCP 调用需要另行部署和提供工具接口。

首次打开此目录时可在 VS Code 初始化 Git。上传前检查暂存清单。
