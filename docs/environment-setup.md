# 安装与启动

从[首页快速体验](../README.md#快速体验)开始可以先确认浏览器和 Python 依赖能正常工作。本页介绍运行外部分析工具和可选后端所需的环境。所有命令都从克隆后的 OGs2GO 根目录执行，目录需允许写入。

## Linux 与 WSL

提供的显式包锁适用于 Linux x86-64。Windows 用户可在 WSL Ubuntu 终端中安装 Linux 版 [Miniconda](https://docs.conda.io/projects/conda/en/stable/user-guide/install/linux.html) 或 Miniforge，再进行以下操作。在 Windows 的 Anaconda Prompt 里看不到 WSL 的环境，使用 WSL 终端中的 `conda env list` 检查。macOS、ARM 及原生 Windows 没有经过完整工具链验证。

首次安装前确认 `uname -m` 显示 `x86_64`，`conda --version` 与 `curl --version` 可用。若 `conda activate` 提示初始化，请执行 `conda init bash` 并重开终端。工作目录建议使用不含空格的路径，计算前另留足够的临时空间。

~~~bash
bash scripts/install_linux.sh
conda activate ogs2go
python -m ogs2go --version
python -m ogs2go doctor
~~~

脚本根据[主环境显式锁](../environment/conda-linux-64.explicit.txt)安装固定构建，包含 Python 3.11.9、OrthoFinder 3.1.5、CAFE 5.1.0、eggNOG-mapper 2.1.15 和 DIAMOND 2.0.15。脚本不会替换已有同名环境，也不会自动下载分析数据库。`doctor` 只检查路径和版本。用[三工具验收](demo-validation.md)检查实际计算。

### 升级已有环境

对于按本项目显式锁创建的主环境，在更新代码后执行以下命令。如环境来源或版本不同，先用其他环境名测试显式锁，保留原环境和已有分析。

~~~bash
conda activate ogs2go
python -m pip install --no-deps --no-build-isolation -e .
python -m pip check
python -m ogs2go doctor
~~~

如需手动创建独立环境，可运行 `conda create -n ogs2go-v1 --file environment/conda-linux-64.explicit.txt`，随后改用 `conda activate ogs2go-v1` 和上面的 pip 命令。在该终端直接运行 Python 入口。Windows 便捷脚本默认查找名为 `ogs2go` 的主环境。[environment.yml](../environment/environment.yml) 记录主要依赖，重新求解可能得到不同构建。

### 启动工作台

先按[数据库指南](eggnog-database.md)准备真实任务需要的数据库。仅浏览演示时可以跳过。每次使用时执行以下命令。

~~~bash
conda activate ogs2go
python -m ogs2go web
~~~

在浏览器中访问 [本机工作台](http://127.0.0.1:8765/)。等待计算结束后按 `Ctrl+C` 停止。一个仓库同时只运行一个 Web 实例。

## Windows 便捷入口

若仓库位于 Windows 文件系统且 WSL 可访问，Windows 端有 `python` 命令，WSL 中已按上文安装 `ogs2go`，可以在仓库根目录使用 PowerShell。先用 `wsl.exe -l -q` 确认发行版名称。下例为 Ubuntu，请替换为实际名称。未设置变量时沿用旧部署的 `OGs2GO-Ubuntu`。

~~~powershell
$env:OGS2GO_WSL_DISTRO = "Ubuntu"
.\ogs2go.cmd python -m ogs2go doctor
.\start-web.cmd
~~~

启动器在后台启动工作台。有模型文件时还会尝试启动本地模型。可查看 `logs/local-web.log` 和 `logs/local-model.log`。结束所有任务后，在同一 PowerShell 会话执行以下命令。

~~~powershell
.\ogs2go.cmd python scripts/stop_web.py
~~~

脚本检查主流 Linux Conda 安装位置，例如 `~/miniconda3`、`~/miniforge3` 和 `/opt/conda`。若使用自定义路径或发行版名称含空格，建议直接在 WSL 内激活环境并运行 Python 命令。

## 可选后端

仅安装需要的组件。将子环境建在主环境的同级目录，运行网页时保持主环境激活。

| 需要的功能 | 在 Linux 终端执行 |
| --- | --- |
| 用 R ape::chronos 定年 | `conda create -n ogs2go-dating --file environment/dating-linux-64.explicit.txt` |
| 用 R clusterProfiler 运行独立的 Enrich4NMS 接口 | `conda create -n ogs2go-enrichment --file environment/enrichment-linux-64.explicit.txt` |
| 用 llama.cpp 运行本地 Qwen3 | `conda create -n ogs2go-llm --file environment/llm-linux-64.explicit.txt` |

网页三种 GO 富集使用 Python 和 SciPy，均不需要 R。非标准路径可在启动前导出 `OGS2GO_DATING_RSCRIPT` 或 `OGS2GO_ENRICHMENT_RSCRIPT` 指向对应的 Rscript 可执行文件，`OGS2GO_LLAMA_SERVER` 指向 llama-server。

### 启用本地模型

确认接受[模型发布方条款](https://huggingface.co/Qwen/Qwen3-4B-GGUF)后，在已激活主环境的终端运行以下命令。脚本从 ModelScope 下载约 2.5 GB 的 Qwen3-4B Q4_K_M 权重，校验文件大小和 SHA256，存入 `.local/models/`。

~~~bash
python scripts/fetch_web_model.py
bash scripts/serve_model.sh
~~~

保持此终端运行，在第二个终端激活主环境并启动网页。模型服务使用本机端口 18767。仅在信任该端口服务时使用模型。未启动模型时工作台显示“规则模式”，可以正常执行三类富集。

## 常见问题

| 现象 | 检查方法 |
| --- | --- |
| 提示找不到 `config/databases.json` 或模块 | 切回含 `pyproject.toml` 的仓库根目录，检查 `which python`，确认在当前环境中完成可编辑安装 |
| 网页能打开，但新任务提示缺少依赖 | 查看“新建分析”的缺项，确认使用主环境启动，按[指南](eggnog-database.md)准备完整库 |
| 只看到 GO 编号 | 新项目建索引前运行 `python scripts/update_enrichment_databases.py --go-only`。已有报告保留建索引时的版本 |
| 端口被占用 | 确认当前运行的是哪个仓库，必要时停止原服务，再运行 `python -m ogs2go web --port 8766` |
| 没有 CAFE 结果 | 先看任务状态。跳过定年、时间树校验失败或缺少有效时间信息时仍可查看其他阶段 |
| 协作者打不开本机链接 | 本机地址仅在服务所在电脑有效。用“导出报告”生成可分享的 HTML，发送前核对敏感字段 |
