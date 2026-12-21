# AWBF 1.1.0-dev5

AWBF（Auxiliary Wannier Band Fitting）用已有的 QE、VASP 或 EPW 结果辅助拟合 Wannier 能带。功能包括 PDOS 积分与投影推荐、基于 DFT 能带的能窗建议、拟合质量报告，以及从首算能谱生成粗扫并按近费米重合度选择细扫。

AWBF analyzes existing DFT and Wannier90 data. The project provides a user-level installer, command-line and interactive interfaces, and a runnable MgB₂ post-processing example.

## 超级快速使用

准备好一个能连接服务器、执行终端命令的 AI，把下面三段指令按顺序发给它。将尖括号中的内容替换为自己的信息。

**1. 连接服务器**

> 请连接我的 Linux 服务器或超算。主机为 `<主机地址>`，SSH 端口为 `<端口>`，用户为 `<用户名>`，使用我提供的登录方式。连接成功后，汇报主机、当前目录和 Python 环境。

**2. 安装 AWBF 和调用 skill**

> 请从 https://github.com/superbao512-sudo/Auxiliary-Wannier-Band-Fitting 获取源码，保存到 `<源码目录>`。阅读 `skills/awbf/SKILL.md` 和 `INSTALL.md`，将 dev5 安装到 `<安装前缀>`，配置好 `awbf` 命令。有 NumPy、Matplotlib 的环境可用源码安装，也可使用 Releases 中已构建的 Linux 包。将仓库中的 AWBF skill 加入你支持的 skill 目录，或按该文件的指令调用。最后汇报版本和运行命令。

[安装说明](INSTALL.md) · [dev5 安装包](https://github.com/superbao512-sudo/Auxiliary-Wannier-Band-Fitting/releases/tag/v1.1.0-dev5) · [AI 调用说明](AI_USAGE.md)

**3. 为自己的材料准备输入**

> 使用 AWBF skill 为 `<材料名称>` 准备分析，后端为 `<VASP、QE 或 EPW>`。只读检查已有数据目录 `<源目录>`，在 `<新的分析目录>` 建立工作区，生成默认 `input.dat` 和缺项清单。说明各输入文件应放到哪里，然后等待我补充或确认数据。不同浓度、压力或电场条件各用独立工作区。数据齐全后先做 AWBF 预检，再按我授权的范围分析、作图或规划扫描。构建和提交计算任务前先给出具体方案，等我确认。

准备脚本会记录 `waiting_for_inputs`；补齐文件后，用 `--check` 刷新清单，再进入 AWBF 内容预检。[准备工作区的命令](AI_USAGE.md#安装调用-skill)

需要先体验示例时，可告诉 AI：

> 请在 `<新示例工作区>` 复现仓库自带的 MgB₂ 16×16×12 后处理示例，核对拟合报告、出图和扫描规划，汇报结果及输出位置。

[MgB₂ 示例](examples/MgB2/README.md) 使用已归档数据，完成这一步即可检查 AWBF 安装和分析功能。后续执行新的 Wannier 拟合时，再提供服务器上的 Wannier90 路径和计算资源要求。

## dev5 下载

[dev5 预发布](https://github.com/superbao512-sudo/Auxiliary-Wannier-Band-Fitting/releases/tag/v1.1.0-dev5) 提供源码包、Linux x86-64 二进制包和 SHA256SUMS。二进制在 glibc 2.17 环境验证了安装、MgB₂ 出图和扫描规划。

~~~bash
sha256sum -c SHA256SUMS
tar -xzf awbf-1.1.0-dev5-linux-x86_64.tar.gz
cd awbf-1.1.0-dev5-linux-x86_64
bash setup.sh
export PATH="$HOME/.local/bin:$PATH"
awbf --version
~~~

## 快速开始

已有带 NumPy 和 Matplotlib 的 Python 环境时，从源码目录执行。

```bash
bash setup.sh --source --python python3 --use-existing-python
export PATH="$HOME/.local/bin:$PATH"
awbf --version
bash examples/MgB2/demo.sh "$PWD/MgB2-demo" awbf
```

在自己的计算目录打开 AWBF 菜单，或用命令行开始项目。

```bash
awbf --task init
awbf --backend QE --task check --for-task all
awbf --backend QE --task all
```

`awbf` 默认把当前计算目录作为工作区，`--workdir DIR` 可以指定其他目录。菜单、批处理、粗扫和细扫共用同一个命令。

- [Linux 安装、离线安装与二进制使用](INSTALL.md)
- [功能和完整使用流程](USAGE.md)
- [粗扫、细扫和重合度判据](SCAN.md)
- [MgB₂ 16×16×12 示例、数据和预期结果](examples/MgB2/README.md)
- [发行版本和验收结果](RELEASE.md)
- [AI 代理调用说明](AI_USAGE.md)
- [可安装的 AWBF skill](skills/awbf/SKILL.md)，支持 VASP、QE、EPW 默认工作区和待输入清单。

源码目录包含原有经验规则及其回归检查。安装与示例采用相对项目路径。Wannier90 引擎和本地 Slurm 脚本由计算环境提供。


