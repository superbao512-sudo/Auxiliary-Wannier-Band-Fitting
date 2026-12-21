# AWBF 1.1.0-dev5

AWBF（Auxiliary Wannier Band Fitting）用已有的 QE、VASP 或 EPW 结果辅助拟合 Wannier 能带。功能包括 PDOS 积分与投影推荐、基于 DFT 能带的能窗建议、拟合质量报告，以及从首算能谱生成粗扫并按近费米重合度选择细扫。

AWBF analyzes existing DFT and Wannier90 data. The project provides a user-level installer, command-line and interactive interfaces, and a runnable MgB₂ post-processing example.

## 超级快速使用
1 让你的ai接入超算服务器或者本地的liunx环境（指令：连接服务器，这是主机号：……，端口：……，用户：……，密码：……。连上请汇报！）
2 连接成功后，ai指令：请将dev5安装包安装到：（给一个路径），并且独立运行里面的例子（这部分最好给出你服务器中对应wannier软件位置）。（建议将dev5源代码下载放入服务器中）
3 安装完成后，你想计算什么材料以及使用QE/VASP\EPW直接告诉ai调用这个软件即可。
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


