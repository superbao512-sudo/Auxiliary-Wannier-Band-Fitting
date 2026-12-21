# 在 Linux 服务器或超算上安装 AWBF

AWBF 使用自己的用户安装前缀和当前计算目录，安装方式参考 VASPKIT 的用户目录安装和 `PATH` 配置。适用于只有普通用户权限的环境。[VASPKIT 安装说明](https://vaspkit.com/installation.html)

## 源码安装

建议复用服务器已提供的 Python 3.8 或更新版本环境。这一路径从当前环境读取 NumPy 和 Matplotlib，适用于登录节点无法联网的情况。

```bash
bash setup.sh --source --python /path/to/python3 --use-existing-python
export PATH="$HOME/.local/bin:$PATH"
awbf --version
```

省略 `--use-existing-python` 时，安装脚本会创建独立虚拟环境，并从预编译 wheel 安装依赖。提供本地目录可离线安装。在能联网且与目标机 Python、CPU 架构和 Linux ABI 匹配的环境准备 wheel。

```bash
python3 -m pip download --only-binary=:all: -r requirements.txt --dest wheelhouse
bash setup.sh --source --python python3 --wheelhouse /path/to/wheelhouse
```

默认前缀为 `$HOME/.local`。保留多个版本时，给各版显式指定前缀。

```bash
bash setup.sh --source --python python3 --use-existing-python \
  --prefix "$HOME/opt/awbf-dev5"
export PATH="$HOME/opt/awbf-dev5/bin:$PATH"
```

## 已构建的 Linux 二进制

拿到与机器匹配的发行包后，在发行目录执行下列命令。安装脚本会检查 `awbf.x` 的版本，并提供 `awbf` 和 `awbf.x` 两个入口。独立发行包中的 `bin/awbf.x` 会自动选用。

```bash
bash setup.sh --binary ./bin/awbf.x --prefix "$HOME/opt/awbf-dev5"
export PATH="$HOME/opt/awbf-dev5/bin:$PATH"
awbf --version
awbf.x --workdir . --task init
```

Linux 发行包应标注 CPU 架构和已验证的系统 `glibc` 基线。目标机与现有二进制的架构或依赖不匹配时，可选源码安装。单文件运行时需要可写、允许执行的临时目录，超算站点可通过 `TMPDIR` 指定。[PyInstaller 的 Linux 兼容性说明](https://pyinstaller.org/en/stable/usage.html#making-gnu-linux-apps-forward-compatible)

## 项目路径

进入计算工作区后运行 `awbf` 打开菜单。若需要从其他目录控制同一项目，传入 `--workdir /path/to/calculation`。首次处理时用 `awbf --task init` 创建模板，然后把同一材料的参考数据放到对应的后端目录。带有绝对路径和哈希的扫描清单应在新服务器的工作区重新生成。扫描计算调用本机的 Wannier90，可通过 `--wannier-exe /path/to/wannier90.x` 指定版本和安装路径。[完整使用流程](USAGE.md)

