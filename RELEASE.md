# AWBF 1.1.0-dev5 预发布

dev5 提供可在 Linux 用户目录安装的源码版与单文件二进制版，附带 MgB₂ 16×16×12 后处理示例、全网格能谱和扫描规划入口。原始经验规则的源码摘要由 tests/rules_v10.json 固定。

## 已完成的验收

- Linux x86-64，glibc 2.17，Python 3.10.15，NumPy 2.1.2，Matplotlib 3.9.2，PyInstaller 6.17.0。
- 从两个归档分别解包并安装到独立用户前缀，在包含空格的路径下运行。
- MgB₂ 基准近费米 RMSE 为 10.6022 meV，最大误差为 35.4052 meV，保留原 warning 评分。
- 两版均生成 PNG/PDF 叠图和 6、7、9 条三组扫描规划，每组 9 个可行窗口。
- 已有九投影 c003 在默认 30 meV 容差下重合度为 100%。收紧到 2 meV 后为 68.9873%，生成 8 个细扫窗口。
- [机器可读验收结果](docs/dev5-validation.json)。

## 下载与构建

[预发布附件](https://github.com/superbao512-sudo/Auxiliary-Wannier-Band-Fitting/releases/tag/v1.1.0-dev5) 提供源码归档、Linux x86-64 二进制归档及 SHA256SUMS。归档和二进制沿用此前已完成的 dev5 构建。

源码可使用已有 NumPy 和 Matplotlib 环境。生成自己的二进制时，在目标 Linux 架构上使用新输出目录。

~~~bash
python3 -m pip install --only-binary=:all: -r requirements-build.txt
bash scripts/build_linux.sh /path/to/python3 /path/to/new-build-output
~~~

## 拟合示例

包内示例为解纠缠及局域化均已收敛的六投影基准，便于复现报告和扫描规划。此前九投影 c003 的近费米 RMSE 为 3.31 meV、最大误差为 9.89 meV，可供近费米拟合参考。其局域化达到迭代上限，细扫报告保留该收敛信息。

