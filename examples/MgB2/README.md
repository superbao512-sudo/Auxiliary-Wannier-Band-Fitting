# MgB₂ 16×16×12 示例

这是一份可搬到其他服务器的 QE 与 Wannier90 后处理示例。晶胞来自块体 MgB₂ 零压结构优化，NSCF 完整网格有 3072 个 k 点和 32 条 DFT 带。基准 Wannier90 采用 B:p 六个投影，解纠缠和局域化均达到收敛判据。

## 运行

从发行目录启动。脚本将数据复制到新建的工作区，再做输入预检、原规则投影和选窗、叠图评分以及粗扫候选生成。它只读取已归档的首算和拟合输出。

```bash
bash examples/MgB2/demo.sh "$PWD/MgB2-demo" awbf
```

直接用源码时，同一个脚本接受解释器命令。

```bash
bash examples/MgB2/demo.sh "$PWD/MgB2-demo" python3 -B "$PWD/AWBF.py"
```

工作区中的 `outputs-file/QE` 包含能带、PDOS、拟合叠图和报告，`scope/scope.json` 保存 6、7、9 条三组的粗窗建议。该示例的控制文件评估费米能级 ±1 eV。预期费米能级为 9.7031 eV，近费米 RMSE 为 10.60 meV，最大误差为 35.41 meV，AWBF 原评分为 `warning`。独立检查记录为 `review`，因为 QE 路径输出提供了高对称节点距离。可用 `expected.json` 对照各项结果。

## 数据来源和计算边界

- `inputs-file/QE/` 包含同体系结构、SCF 费米能级、PDOS、DFT 能带和收敛后的 Wannier 插值。
- `first_calculation/` 包含 16×16×12 的首算 `.win` 和完整 `.eig`，可用来验证窗口方案。
- `SHA256SUMS` 记录示例输入的原始字节。可以在本目录执行 `sha256sum -c SHA256SUMS`。
- 运行自己材料的粗扫与细扫时，使用同一投影方案生成自己的 `.amn` 和 `.mmn`，并用 AWBF 的 `prepare` 准备候选。附带示例覆盖已有数据分析和扫描规划。[扫描使用说明](../../SCAN.md)

