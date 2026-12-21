# AWBF 固定投影窗口扫描

使用已完成的 Wannier90 接口文件。扫描只改变显式列出的外窗、冻结窗参数，保持投影、网格、能带数和 AWBF 原有经验规则。每套不同的投影或网格使用各自的接口矩阵和扫描目录。

扫描规格 JSON 的路径相对于规格文件所在目录。以已经完成的 16×16×12 MgB₂ 为例，`seed` 指向同目录下的 `mgb2.win`、`mgb2.eig`、`mgb2.amn`、`mgb2.mmn` 的公共文件名。使用 `include_existing` 时，`c000` 可以复用该目录中的已收敛 `mgb2.wout`、`mgb2_band.dat` 和同源的高对称点记录。下列偏移仅展示输入格式。

```json
{
  "seed": "/path/to/wannier/mgb2",
  "dft_band": "/path/to/QE/band.dat.gnu",
  "include_existing": true,
  "offsets_ev": [{"dis_froz_max": -0.25}, {"dis_froz_max": 0.25}]
}
```

```sh
awbf.x --workdir /path/to/fit_workspace --task scan --scan-action prepare \
  --scan-spec /path/to/spec.json --scan-dir /path/to/new_scan
awbf.x --workdir /path/to/fit_workspace --task scan --scan-action rank \
  --scan-dir /path/to/new_scan
```

VASP 侧使用自己的工作区和 OUTCAR 中的费米能级，并传入已减去同一费米能级的 BAND.dat。QE 的能带文件使用绝对能量。

`prepare` 检查完整网格和投影矩阵的维度，记录输入哈希，剔除全网格外窗能带数不足或冻结带数超限的候选。菜单 4 支持准备与汇总。`rank` 保留待运行、未收敛及失败候选，并调用原有拟合评分。排名先比较独立检查状态和费米面交叉一致性，再比较近费米 RMSE、近费米最大误差和全窗口 RMSE。单位为 eV。

在已经分配的计算节点上，可以显式启动某个候选。

```sh
awbf.x --workdir /path/to/fit_workspace --task scan --scan-action run \
  --scan-dir /path/to/new_scan --scan-case c001 --wannier-exe /path/to/wannier90.x
```

程序为该候选创建独立的 `run` 目录，复用输入矩阵并保存日志。要重跑候选，请使用新扫描目录。构建的 Linux 执行文件默认将 `user_work` 放在可执行文件旁；批处理可用 `--workdir` 指定。

## 从首算结果生成扫描区间

`scope` 读取首算的 `.win`、完整 `.eig`、配套 DFT 能带和 AWBF 投影报告。使用报告原有的投影建议，并可按 PDOS 权重顺序扩展少量轨道壳层。以费米能为坐标原点，根据首算带边和指定目标能区确定窄的候选范围。运行本步骤时只需能谱和投影报告。

```json
{
  "seed": "/path/to/mgb2",
  "dft_band": "/path/to/inputs-file/QE/band.dat.gnu",
  "projection_report": "/path/to/projection_suggestion.json",
  "target_relative_ev": [-1.0, 1.0],
  "extend_shells": 1,
  "step_ev": 0.5,
  "points_per_axis": 3,
  "edge_margin_ev": 0.05
}
```

```sh
awbf.x --workdir /path/to/fit_workspace --task scan --scan-action scope \
  --scan-spec /path/to/spec.json --scan-dir /path/to/scope
```

`scope.json` 使用相对于费米能级的 eV。组目录中的 `prepare.json` 使用绝对 eV，可以直接交给 `prepare`。与首算匹配的投影组复用已有接口文件。其他组生成单独的 `.win` 接口模板，完成相应投影的 Wannier90 接口后再执行 `prepare`。首算能谱、投影和矩阵数目会在准备时核对。目前从 PDOS 扩展投影的入口适用于非自旋极化数据。

## 按重合度选择细扫

`refine` 使用同一工作区和已有粗扫目录。它使用 AWBF 原有能带匹配、横坐标对齐和误差定义，在 DFT 参考的近费米窗口内统计能量差不超过容差的采样点比例。原拟合等级、费米穿越一致性和两种收敛状态进入报告。穿越带检查失败的候选需要复核。

```sh
python3 -B AWBF.py --workdir /path/to/fit_workspace --task scan --scan-action refine \
  --scan-dir /path/to/coarse_scan --refine-dir /path/to/refine_decision
```

可加 `--scan-spec /path/to/refine_settings.json` 调整判据。菜单 4 的细扫入口支持相同配置。

| JSON 项 | 含义与默认值 |
|---|---|
| `min_overlap` | 最低重合比例，0 到 1，默认 0.95 |
| `overlap_error_ev` | 单点绝对能量差容差，默认沿用原近费米误差阈值，缺省 0.03 eV |
| `step_ev` | 两个上限的细扫步长。省略时各自取相邻粗扫间隔的五分之一，缺少相邻点时取 0.10 eV |
| `radius` | 向中心每侧试探的步数，1 到 4，默认 1 |
| `allow_unconverged` | 默认 true。缺少可用收敛候选时，允许使用正常写出插值带的粗扫输出，收敛状态单独记录 |

可以加 `--scan-case c003` 指定中心。自动模式优先使用已收敛候选，并优先保留已达到重合度门槛的候选。同一条件下沿用原排序。重合度等于门槛也视为达到要求。

- `overlap_met` 保存判定报告 `refinement.json`。
- `below_threshold` 同时保存一份 `prepare.json`。程序固定两个下限，在粗扫中心两侧缩小步长，略过粗扫已有窗口，按首算全网格谱筛选新组合。界限处也可以试探粗扫区间之外的可行点。
- `no_feasible_points` 记录不合格窗口和全网格检查结果。
- `no_usable_candidate` 记录未完成、输入问题或需复核的候选。

`prepare` 可以读取新生成的绝对能量窗口。它会复核粗扫使用的种子输入、能谱和矩阵哈希。

```sh
python3 -B AWBF.py --workdir /path/to/fit_workspace --task scan --scan-action prepare \
  --scan-spec /path/to/refine_decision/prepare.json --scan-dir /path/to/refined_scan
```

在新服务器上复用原始数据时，从新工作区重建扫描清单，保证路径和文件校验对应新位置。[安装与用法](USAGE.md)
