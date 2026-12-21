# AWBF 使用流程

使用 `awbf` 启动菜单或执行命令。以下命令也可以使用 `python3 -B /path/to/awbf/AWBF.py` 作为入口。工作区内的 `input.dat` 控制读取、绘图和评分。[Linux 安装说明](INSTALL.md)

## 使用顺序

| 步骤 | AWBF 功能 | 输入与输出 |
|---|---|---|
| 1. 初始化和预检 | `init`，`check` | 创建 `input.dat` 与 `inputs-file`、`outputs-file`。确认后端和文件完整性 |
| 2. 投影和初窗 | `projection`，`band` 或 `all` | 读取 PDOS、费米能级和 DFT 能带，按原经验规则输出投影、`num_wann` 和窗口建议 |
| 3. 生成粗扫 | `scope`，`prepare` | 从首算 `.eig` 和投影报告圈定小范围，用各投影组的接口文件准备候选 |
| 4. 执行和汇总 | `run`，`rank` | 在已分配的计算资源上逐个拟合和汇总。每份输入、日志和结果保存在独立候选目录 |
| 5. 检查局部重合度 | `refine` | 读取粗扫的已有插值输出。达到设定值时留判定报告，低于设定值时给出新的可选细扫参数 |
| 6. 看图和详细报告 | `fit_quality` | 使用原匹配及评分规则，输出指定候选的能带叠图、误差图和详细报告 |

以 QE 为例，先建立项目目录，再在里面放置同一计算条件的 `scf.in`、`scf.out`、PDOS、DFT 能带及路径文件。VASP 使用同源的 `POSCAR` 或 `CONTCAR`、`OUTCAR`、`PDOS_*.dat` 和 `BAND.dat`。原 AWBF 约定 VASP 的 `BAND.dat` 已扣费米能级，QE 的 DFT 能带使用绝对 eV。EPW 后端读取插值能带时，参考输入使用同体系 QE 文件。

```bash
awbf --workdir . --task init
awbf --workdir . --backend QE --task check --for-task all
awbf --workdir . --backend QE --task all
awbf --workdir . --backend QE --task fit_quality \
  --wannier-band /path/to/seed_band.dat
```

粗扫可用菜单 4 或 CLI。每个固定投影组保留一份 `plan.json` 和各候选的运行结果。示例从一个组的一份既有粗扫目录生成可选细扫。

```bash
awbf --workdir . --backend QE --task scan \
  --scan-action refine --scan-dir ./coarse_n009 --refine-dir ./refine_n009 \
  --scan-spec ./refine_settings.json
```

配置记录在独立文件中。默认重合度门槛为 95%，误差容差来自原 `input.dat` 的 `max_allowed_near_fermi_error`，缺省为 0.03 eV。下面示例显式配置容差和步长。

```json
{
  "min_overlap": 0.95,
  "overlap_error_ev": 0.03,
  "step_ev": 0.10,
  "radius": 1,
  "allow_unconverged": true
}
```

重合度是在 `near_fermi_window` 内的已匹配 DFT 采样点中，绝对能量差不超过容差的比例。收敛状态单独保存。`allow_unconverged` 允许没有已收敛候选时用正常结束并写出能带的结果作诊断。程序优先检查可用的已收敛结果。在同一类候选中，至少一组达到重合度门槛时结束扫描规划。可用 `--scan-case c003` 指定粗扫中心。程序按每组已有的模型、网格和矩阵生成细扫，并沿用原评分和排序。

输出 `refinement.json` 记录触发判断、分子分母、选中的粗扫候选和两种收敛状态。生成 `prepare.json` 时，可以继续用 `prepare` 创建细扫输入并选择是否运行。[扫描参数与结果说明](SCAN.md)

