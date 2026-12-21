# AI 代理调用 AWBF

## 安装调用 skill

仓库的 `skills/awbf/` 可以作为独立 skill 交给其他 AI。支持 Codex 的环境可将整个目录复制到 `~/.codex/skills/awbf`，然后使用 `$awbf` 调用。其他代理可读取 `skills/awbf/SKILL.md`，并运行其准备脚本。

~~~bash
python3 skills/awbf/scripts/prepare_workspace.py \
  --workspace /path/to/new_analysis --backend EPW --task fit_quality \
  --awbf-root /path/to/Auxiliary-Wannier-Band-Fitting \
  --source /path/to/read_only_calculation
~~~

它生成标准目录、默认 `input.dat`、扫描设置和 `awbf-request.json`。缺项时状态为 `waiting_for_inputs`，补齐后用 `--check` 刷新为 `ready_for_preflight`，再调用 AWBF 做内容预检。源目录用于只读列出候选文件。[skill 使用流程](skills/awbf/SKILL.md)

AWBF 的命令行和 JSON 文件可以直接接入 AI 代理、Python 脚本或工作流调度器。以下流程使用已安装的 awbf 命令。源码入口可以替换为 python3 -B /path/to/AWBF.py。

## 任务与授权

AI 应先明确材料、后端、计算工作区、参考费米能级和目标能区。把用户授权的操作记录到当前任务。init、check、projection、band、fit_quality、scope、prepare、rank 和 refine 处理已有数据。run 会调用外部 Wannier90 并占用计算资源。安装新依赖、构建二进制和通过 Slurm 提交作业时，沿用用户及所在集群的授权要求。

在超算上通过绝对路径选择用户已核对的 Wannier90，使用站点指定的计算节点、MPI 和模块环境。现有拟合规则、轨道计数及评分阈值由 AWBF 处理，AI 通过配置调整扫描范围和重合度门槛。

## 命令调用

调用命令时把参数作为列表传给子进程。工作区及带空格的文件名会作为完整参数传入。

~~~python
import json
import subprocess
from pathlib import Path

work = Path("/path/to/MgB2").resolve()
base = ["awbf", "--workdir", str(work), "--backend", "QE"]

def invoke(*arguments):
    completed = subprocess.run(
        [*base, *arguments], text=True, capture_output=True, check=False
    )
    if completed.returncode:
        raise RuntimeError(
            f"AWBF exited with {completed.returncode}\n{completed.stderr}\n{completed.stdout}"
        )
    return completed

invoke("--task", "check", "--for-task", "fit_quality")
invoke("--task", "fit_quality")
report = json.loads(
    (work / "outputs-file/QE/fit_quality.json").read_text(encoding="utf-8")
)
print(report["quality"], report["near_rmse"], report["near_max"])
~~~

init 用于新工作区。check --for-task all 预检 PDOS 和 DFT 输入，all 顺序执行投影与选窗。单独执行 band 且 num_band=auto 时，需要同一工作区的有效投影分析结果。AI 需要检查 check 的返回值及本次输入记录，再读取生成文件。

## 从首算到粗扫

1. 用 projection 或 all 获取 projection_suggestion.json。参考报告内的投影、num_wann 和数据来源。
2. 用 scope 读取首算的完整 .eig、.win、DFT 能带和投影报告，生成 num_wann 分组及各组 prepare.json。
3. 对每组生成与其投影数一致的 Wannier90 接口文件。已有矩阵与当前组匹配时可直接复用。
4. 用 prepare 生成候选。读取 plan.json 的 cases 和 eligible 字段，选择用户批准的候选运行。
5. 运行结束后用 rank 汇总。同一工作区、后端、DFT 文件和配置应与准备候选时一致。

~~~bash
awbf --workdir /path/to/work --backend QE --task scan --scan-action scope \
  --scan-spec /path/to/scope-spec.json --scan-dir /path/to/new-scope

awbf --workdir /path/to/work --backend QE --task scan --scan-action prepare \
  --scan-spec /path/to/new-scope/g01_n006/prepare.json --scan-dir /path/to/new-coarse

awbf --workdir /path/to/work --backend QE --task scan --scan-action rank \
  --scan-dir /path/to/new-coarse
~~~

已获得计算授权并进入合适资源分配后，单个候选使用下列入口。

~~~bash
awbf --workdir /path/to/work --backend QE --task scan --scan-action run \
  --scan-dir /path/to/new-coarse --scan-case c004 \
  --wannier-exe /path/to/wannier90.x
~~~

scope、prepare 和 refine 的输出目录使用新路径。每个候选的 run 目录只运行一次。重新计算使用新扫描目录，原结果继续作为对照。迁移到另一台服务器时，用当前数据和路径重新生成计划。

## 按重合度选择细扫

局部重合度定义为近费米窗口内，已匹配 DFT 采样点的绝对能量误差不超过容差的比例。默认最低比例为 0.95，单点容差沿用 input.dat 中的 max_allowed_near_fermi_error，缺省为 0.03 eV。near_fermi_window 控制相对于费米能级的评估半宽。各设置文件中的能量单位均为 eV，重合度使用 0 到 1 的比例。

以下是可选的 refine-settings.json。

~~~json
{
  "min_overlap": 0.95,
  "overlap_error_ev": 0.03,
  "step_ev": 0.10,
  "radius": 1,
  "allow_unconverged": true
}
~~~

~~~bash
awbf --workdir /path/to/work --backend QE --task scan --scan-action refine \
  --scan-dir /path/to/coarse --scan-case c003 \
  --refine-dir /path/to/new-refinement --scan-spec /path/to/refine-settings.json
~~~

省略 scan-case 时由 AWBF 选择中心。程序优先评估已收敛候选，再按原排序选择满足门槛的结果。allow_unconverged=true 允许缺少可用收敛候选时读取已正常写出能带的诊断结果，并保留 disentanglement 和 localisation 状态。

| refinement.json 的 status | AI 下一步 |
|---|---|
| overlap_met | 向用户报告达到重合度门槛，并注明 anchor 中的实际比例、误差和收敛状态 |
| below_threshold | 读取 prepare_spec，把新窗口和资源需求提交用户确认，获批后再 prepare 和 run |
| no_feasible_points | 报告全网格窗口检查结果，回看当前投影方案与扫描边界 |
| no_usable_candidate | 查看 coarse_cases 中的失败、待运行及路径检查问题 |

## 机器可读结果和退出码

| 文件 | AI 应读取的字段 |
|---|---|
| outputs-file/后端/input_check.json | status、details、error、run_id |
| outputs-file/后端/projection_suggestion.json | recommendations、num_wann、fermi_energy、inputs |
| outputs-file/后端/band_suggestion.json | 各组能窗建议和路径可行性 |
| outputs-file/后端/fit_quality.json | quality、validation_status、near_rmse、near_max、crossing_consistent、diagnostics |
| outputs-file/后端/last_run.json | run_id、status、exit_code、config_sha256、outputs、warnings |
| 扫描目录/plan.json | seed、num_wann、cases、eligible、source_sha256 |
| 扫描目录/ranking.json | cases、status、rank、near_rmse、near_max |
| 细扫目录/refinement.json | status、anchor、min_overlap、overlap_error_ev、candidates、prepare_spec |

projection_suggestion.json 中的 num_wann 位于 recommendations 的每个元素内。check 的具体检查内容和警告位于 details 中，失败时保存 error。last_run.json 用于常规分析，扫描入口使用相应目录中的 JSON。

退出码 0 表示命令完成或按 enable 设置跳过。它也可对应带警告的分析、待运行的扫描汇总，以及 no_feasible_points 的细扫判断。参数错误和无法使用的输入返回非零，refine 的 no_usable_candidate 返回 1，argparse 用法错误返回 2。run 透传 Wannier90 的退出码。AI 需要同时检查命令退出码与 JSON 状态。

AWBF 的旧质量评分、路径核查和收敛状态各有字段。MgB₂ 九投影 c003 的默认重合度达到 100%，局域化达到迭代上限。报告时同时给出两者，让用户根据目标能区决定是否采用。

## 提供给其他 AI 的调用指令

> 请使用 AWBF 的命令行处理指定材料。先确认后端和工作区，运行相应 check 并读取本次 JSON。按原投影与选窗规则生成首轮范围，粗扫后用可配置的近费米重合度判断是否生成细扫方案。读取 fit_quality.json 和 refinement.json 汇报误差、路径检查、收敛状态及最佳窗口。构建、运行 Wannier90 和提交调度作业遵守当前任务授权。每次操作保留配置、日志和数据哈希。图表类型遵守当前用户要求。

[安装说明](INSTALL.md) · [完整扫描配置](SCAN.md) · [MgB₂ 示例](examples/MgB2/README.md)

