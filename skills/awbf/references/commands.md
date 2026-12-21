# AWBF commands for an AI agent

Resolve awbf from PATH, or invoke python3 -B /path/to/AWBF.py. Always pass an explicit --workdir and backend.

## Prepare a workspace

~~~bash
python3 /path/to/skills/awbf/scripts/prepare_workspace.py \
  --workspace /path/to/new_work --backend EPW --task fit_quality \
  --awbf-root /path/to/AWBF --source /path/to/read_only_case
~~~

The helper creates input.dat, inputs-file and outputs-file for all three backends, scan-settings and awbf-request.json. The source is inventoried at its top level. Source candidates are suggestions for subsequent authorized file placement.

After the user supplies the missing inputs, refresh the checklist.

~~~bash
python3 /path/to/skills/awbf/scripts/prepare_workspace.py --workspace /path/to/work --check
awbf --workdir /path/to/work --backend EPW --task check --for-task fit_quality
awbf --workdir /path/to/work --backend EPW --task fit_quality
~~~

The helper checks filename availability. AWBF check validates file contents. Use projection, band or all for the corresponding authorized analysis. AWBF dev5 projection and all also generate bar charts. Where a user restricts bar charts, obtain an explicit request for them before invoking these tasks.

## Coarse and fine planning

~~~bash
awbf --workdir /path/to/work --backend QE --task scan --scan-action scope \
  --scan-spec /path/to/scope.json --scan-dir /path/to/new_scope
awbf --workdir /path/to/work --backend QE --task scan --scan-action prepare \
  --scan-spec /path/to/group/prepare.json --scan-dir /path/to/new_coarse
awbf --workdir /path/to/work --backend QE --task scan --scan-action rank \
  --scan-dir /path/to/coarse
awbf --workdir /path/to/work --backend QE --task scan --scan-action refine \
  --scan-dir /path/to/coarse --refine-dir /path/to/new_decision \
  --scan-spec /path/to/refine.json
~~~

scope.example.json requires actual first-calculation paths. Its paths resolve relative to the specification file. The helper's refine.json configures the default 95% overlap threshold, 30 meV point tolerance and 0.1 eV fine step.

refinement.json status overlap_met records a sufficient near-Fermi overlap. below_threshold points to prepare_spec for new windows. no_feasible_points records rejected neighbors. no_usable_candidate requires reviewing incomplete, failed or incompatible coarse outputs. Starting a new Wannier90 fit uses the separate run action under the user's execution permissions.

## Read the result

| File | Useful fields |
|---|---|
| awbf-request.json | state, inputs, next_command, read_only_source |
| outputs-file/BACKEND/input_check.json | status, details, error |
| outputs-file/BACKEND/fit_quality.json | quality, validation_status, near_rmse, near_max, crossing_consistent, diagnostics |
| plan.json | cases[].eligible, num_wann, source_sha256 |
| ranking.json | cases[].status, rank when present, errors |
| refinement.json | status, anchor.overlap, threshold, convergence flags, prepare_spec |

Use each physical state's own SCF, structure, PDOS, reference band and interpolation. Most ordinary file settings resolve from the backend input directory. *_fit_band and explicit --dft-band/--wannier-band resolve from the workspace. Regenerate plans after moving inputs to another machine because they record absolute paths and hashes.

## Reusable request

> Use the AWBF skill for MATERIAL with backend BACKEND. Read SOURCE without modifying it. Create WORKSPACE with default input.dat, input folders and a missing-input checklist. Wait for the user to supply missing files. Then run the relevant AWBF preflight and authorized analysis. Keep the original empirical rules and the same physical-state reference. Report near-Fermi overlap, errors, path checks and convergence. Propose fine windows if the configured overlap threshold is unmet. Follow current build, plotting and compute permissions.

[Upstream AI invocation guide](https://github.com/superbao512-sudo/Auxiliary-Wannier-Band-Fitting/blob/main/AI_USAGE.md)
