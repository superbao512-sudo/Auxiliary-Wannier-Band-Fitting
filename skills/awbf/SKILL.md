---
name: awbf
description: Prepare VASP, QE or EPW workspaces for Auxiliary Wannier Band Fitting (AWBF), inventory existing inputs, run approved post-processing, and plan coarse or overlap-triggered fine scans. Use when a user asks to invoke AWBF or prepare a Wannier band-fitting workflow.
---

# AWBF

Use the released AWBF CLI and its original orbital, window and scoring rules. See [backend inputs](references/backends.md) for the selected backend and [commands](references/commands.md) for the requested operation.

## Start from the user's scope

Identify the backend, task, source directory and writable workspace. A source described as read-only stays read-only. Inventory it with bounded directory listings and short excerpts of inputs and status files. Keep generated analysis in a separate destination. Each doping, pressure, field and projection variant needs its own input provenance.

Resolve an installed `awbf` or `awbf.x`, or a user-provided AWBF source checkout. Check `--version`. Use command argument lists and an explicit `--workdir`. Local paths and cluster module settings come from the current environment.

When asked to prepare and wait, use `scripts/prepare_workspace.py`. This helper writes the default AWBF control file, all three backend input directories, scan-setting examples and a JSON checklist. It reads the reference template from the selected AWBF checkout, or calls an already installed AWBF only for `init`. Its `--source` directory is read-only and used only to suggest source candidates. It leaves file placement to a subsequent authorized step.

~~~bash
python3 /path/to/skills/awbf/scripts/prepare_workspace.py \
  --workspace /path/to/new_analysis --backend EPW --task fit_quality \
  --awbf-root /path/to/Auxiliary-Wannier-Band-Fitting \
  --source /path/to/existing_calculation
~~~

Read `awbf-request.json` and report the chosen backend, default parameters, input roles and missing files. If state is `waiting_for_inputs`, stop the dependent task and wait for the missing data. Re-run with `--check` after inputs are supplied. State `ready_for_preflight` means the expected filenames are present, so next run AWBF `check` to validate their contents.

## Analysis and scan decisions

Run the relevant `check` before an approved analysis. Read the generated JSON, warnings and current-run provenance. Provide a concise report of metrics, energy reference and the plotting target range. `fit_quality` produces line plots. AWBF dev5 `projection` and `all` also produce orbital bar charts. Under a user restriction on bar charts, obtain an explicit request for those charts before invoking these tasks, or reuse an existing compatible projection report for planning. Keep original empirical functions intact.

For EPW, reference QE inputs belong under `inputs-file/EPW` and must match the EPW charge state and geometry. Energy windows are eV. VASP BAND.dat follows AWBF's convention of DFT energies shifted by minus EF, while QE and EPW bands use absolute energies. A derived path-marker file must be identified as derived metadata.

Use `scope` from the complete first spectrum to propose small num_wann and window groups. Use the matching group's .amn/.mmn/.eig for `prepare`. EPW library-mode examples may store matrices under different names, so verify format and provenance before planning standalone Wannier90 scans.

After coarse outputs exist, `rank` records convergence separately. `refine` measures near-Fermi overlap, preserving original fitting scores. Its default overlap threshold is 95%, with the per-point tolerance inherited from the input control file, normally 0.03 eV. If overlap is sufficient, report the candidate and finish. If lower, present the new fine-window proposal. Preserve both convergence flags even when a user accepts visual overlap.

AWBF dev5 `run` invokes standalone Wannier90. QE, VASP, EPW, phonon and Tc production steps use their own engines and site scripts. Obtain the user's required build/run/submission approvals before the corresponding action. Existing waiting/confirmation markers in a source project remain evidence of its current state.

## Completion

For preparation, deliver the workspace path and checklist, then wait for inputs. For analysis, deliver report/figure paths, near-Fermi errors, overlap when computed, path checks and convergence states. An exit code of zero is interpreted together with the JSON status. Record which calculations were actually executed. The skill itself grants no additional authorization.
