# Backend input roles

Use a separate workspace for each physical condition. Within it, input.dat configures input_root and output_root. Standard layout is inputs-file/VASP, inputs-file/QE and inputs-file/EPW.

| Operation | VASP | QE | EPW |
|---|---|---|---|
| Fermi reference | OUTCAR with calculated E-fermi | scf.out or pw.out with calculated Fermi energy | Same-charge QE scf.out or pw.out in EPW input directory |
| Projection analysis | POSCAR/CONTCAR and PDOS_*.dat per element | scf.in and *.pdos_atm* per site/shell | Matching QE scf.in and *.pdos_atm* in EPW |
| Band/window analysis | BAND.dat | band.dat.gnu | Corresponding QE band.dat.gnu |
| Fit comparison | BAND.dat plus *_band.dat | band.dat.gnu plus *_band.dat | QE band.dat.gnu plus EPW-generated *_band.dat |
| Path evidence | KLABELS, KPOINTS; Wannier labelinfo when available | bands.out or band.out, Wannier labelinfo | Same-charge QE path and EPW labelinfo or declared derived markers |

Use custom keys such as qe_scf_out, qe_band_gnu, qe_kpath_file and epw_fit_band to resolve names. Most ordinary file keys are relative to the backend input folder. *_fit_band and explicit --dft-band/--wannier-band are relative to the workspace. Explicit absolute paths also work. Preserve original reference files and record source-to-destination mapping when copying.

fit_quality needs neither PDOS nor an original DFT engine invocation. all means projection + band. A standalone band task with num_band=auto needs the matching prior projection report, or a user-selected manual num_band.

All energy windows use eV. near_fermi_window is the half-width relative to the computed EF. Keep default EF detection on auto until a verified reference is supplied. Cell, pseudopotentials, charge state, spin/SOC and k path must correspond. Different hole concentrations can have different EF.

## Optional complete-grid planning

scope needs a seed .win, complete .eig, reference DFT band file and valid AWBF projection JSON. prepare additionally needs the .amn/.mmn interface matching each projection set, num_wann and mesh. Changing num_wann may require new projections and interface files. EPW nbndsub and Wannier num_wann describe the projected subspace, while QE nbnd describes the available Bloch bands.

## Read-only source example

A hole-series source may contain case/config.json, status.json, SELECTED_FIT.json, fitting_epw/, qe_band/, reports/ and epw/. Inspect SELECTED_FIT.json before choosing a trial directory. A status such as WAITING_FOR_FIT_CONFIRMATION indicates pending authorization for downstream production. Files named run_after_confirmation.sh are inspected as text unless execution is explicitly authorized. Keep project-specific paths and concentrations in local notes rather than in this portable skill.
