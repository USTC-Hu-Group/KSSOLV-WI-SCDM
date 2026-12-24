# Verification for KSSOLV-WI-SCDM 1.1.0

The 2026-12-24 checks used MATLAB R2023a on Windows with Optimization Toolbox and a clean MATLAB path. The [machine-readable record](docs/wi/VALIDATION_RESULTS.json) includes the numerical results, regression group names and resolved files.

## Repeating the checks

Start from a clean checkout. Run the integrity check before generating example outputs. Use a new MATLAB process for each material.

```text
python tools/audit_branch.py
matlab -batch "restoredefaultpath; run_wi_example('analytic'); summary=run_wi_tests; disp(summary)"
matlab -batch "restoredefaultpath; run_wi_example('si','check')"
matlab -batch "restoredefaultpath; run_wi_example('soc','check')"
```

| Check | Observed result |
| --- | --- |
| Synthetic scalar and spinor states | Both direct methods reproduced the input mesh energies to within 1.2 × 10⁻¹³ eV. The largest orthogonality residual was below 1.3 × 10⁻¹⁵. |
| WI regression suite | 11 groups passed, 0 skipped. Includes six SCF energy-function lookups, scalar energy tests, and checks of the fully relativistic Au and Mn channels. |
| Diamond Si | 8 PAOs. Input checks and one SCF iteration completed on a 6×6×6 mesh with 12 bands and a 30 Ha cutoff. |
| AuMn with SOC | 40 coupled PAOs. Input checks and one SCF iteration completed on a 4×4×4 mesh with 42 bands and a 40 Ha cutoff. The NSCF target uses 90 input bands. |
| Wannier90 plotting options | With no formatted files, requiring orbital plots stops with an explicit input error. The default path reaches the checkpoint check without requesting plots. |
| MATLAB dependency scan | `matlab.codetools.requiredFilesAndProducts` resolved 243 files inside the checkout for the example files and launchers. Dynamic paths need separate runtime checks. |

### One-iteration material check

This optional diagnostic is slower than the input checks. From the repository root choose one case per fresh MATLAB session. The example uses `'si_scalar'`. For AuMn set `name = 'soc_aumn'`. The diagnostic does not write a converged checkpoint.

```matlab
name = 'si_scalar';
KSSOLV_startup;
folder = fullfile(pwd,'example','wi',name);
addpath(folder,'-begin');
cd(folder);
if strcmp(name,'soc_aumn'), enable_soc_blochham_compat; end
[cry,opt,metadata] = run_scf('PrepareOnly',true);
opt.maxscfiter = 1;
[~,~,~,info] = scf(cry,opt);
assert(numel(info.Etotvec)==1);
assert(all(isfinite([info.Etot,info.Eentropy,info.Exc])));
```

A nonconvergence warning is expected at this limit. The checks establish that the first iteration reaches the energy routines. Full SCF convergence, NSCF, material-specific fitting, external Wannier90, optional screened exchange and GPU execution were outside this release check. See the [study workflows](README.md) and [third-party notices](THIRD_PARTY_NOTICES.md).

The [source inventory](docs/wi/SOURCE_MANIFEST.json) covers each distributed file apart from the inventory itself. The October integration records in the earlier Git history and the historical standalone test results describe older snapshots.
