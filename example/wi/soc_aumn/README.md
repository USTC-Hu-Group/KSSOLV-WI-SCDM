# AuMn noncollinear SOC

The inherited two-atom AuMn input uses PBE, 40 Ha, `nspin=4`, noncollinearity/SOC, 34 valence electrons and initial Mn moment 3 along z. SCF is 4x4x4/42 bands; NSCF is 6x6x6/90 bands. The generic G-K1-K2-K3-G-K4 path has 121 points; these are not automatically assigned symmetry labels. The fully relativistic Au and Mn channels each give 20 coupled spinor columns. Summing 2j+1 over the channels gives 40 PAOs for the cell, matching the target dimension J=40 for the 90 input bands.

`structure.xsf` is the reference structure in Angstrom; the stage script specifies the equivalent Bohr cell/coordinates. `run_scf.m` reads the expected spinor dimension from `case_metadata.json` and compares it with the UPF channels. The JSON also records structure and pseudopotential hashes and a text storage estimate.

From the repository root, use a fresh MATLAB process per stage:

```text
matlab -batch "run_wi_example('soc','check')"
matlab -batch "run_wi_example('soc','scf')"
matlab -batch "run_wi_example('soc','nscf')"
matlab -batch "run_wi_example('soc','scdm')"
matlab -batch "run_wi_example('soc','wlmf')"
```

The launcher initializes this bundled KSSOLV, selects the case, and activates `enable_soc_blochham_compat` before class construction/loading. No separate WI setup or external KSSOLV-root configuration is needed. PP inputs come from the bundled `ppdata/default_FR`; fitting requires Optimization Toolbox. `wlmf` additionally requires external Wannier90 (`W90_COMMAND`) for localization. The default binary cache supports band comparisons. Orbital plots require setting `WI_WRITE_UNK=1` before the NSCF stage. The launcher enables plots when formatted `.NC` files are present. Set `W90_PLOT=0` to skip them or `W90_PLOT=1` to require them. See [dependencies](../../../docs/wi/DEPENDENCIES.md).

`check` validates SOC APIs, fully relativistic PP headers/valences and PAO count without SCF. Subsequent stages need preceding converged checkpoints. Outputs include SCF/uniform/path/SCDM/comparison checkpoints, `tmp/UNK_cache/wavefunctions.bin` or formatted `tmp/UNK*.NC`, SCDM/overlap/Cube files, errors, logs and `wannier90_post`.

The input check expects 64 SCF points and 40 coupled spinor PAOs. The earlier validation record used the legacy counting rule. Full SOC SCF/NSCF, magnetic convergence, material fitting and external MLWF were not repeated. The inherited estimate of 46.85 GiB text UNK is not a newly measured storage or memory requirement. This protocol is not the minimal demo and is not a newly certified magnetic ground state.
