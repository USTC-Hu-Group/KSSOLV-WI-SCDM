# KSSOLV with WI-SCDM

**Version 1.1.0** · [Release notes](CHANGELOG.md) · [Validation](RELEASE_AUDIT.md) · [Dependencies](docs/wi/DEPENDENCIES.md)

This MATLAB implementation constructs a common Wannier subspace across a uniform k mesh using the selected columns of the density matrix (SCDM). It supports scalar and spinor states, PAO-based target selection and filtering, direct Hamiltonian interpolation, and an optional interface to Wannier90. The KSSOLV solver, WI module and example pseudopotentials are included.

## Reproducing the study

This is the software repository for *Automated multi-k SCDM Wannierization with spin–orbit coupling support in KSSOLV* by Yifan Ma, Kai Wu, Weiyi Wang, Shizhe Jiao, Sheng Chen, Yankai Mo, Yehao Zeng, Qunxiang Li, Jinlong Yang and Wei Hu.

| Goal | Start here |
| --- | --- |
| Check the implementation in MATLAB | Run the [synthetic example](example/wi/analytic/README.md) and [regression tests](tests/wi/README.md) below. |
| Run an electronic-structure workflow | Follow the [diamond Si](example/wi/si_scalar/README.md) or [AuMn with SOC](example/wi/soc_aumn/README.md) guide. |
| Recompute the reported statistics, figures and tables | Extract **Supporting Data v1.3** supplied with the manuscript. In its root, run `python -m pip install -r requirements.txt` followed by `python verify.py`. That archive contains 120 configurations and 600 matched route records. |

The software and Supporting Data have independent version numbers. Full wavefunction checkpoints and the Wannier90 executable are excluded. The examples generate their own data.

## Quick start

Use a fresh MATLAB session at the repository root. The analytic example requires neither a DFT calculation nor an external executable.

```matlab
KSSOLV_startup;
report = run_wi_example('analytic');
disp(report.records);
summary = run_wi_tests;
disp(summary);
```

The demo checks orthogonality and energies on the input mesh for scalar and spinor states. It writes results under `example/wi/analytic/_output/`. Check `summary.skipped` if Optimization Toolbox is unavailable. See [validation limits](RELEASE_AUDIT.md) for the distinction between these checks and material calculations.

MATLAB R2023a was used for the release checks. Automatic filter fitting requires Optimization Toolbox (`lsqcurvefit`). The optional localization stage requires a separate Wannier90 executable (study version 3.1.0). Set `W90_COMMAND` to its executable path if `wannier90.x` is unavailable on the shell path. Use `KSSOLV_startup` for path setup. Recursively adding the repository would expose test fixtures and conflicting case drivers.

## Material workflows

Use one fresh MATLAB process per stage. The first two commands only validate input files, dependencies and PAO counts.

```text
matlab -batch "run_wi_example('si','check')"
matlab -batch "run_wi_example('soc','check')"
```

For the Si calculation, run the following commands in order. Substitute `'soc'` to run AuMn. The case directory names `'si_scalar'` and `'soc_aumn'` also work as selectors.

```text
matlab -batch "run_wi_example('si','scf')"
matlab -batch "run_wi_example('si','nscf')"
matlab -batch "run_wi_example('si','scdm')"
matlab -batch "run_wi_example('si','wlmf')"
```

The first three stages produce the direct interpolations. The optional `wlmf` stage performs localization and comparison using Wannier90. AuMn uses 40 coupled spinor PAOs and 90 NSCF bands. Both material calculations can require substantial memory, disk space and time. Use separate working copies for independent runs. Re-exporting wavefunctions replaces earlier case-local UNK data.

By default, NSCF writes a binary cache. For Wannier90 orbital plots in the AuMn example, set `WI_WRITE_UNK=1` before NSCF to write formatted UNK files. The text export alone is estimated at 46.85 GiB. See [file formats](docs/wi/FILE_FORMATS.md).

## Paper terminology and code

| Label in the study | MATLAB entry point or option |
| --- | --- |
| Automated multi-k SCDM | `write_input_files` and `scdm_m` |
| PAO projectability | `compute_pao_projectability` and `pao_spinor_harmonics` |
| WI-SCDM | `compute_scdm_only_bands(...,'Method','wi-scdm')` |
| WI-SCDM-HT | `'Method','wi-scdm-f','TransformN',0.5` or `'TransformN',3.0`. The default is 0.5. |
| W90-SCDM | `run_w90_scdm_reference` |
| SCDM+MLWF | `run_wannier90` and `compare_w90_bands` |

See [module guide](docs/wi/CODE_STRUCTURE.md), [energy and error conventions](docs/wi/ERROR_METRICS_VITALE2020.md) and [source manifest](docs/wi/SOURCE_MANIFEST.json). The optional source check `python tools/audit_branch.py` uses the Python standard library. Run it on a clean checkout before generating any outputs.

## Citation and redistribution

Please cite the study using the title and authors above and identify the software as **KSSOLV-WI-SCDM 1.1.0**, [USTC-Hu-Group/KSSOLV-WI-SCDM](https://github.com/USTC-Hu-Group/KSSOLV-WI-SCDM). Record the commit for any modified checkout. Cite KSSOLV, SCDM, the Hamiltonian transformation, pseudopotential sources and Wannier90 as applicable.

The original [KSSOLV README](README) and third-party notices are retained. See [source provenance and license status](THIRD_PARTY_NOTICES.md) for the licenses and open questions specific to each component. No single license is asserted for the combined distribution.
