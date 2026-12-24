# Release notes

## 1.1.0 · 2026-12-24

- Restore 36 missing files from the original source manifest, including six energy routines, 28 upstream examples, the fully relativistic Zr UPF and the Git ignore rules.
- Check for missing or shadowed SCF energy functions before material runs. The regression suite now checks all six paths and exercises the entropy and exchange-correlation routines.
- Align the AuMn input and metadata with the coupled-spinor count of 40. Test the actual Au and Mn UPF channels and allow the case names used in the Supporting Information.
- Use the default binary cache for the AuMn band workflow. Enable optional Wannier90 orbital plots with formatted UNK input.
- Include the [December WI update](https://github.com/USTC-Hu-Group/KSSOLV-WI-SCDM/commit/482b0a053118077ea535afe6874d23208669858b) in the versioned software. This update expanded the module to 53 MATLAB files. The repairs preserve those numerical files byte for byte.
- Refresh the reproducibility instructions, per-file provenance and [validation record](RELEASE_AUDIT.md).

## [1.0](https://github.com/USTC-Hu-Group/KSSOLV-WI-SCDM/releases/tag/1.0) · 2026-10-16

Initial combined KSSOLV and WI snapshot. This historical tag predates the coupled-spinor and binary-cache update.
