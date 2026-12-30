# Changelog

This project follows [Semantic Versioning](https://semver.org/).

## [1.1.0] - 2026-12-31

Some fixes change results. Re-run benchmarks made with 1.0.0 before comparing them with 1.1.0.

### Fixed

- Sites with methylation above 0% and up to 1% were read as fractions, so 1% was scored as 100%.
  ONT values are now always read as percentages, and the truth scale is set once per file.
- With several `--mod-codes`, each code was compared with the truth as a separate site. Codes are
  now summed per site.
- Bismark coverage files, which use 1-based positions, were matched one base off.
- Pileups from older modkit releases, which separate some columns with spaces, gave no sites.
- Differences of exactly 10 or 20 percentage points could be left out of `within_10pct` and
  `within_20pct` because of floating-point rounding.
- `--canonical-only` removed every site when chromosome names had no `chr` prefix.
- The error-by-coverage panel left out sites with the highest coverage.

### Added

- Installation with `pip` and a `methontbench` command.
- `--version` option, and clear errors for missing files and unusable truth values.
- Tests, continuous integration, a simulated example dataset and citation metadata.

### Changed

- The density panel uses a log colour scale, and per-chromosome labels no longer overlap the
  next panel.
- The documentation now gives the 6-column truth layout correctly (methylated and unmethylated
  counts) and states that `--exclude-sex-mito` keeps chrX.

## [1.0.0] - 2026-07-03

- Initial release.

[1.1.0]: https://github.com/j-jamshidi/MethONTBench/compare/v1.0.0...v1.1.0
[1.0.0]: https://github.com/j-jamshidi/MethONTBench/releases/tag/v1.0.0
