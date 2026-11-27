# Changelog

All notable changes to the public MitoCart releases are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project uses [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.9.0] - 2026-11-28

First public release.

### Added

- MIT license and this public changelog starting at 0.9.0.
- Shared-directory database install script `scripts/install_database.sh`.
  The reference database is distributed as a separate Release asset
  (`mitocart-db-2026.10.tar.gz`) and is not stored in the source repository.
- CLI `--version` / `-V` from a single `__version__` string (`0.9.0`).
- A missing-database check in `MitoCart.py` (does not intercept `--help` or `--version`).
- Minimal public unit tests that do not require sequencing reads.
