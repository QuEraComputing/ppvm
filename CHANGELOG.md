# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [Unreleased]

## [0.6.0](https://github.com/QuEraComputing/ppvm/compare/v0.5.0...v0.6.0) - 2026-12-18

### Added

- *(vihaco)* [**breaking**] upgrade to vihaco 0.9.0 and SST v2 ([#336](https://github.com/QuEraComputing/ppvm/pull/336))

## [0.5.0](https://github.com/QuEraComputing/ppvm/compare/v0.4.1...v0.5.0) - 2026-12-10

### Removed

- *(python)* [**breaking**] `ppvm.squin_interpreter` and the `GeneralizedTableauSimulator` and `GeneralizedTableauSimulatorTask` exports. The simulator moves to bloqade-circuit as `bloqade.ppvm`, so `bloqade-ppvm` no longer depends on `kirin-toolchain` or `bloqade-circuit` ([#331](https://github.com/QuEraComputing/ppvm/pull/331))

### Other

- install from PyPI and crates.io instead of git ([#328](https://github.com/QuEraComputing/ppvm/pull/328))

## [0.4.1](https://github.com/QuEraComputing/ppvm/compare/v0.4.0...v0.4.1) - 2026-11-19

### Fixed

- *(ppvm-sym)* correct real-valued results in Term arithmetic ([#305](https://github.com/QuEraComputing/ppvm/pull/305))

## [0.4.0](https://github.com/QuEraComputing/ppvm/compare/v0.3.1...v0.4.0) - 2026-11-19

### Added

- *(stim-parser)* fuse consecutive compatible instructions like Stim ([#291](https://github.com/QuEraComputing/ppvm/pull/291)) ([#301](https://github.com/QuEraComputing/ppvm/pull/301))
- *(stim)* CSS frame sampler with exact loss and leakage ([#306](https://github.com/QuEraComputing/ppvm/pull/306))

### Other

- Upgrade ppvm-vihaco to vihaco v0.7.0 ([#289](https://github.com/QuEraComputing/ppvm/pull/289))

## [0.3.1](https://github.com/QuEraComputing/ppvm/compare/v0.3.0...v0.3.1) - 2026-11-17

### Added

- post-selected measurement via `GeneralizedTableau.project` ([#299](https://github.com/QuEraComputing/ppvm/pull/299))

## [0.3.0](https://github.com/QuEraComputing/ppvm/compare/v0.2.1...v0.3.0) - 2026-11-09

### Other

- Change semantics of reset to also reset loss and leakage ([#287](https://github.com/QuEraComputing/ppvm/pull/287))

## [0.2.1](https://github.com/QuEraComputing/ppvm/compare/v0.2.0...v0.2.1) - 2026-11-06

### Other

- Marginalize two-qubit pauli error on lost partners ([#284](https://github.com/QuEraComputing/ppvm/pull/284))

## [0.2.0](https://github.com/QuEraComputing/ppvm/compare/v0.1.2...v0.2.0) - 2026-11-05

### Other

- Add reset_leakage and reset_loss as stim tags ([#280](https://github.com/QuEraComputing/ppvm/pull/280))

## [0.1.2](https://github.com/QuEraComputing/ppvm/compare/v0.1.1...v0.1.2) - 2026-11-04

### Other

- Add some missing impls for PauliSum ([#277](https://github.com/QuEraComputing/ppvm/pull/277))

## [0.1.1](https://github.com/QuEraComputing/ppvm/compare/v0.1.0...v0.1.1) - 2026-10-23

### Fixed

- *(hash)* spread high-bit keys across buckets in tableau and Pauli-word maps ([#267](https://github.com/QuEraComputing/ppvm/pull/267))
- *(tableau)* use FoldHashMap for two-qubit rotation coefficients ([#268](https://github.com/QuEraComputing/ppvm/pull/268))

### Other

- add crates.io READMEs for the published crates ([#265](https://github.com/QuEraComputing/ppvm/pull/265))
