# Changelog

User-facing changes to NMPC, newest first. Each release has a section named
for its version; [RELEASING.md](RELEASING.md) says what a version promises and
how numerical changes are reported. Changes on master that are not yet
released are under **Unreleased**.

Sections within a release: **Added**, **Changed**, **Deprecated**,
**Removed**, **Fixed**, and **Numerical changes** (anything that can move a
plan, with the configurations affected, the expected effect, the evidence,
and whether to re-fly or retune).

## [Unreleased]

### Added

- Embedded registry metadata for ESP-IDF (`idf_component.yml`, `Kconfig`, and
  dual-mode `CMakeLists.txt` depending on `espressif/eigen`), PlatformIO
  (`library.json`), and Zephyr (`zephyr/module.yml`, `zephyr/Kconfig`,
  `zephyr/CMakeLists.txt`), plus automated `sfwa/nmpc` release publishing
  (`.github/workflows/publish.yml`).
- ESP-IDF v5.4 CI builds (`esp32s3` and `esp32c6`) and `compote` component
  packaging checks, plus CI version synchronization checks for `library.json`
  and `idf_component.yml`.
- Citation metadata in `CITATION.cff` (CFF 1.2.0) with algorithmic paper
  references and CI version synchronization checks.

## [2.0.0-rc.1] - 2026-12-08

The first candidate for `2.0.0`, the first numbered release of NMPC version 2.
Version 2 is a rewrite: the earlier C, C66x and Python implementation
(version 1, tag `legacy`) is removed and shares no interface with it.

### Added

- A header-only C++17 library on Eigen: the problem concept, a
  box-constrained Gauss-Newton iLQR solver with analytic derivatives built for
  real-time iteration, the plan as a policy with feedback gains, and
  derivative checks ([#8]).
- Optional per-stage Jacobians (`NMPC::Jacobians::PerStage`), which keep the
  plans and shrink the workspace ([#9]).
- Inner-loop building blocks (`Incremental`, `NoCorrection`,
  `AttitudeCascade`, `Butterworth2`) and the reference table and clock
  (`PathTable`, `Clock`), with a fractional plan advance ([#8]).
  *Experimental in 2.0: see [RELEASING.md](RELEASING.md#experimental-interfaces).*
- Optional solve deadline callback (`Options::out_of_time`, `Result::out_of_time`)
  for bounded control-period execution ([#12]).
- `Options::stop_unchanged_retries` to halt regularisation retries when a
  backward pass repeats a refused predicted decrease ([#14]).
- Explicit distinction between finite trials and round-off convergence
  confirmation ([#15]).
- `NMPC/Version.h`, with `NMPC_VERSION_MAJOR`, `_MINOR`, `_PATCH`,
  `_PRERELEASE`, `_STRING` and `NMPC_VERSION`. The CMake package carries the
  same version, and `find_package(nmpc 2.0)` accepts any later 2.x
  release (a pre-release such as `2.0.0-rc.1` comes before `2.0.0`) ([#12]).
- Install rules and a CMake package: `find_package(nmpc)` gives `nmpc::nmpc`,
  installing `LICENSE` under `share/licenses/nmpc` and, with downloaded Eigen,
  its `COPYING.*` files under `share/licenses/nmpc/eigen3` ([#12], [#17]).
- CMake options matching UKF's: `NMPC_EIGEN_VERSION` and `NMPC_EIGEN_URL` to
  download another Eigen (3.3 or newer, unpatched), `NMPC_USE_SYSTEM_EIGEN`
  for an installed Eigen 3.3 to 5, `NMPC_EIGEN_UNROLLING_LIMIT` and
  `NMPC_INSTALL`. Beside UKF, NMPC's Eigen options default to UKF's, and a
  configure that would give the program two Eigens fails ([#12]).
- CI on the same configurations as UKF (GCC 13 and 15, Clang 18 and 22, macOS,
  Ninja, Eigen 3.2.8, 3.4.0 and 5.0.0), with installed-package consumers, and
  a Cortex-M7 instruction-count gate under QEMU ([#8], [#12], [#17]).

### Changed

- Optimised backward-pass small-matrix kernels, active-set gain solves,
  double-buffered residual caching, scaling fast paths, `solve_box_qp()`, and
  optional `eigen-mcu` small-GEMM dispatch, reducing Cortex-M7 instruction
  counts and updating the accepted baseline ([#16], [#18], [#20]).
- Replaced the legacy v1 `LICENSE` file (which referenced the removed
  `ccs-c66x/` and `qpDUNES` components) with the standard MIT licence text.

### Fixed

- Review findings fixed before the first candidate ([#9], [#10], [#11]): the
  box QP holds commands whose bounds meet, stops on a relative tolerance and
  limits a step at any bound its target crosses; `PathTable::span` clamps to
  its window; `AttitudeCascade` compares rates in the vehicle's axes;
  `advance(N)` keeps the last command and gain; an uphill or non-finite
  predicted decrease is not reported as converged; gains reach the plan only
  after a whole valid backward pass.
- Additional correctness fixes across the solver, box QP, SO(3) helpers,
  derivative checker, reference table and inner-loop blocks ([#19]):
  prevented active-set cycling and premature free-variable exits in
  `solve_box_qp()` with non-finite rejection; floored raised regularisation by
  `regularisation_min` and preserved lowest-regularisation gains on
  `NoProgress`; tracked absolute cost scale for `precision_floor` with linear
  costs; switched `so3_left_jacobian_inverse` to the exact closed form and
  added the `O(r^4)` small-angle term to `so3_log`; preserved NaN errors in
  `CheckResult`; guarded `PathTable::span`, `Policy::stage_index` and
  `clamp()`; eliminated low-cutoff float DC drift in `Butterworth2`; and
  primed `AttitudeCascade` against first-tick derivative kick.
- Fixed Ninja builds for `benchmark`, GoogleTest and Google Benchmark ([#17]).

[#8]: https://github.com/sfwa/nmpc/pull/8
[#9]: https://github.com/sfwa/nmpc/pull/9
[#10]: https://github.com/sfwa/nmpc/pull/10
[#11]: https://github.com/sfwa/nmpc/pull/11
[#12]: https://github.com/sfwa/nmpc/pull/12
[#14]: https://github.com/sfwa/nmpc/pull/14
[#15]: https://github.com/sfwa/nmpc/pull/15
[#16]: https://github.com/sfwa/nmpc/pull/16
[#17]: https://github.com/sfwa/nmpc/pull/17
[#18]: https://github.com/sfwa/nmpc/pull/18
[#19]: https://github.com/sfwa/nmpc/pull/19
[#20]: https://github.com/sfwa/nmpc/pull/20
