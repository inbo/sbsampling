# sbsampling 0.1.0

* Added `energy_balance()`, `energy_reference()` and `energy_reference_points()`
  to measure spatial balance for discrete or continuous spatial domains using
  the energy balance measure.
* Added `sample_srs()` for simple random sampling from continuous spatial
  domains (useful as a benchmark).
* Added `sample_grts()` and `sample_sobol()` for spatially balanced sampling
  from continuous spatial domains.
* Added `get_coverage_hex()` to pre-compute H3 cell indices covering an input
  geometry.
* Added `sample_hex()` for spatially balanced sampling from the H3 discrete
  global grid system.
* Added a `NEWS.md` file to track changes to the package.
* Add [`checklist`](https://inbo.github.io/checklist/) infrastructure.

# sbsampling 0.0.1

* Initial version.
