# Fitting biomass density by stage

These are optional objectives for `seapodym_densities`. Without
`density_likelihood_stages`, the existing total and density-at-age paths
are unchanged. Use a single species, no fishing (all fishery masks off),
no spin-up, a 30-day model step, and monthly DYM2 targets on the model grid.
The cost uses February, May, August and November after `nb_step_to_skip`.
This is an observation calendar, independent of cohort duration.

## Two groups (J2)

Set the following elements once, directly under the existing `<par>`.
Edit existing elements instead of adding duplicates. The total/biomass
branch sets the weight to 1. The explicit unit weight below is optional.

```xml
<density_likelihood_data value="0" />
<density_likelihood_weight value="1" />
<density_likelihood_stages value="equal" />
```

Start at the first cohort after larval and juvenile stages, as in
`CalcSums()`. Assign the entire cohort to young if its maturity is
below 0.5 and to adult otherwise. This rule also applies to a continuous
maturity schedule. Both groups must exist. Do not substitute the first
age with 15% maturity.

For each scored cell and date, add the squared young error and the
squared adult error. The errors are differences in biomass density
(t/km²). J2 has units t²/km⁴. There is no area weighting or group
normalization. Separate stock and parameter terms are unchanged.
Check `DENSITY_OBJECTIVE mode=equal`, `DENSITY_STAGES` and
`DENSITY_SUPPORT` in the log.

Supply these DYM2 inputs in the F0 output directory. For
`<strdir_output value="output/" />` and species `alb` the paths are:

- `output/output_F0/alb_density_input.dym` (total)
- `output/output_F0/alb_density_input_young.dym`
- `output/output_F0/alb_density_input_adult.dym`

Replace `alb` with the species code. SEAPODYM appends `output_F0` in
no-fishing mode. Create the directory and stage the files before running.
The model does not generate targets from a parfile. Generate all targets
from the same reference, using that reference's numbers per km² times
body weight in kg divided by 1000, with consistent group boundaries.
A raw density-at-age file is not a biomass target.

Use identical wet masks, centre coordinates and month coverage across
targets. Zero all fields outside the intended common wet area. A strictly
positive total target selects the cell and date. Individual group targets
may be zero. Their sum must match the total within floating-point tolerance.
Zero predictions on this fixed support still contribute to the loss.
The density output remains the sum over groups.

## Checks

Build with `make -f Makefile.den` in a clean source tree with ADMB configured.
Compile and run `tests/test_density_stages.cpp` with a C++11 compiler.
For a real case, compare the components with independent sums on the same
cells and months and use the native Taylor test to check derivatives.
Recheck the baseline total and age paths with the new elements absent.
