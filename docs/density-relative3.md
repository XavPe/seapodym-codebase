## Three groups (J3)

Replace the stage selector and set the lower age of the old group.
This example uses a boundary at 2250 days from the start of age zero:

```xml
<density_likelihood_data value="0" />
<density_likelihood_weight value="1" />
<density_likelihood_stages value="relative3" />
<density_old_min_days value="2250" />
```

Choose a boundary that exactly starts a mature cohort after the first
mature cohort. The engine sums the effective cohort durations, including
the larval and juvenile classes. It never rounds a requested threshold
to a neighbouring bin. A 2250-day boundary gives zero-based index 25
for 90-day cohorts or index 75 for 30-day cohorts. Both are examples.
When reverting to J2, remove `density_old_min_days`. When reverting
to either original mode, remove both new elements.

Keep the total and young targets. Replace the J2 adult target by two
non-overlapping biomass targets under the same output directory:

- `output/output_F0/alb_density_input_mature.dym`: mature cohorts below the boundary
- `output/output_F0/alb_density_input_old.dym`: cohorts from that boundary onwards, including the plus group

All cohorts from the boundary onwards must have maturity at least 0.5.
Rebuild group targets for the selected biology and age bins. Equality of
the sums does not prove that the reference uses the right age classification.

For each group g, let SSE(g) be the sum of squared density errors and
SS(g) the sum of squared reference densities over the same scored cells
and dates. J3 is the mean of the three ratios SSE(g)/SS(g). Every SS(g)
must be strictly positive. This is a dimensionless spatial density cost.
The log reports zero-based cohort boundaries and the three ratios and
denominators in `DENSITY_RELATIVE3`. The latitude and integrated biomass
extensions are outside J3. Their experimental XML weights cause an error
in this build so that a composite fit cannot silently switch to J3.
