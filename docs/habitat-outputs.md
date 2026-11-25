# Habitat grids in coupled simulations

An explicit simulation (`seapodym_clte -s parfile.xml`) writes additional
habitat DYM files to the configured output directory. Their grid, mask and
dates match the corresponding population outputs. The optimization and
other diagnostic modes keep the historical set of files.

| File suffix | Field |
| --- | --- |
| `Hs` | Spawning/larval habitat passed to larval mortality |
| `Hj` | Juvenile habitat, including as a diagnostic in configurations without a juvenile cohort |
| `Hf_first` | Feeding habitat of the first autonomous habitat group |
| `Hf_first_mature` | Feeding habitat of the first computed group at or above the maturity threshold |
| `Hf_penultimate` | Feeding habitat of the penultimate computed group |
| `Hf_oldest` | Feeding habitat of the last computed group |
| `Ha_first_mature` | Seasonal habitat of the first computed mature group |
| `Ha_penultimate` | Seasonal habitat of the penultimate computed group, when mature |

`Hf` is saved before the seasonal blend. The two additional `Ha` files are
written only when `seasonal_migrations` is enabled and that mature group
exists. The output log gives the zero-based index of each computed group.
Consecutive cohorts assigned the same `age_compute_habitat` group share
the computed field.

The historical `Ha_first_maturity` file contains the last feeding habitat
computed **below** the maturity threshold. The historical `Ha_oldest` file
continues to contain the oldest group's habitat, including the seasonal
blend when enabled.
