# Statistical methods

## Axial mean

SHmax is an axis: 170° and 10° are only 20° apart. Angles are doubled, averaged as unit vectors and
halved. R is the length of the mean vector (1 = all parallel, 0 = no preferred orientation).

If orientations cancel out, as 0° and 90° do, R is zero and the mean vector has no direction. Rounding
errors would still give an angle, so `axial_mean()` returns NaN in this case. A small but non-zero R gives
an angle with little meaning; the Rayleigh p-value of every grid cell is therefore stored in
`data/processed/gridded_mean_shmax_1deg_AC.csv`.

![Mean per 1° cell](../figures/gridded_mean_shmax.png)

## Spatial dependence

Mean cos(2Δ) of the angle difference Δ between two A–C records, by distance. Independent records would
give R² = 0.24 at every distance (`data/processed/orientation_similarity_by_distance.csv`).

| Distance (km) | 0–10 | 10–25 | 25–50 | 50–100 | 100–200 | 200–300 | 300–500 | 500–900 |
|---|---|---|---|---|---|---|---|---|
| Similarity | 0.66 | 0.63 | 0.62 | 0.53 | 0.35 | 0.23 | 0.22 | 0.15 |

The similarity reaches the background level at about 200 km. Records closer than this share information,
so the number of independent observations is much smaller than 1,019.

## Block bootstrap

The records are assigned to square blocks in EPSG:3035 and whole blocks are resampled 2,000 times
(`python spatial_uncertainty.py`, `data/processed/spatial_block_bootstrap.csv`).

| Resampling unit | Central Europe: blocks, 95 % interval | Germany: blocks, 95 % interval |
|---|---|---|
| Single records | –, 153°–157° | –, 164°–172° |
| 50 km | 219, 147°–162° | 71, 159°–177° |
| 100 km | 108, 145°–164° | 37, 157°–180° |
| 200 km (reported) | 43, 142°–168° | 15, 155°–181° |
| 300 km | 23, 140°–167° | 9, 157°–183° |

Values above 180° continue past north (181° = 1°). The interval grows up to about 200 km and then stays
similar, which fits the distance table. The Rayleigh p-value for the whole region (10⁻¹⁰⁶) assumes
independent records and should not be quoted as evidence.

In a synthetic test with clustered records, the block interval contained the true mean in more than 85 %
of the cases, the single-record interval in fewer than 60 % (`tests/test_core.py`).
