# Stress orientation in Central Europe (World Stress Map 2025)

## Question

How is the maximum horizontal stress (SHmax) oriented in Germany and Central Europe, and how certain is
a regional mean when the measurements are quality-ranked, axial and spatially clustered?

![Stress map of Central Europe](figures/stress_map.png)

## Key findings

| | Central Europe window | Germany |
|---|---|---|
| Records, of which quality A–C | 2,216, 1,019 (46 %) | 791, 297 (38 %) |
| Mean SHmax (A–C) | 155° | 168° |
| Mean resultant length R | 0.49 | 0.56 |
| 95 % interval, records treated as independent | 153°–157° | 164°–172° |
| **95 % interval, 200 km spatial blocks** | **142°–168°** | **155°–181°** |

1. **The regional mean is five times less certain than a standard bootstrap suggests** (26° instead of
   5° for Central Europe). Orientations stay similar over about 200 km, so nearby records are not
   independent.
2. **One mean does not describe the region.** In 11 of 52 grid cells (1°, at least 5 records) no
   dominant orientation is detectable (Rayleigh test, p ≥ 0.05).
3. **Axial statistics are needed.** 0° and 180° are the same orientation; the arithmetic mean of the
   azimuths would be 116°.

The NW–SE to NNW–SSE trend agrees with published work (Müller et al., 1992; Heidbach et al., 2018).
Local differences are shown but not interpreted.

## Data

World Stress Map Database Release 2025 (Heidbach et al., 2025,
[10.5880/WSM.2025.001](https://doi.org/10.5880/WSM.2025.001), CC BY 4.0) and Natural Earth borders. The
full CSV (15 MB) is downloaded on the first run and checked against its SHA-256. The cleaned Central
Europe records are included in `outputs/`.

## Method

1. Records without coordinates are removed. `AZI = 999` becomes missing; 180° becomes 0°.
2. Records are selected by country polygon or by a window (45.5–55.5°N, 2.5–19.5°E). Quality A–C
   (±15° to ±25°) is used.
3. Means are computed on doubled angles. If the orientations cancel out, the mean is reported as undefined.
4. Uncertainty comes from resampling whole spatial blocks of 50–300 km. Details:
   [`docs/methods.md`](docs/methods.md).
5. Map symbols are computed on the ellipsoid and then projected (EPSG:3035), so they follow geographic
   north everywhere on the map.

## Validation

`run_analysis.py` runs 25 checks and stops with an error if one fails
([`docs/validation_report.md`](docs/validation_report.md)). Unit tests cover axial statistics with known
answers, undefined means, symbol orientation, the coverage of the block bootstrap on synthetic clustered
data, the download, and the app in a fresh clone.

## Limitations

- Records are concentrated in basins and seismically active areas. The mean describes the records, not
  equal areas of crust.
- Indicators sample different depths and volumes, and focal mechanisms and breakouts give different
  means (146° and 171°).
- The 1° means are simple bins, not the WSM smoothing method.
- With only 9–43 blocks at 200–300 km, the block intervals are themselves approximate.

## Reproduce

```bash
pip install -r requirements.txt
python -m pytest                      # no download needed
python spatial_uncertainty.py         # no download needed
streamlit run app/streamlit_app.py    # no download needed
python run_analysis.py                # full workflow, downloads the WSM file
```

The app and `filter_stress_data()` select records by region, quality and indicator, an idea taken from the
WSM online tool CASMO. Tested with Python 3.12 and 3.13.

## Origin of the components

| Component | Origin |
|---|---|
| Stress records and quality ranking | WSM 2025 (GFZ) |
| Axial statistics, Rayleigh test, block bootstrap | published methods, implemented in `src/orientation_stats.py` |
| Selection by region, quality and indicator | idea from CASMO, own implementation |
| Workflow, spatial uncertainty, maps and app | this project |

The December 2026 revision (block bootstrap, undefined means, download fix, tests and documentation) was
made with the help of an AI assistant (Claude, Anthropic). This is an independent student project, not
official GFZ or World Stress Map software.

## References and licence

- Heidbach, O., et al. (2018). The World Stress Map database release 2016: Crustal stress pattern across scales. *Tectonophysics* 744, 484–498.
- Heidbach, O., Rajabi, M. (2026). Patterns of contemporary horizontal stress orientation in the Earth's crust derived from the World Stress Map Database 2025. *Solid Earth* 17(5), 735–745.
- Heidbach, O., et al. (2025). WSM Technical Report 25-01. https://doi.org/10.48440/wsm.2025.001
- Mardia, K. V., Jupp, P. E. (2000). *Directional Statistics*. Wiley.
- Müller, B., et al. (1992). Regional patterns of tectonic stress in Europe. *J. Geophys. Res.* 97(B8), 11783–11803.

Code: MIT. The WSM data keep their own licence (CC BY 4.0).

Hamed Jamalzehi, Graduate Student, Geodesy and Geoinformation Science, TU Berlin
