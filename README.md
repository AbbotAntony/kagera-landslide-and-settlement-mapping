# Mapping Landslide-Prone Slopes and Settlement Exposure in Kagera Region, Tanzania

**Settlement change since the 2016 earthquake**

A magnitude 5.9 earthquake struck Kagera Region, Tanzania, on 10 September 2016. This project maps the region's landslide-prone slopes and measures how much settlement lies on and below them, and how much of it has been built since July 2016, two months before the earthquake.

[![Map of Kagera with landslide-prone slopes, settlement, shaking and faults, and before and after images of two sites](map_preview.jpg)](EarthQuake%20Map.png)

*Click the map for the full-size version. Yellow and green symbols mark 1 km squares that contain settlement on or below a prone slope, so they are larger than the settlement itself.*

## Main results

- Settlement grew from 105.8 km² in July 2016 to 165.2 km² in July 2026, a rise of 56%.
- Landslide-prone slopes cover 387 km². About 103 ha of settlement (0.6%) lies on or below them, and 40 ha of that is new since July 2016.
- In all eight councils, settlement grew faster in 2016–2019 than in 2019–2026. This includes councils about 200 km from the epicentre, so it is not evidence of rebuilding after the earthquake.

![Settlement growth over time and by council](results_figures/fig1_settlement_growth.png)

![Settlement on and below landslide-prone slopes, by council](results_figures/fig2_settlement_near_slopes.png)

## Method

1. **Settlement:** each 10 m pixel is dated by when it was first mapped as built-up, in six-month steps.
2. **Landslide-prone slopes:** 25° or steeper, in patches of 1 ha or more, from a 30 m elevation model.
3. **Below a slope:** ground up to 500 m downhill of a prone slope, as long as the line back up to the slope is steeper than 20°.
4. **Shaking:** peak ground acceleration from the USGS ShakeMap.
5. **Before and after images:** Google Earth views of Kaagya and Bakoba. No clear 2016 images were found, so 2014 images show the time before the earthquake.

The map layout follows Fig. 6 of Wang et al. (2026).

## Files

| File | What it is |
|---|---|
| `EarthQuake Map.png` | The final map, made in QGIS 3.44 |
| `kagera_settlement_growth.py` | Downloads the settlement data and measures growth |
| `kagera_slope_earth_engine.js` | Exports elevation and slope from Google Earth Engine |
| `kagera_prone_slopes.py` | Finds the prone slopes, the ground below them and the settlement on both |
| `kagera_satellite_earth_engine.js` | Exports the satellite background from Google Earth Engine |
| `kagera_results_figures.py` | Makes the two figures and the council table |
| `kagera_region.gpkg`, `kagera_councils.gpkg` | Boundaries, joined from the 2022 census wards |
| `wsf_kagera/` | Settlement pixels and area for every six months |
| `slope_results/` | Slope zones (1 = prone, 2 = below) and settlement near them |
| `results_figures/` | The figures and the council table |

## Run it

To remake the figures from the data already in this repository:

```
pip install -r requirements.txt
python kagera_results_figures.py
```

To repeat the whole analysis:

1. Run `python kagera_settlement_growth.py` (Python 3.11 or newer). It downloads the settlement data.
2. Run `kagera_slope_earth_engine.js` in the [Earth Engine Code Editor](https://code.earthengine.google.com). Put its two exports, `kagera_elevation.tif` and `kagera_slope.tif`, in this folder. They are over GitHub's 100 MB limit, so they are not included here.
3. Run `python kagera_prone_slopes.py`. It needs about 3 GB of free memory.
4. Run `python kagera_results_figures.py`.

The map itself was laid out by hand in QGIS.

## Limits

- "Landslide-prone" here means steep. Rock, soil, rain and past landslides were not included, so this is not a landslide forecast.
- The strongest shaking in Kagera was about 0.10 g, and most prone slopes are far from the epicentre.

## Data sources and credits

- **Settlement:** World Settlement Footprint Tracker, DLR and MindEarth, CC BY 4.0, [doi:10.5281/zenodo.20424537](https://doi.org/10.5281/zenodo.20424537). Clipped to Kagera.
- **Slope:** Copernicus DEM GLO-30. © DLR e.V. 2010–2014 and © Airbus Defence and Space GmbH 2014–2018, provided under COPERNICUS by the European Union and ESA; all rights reserved.
- **Satellite background:** contains modified Copernicus Sentinel data (2024–2026).
- **Shaking and epicentre:** USGS ShakeMap Atlas, version 4.
- **Boundaries:** National Bureau of Statistics (NBS), Tanzania, 2022 Population and Housing Census.
- **Site images:** Google Earth. Images © 2026 Airbus, CNES/Airbus, Maxar Technologies.
- **Faults:** *Geology and Mineral Map of Tanzania*, 1:2,000,000 (BRGM, University of Dar es Salaam and Geological Survey of Tanzania).
- **Map design:** Wang et al. (2026), [doi:10.1038/s43247-026-03492-1](https://doi.org/10.1038/s43247-026-03492-1).

Data and images from others keep their owners' terms. Check those terms before you reuse them.

## Author

Abbot Antony.
