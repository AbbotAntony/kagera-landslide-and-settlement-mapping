"""
Kagera landslide-prone slopes, the ground below them, and the settlement on both.

How to use: first run kagera_slope_earth_engine.js in Google Earth Engine and put
kagera_elevation.tif and kagera_slope.tif beside this file. Then run this file.

Install once:
    pip install numpy pandas rasterio geopandas pyproj scipy

Reads:
    kagera_elevation.tif, kagera_slope.tif   30 m, from Google Earth Engine
    kagera_councils.gpkg                     council boundaries
    wsf_kagera/kagera_wsf_index.tif          from kagera_settlement_growth.py

Writes to slope_results/ (files with the same name are replaced):
    kagera_slope_zones.tif                       1 = prone slope, 2 = below one
    kagera_settlement_near_prone_slopes.csv      hectares by council and period

Prone slope: 25 degrees or steeper, in patches of at least 1 ha.
Below a prone slope: ground reached by going downhill from it for up to 500 m,
while the straight line back up to the slope is steeper than 20 degrees.
"""
import heapq
import math
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from pyproj import Transformer
from rasterio.features import rasterize
from scipy import ndimage

# ---------------- SETTINGS ----------------
HERE = Path(__file__).resolve().parent
OUT = HERE / "slope_results"
STEEP = 25          # degrees: this steep or more is landslide-prone
MIN_PATCH = 12      # pixels: 12 x 900 m2 is just over 1 ha
REACH_ANGLE = 20    # degrees: a smaller angle reaches farther downhill
MAX_REACH = 500     # metres
LAST_EARLY = 6      # settlement index 6 = January 2019
PRONE, BELOW = 1, 2
# ------------------------------------------


def pixel_area_km2(lat, res):
    """Area of one pixel at each latitude (WGS84 ellipsoid)."""
    a, e2 = 6378.137, 0.00669437999014
    p = np.radians(lat)
    w = 1 - e2 * np.sin(p) ** 2
    d = np.radians(res)
    return (a * (1 - e2) / w ** 1.5 * d) * (a / np.sqrt(w) * np.cos(p) * d)


def read_grids():
    """Elevation and slope on the same 30 m grid."""
    for name in ("kagera_elevation.tif", "kagera_slope.tif"):
        if not (HERE / name).exists():
            raise SystemExit(f"{name} is missing. Run kagera_slope_earth_engine.js in "
                             "Google Earth Engine and put its two files here.")
    with rasterio.open(HERE / "kagera_elevation.tif") as a, \
         rasterio.open(HERE / "kagera_slope.tif") as b:
        if a.shape != b.shape or a.transform != b.transform:
            raise SystemExit("The elevation and slope files are not on the same grid.")
        height, slope = a.read(1), b.read(1)
        empty = (height == a.nodata) | (slope == b.nodata)
        return height, slope, empty, a.transform, a.crs


def find_prone(slope, empty):
    """Steep pixels that belong to a patch of at least MIN_PATCH pixels."""
    steep = (slope >= STEEP) & ~empty
    patch, _ = ndimage.label(steep, np.ones((3, 3)))   # corners count as touching
    keep = np.bincount(patch.ravel()) >= MIN_PATCH
    keep[0] = False
    return keep[patch]


def find_below(prone, height, empty, cell):
    """Ground below the prone slopes, followed downhill one pixel at a time.

    A line starts at the ground on each prone pixel and drops at REACH_ANGLE.
    It moves on to a lower neighbour while it is still above the ground there
    and has gone no farther than MAX_REACH. Pixels are taken from the highest
    to the lowest, so each one is finished before the ground below it.
    """
    rows, cols = height.shape
    ground = memoryview(np.where(empty, np.inf, height).astype("float64").ravel())
    start = np.flatnonzero(prone)
    line = dict(zip(start.tolist(), height.ravel()[start].tolist()))
    gone = dict.fromkeys(line, 0.0)
    queue = [(-h, i) for i, h in line.items()]
    heapq.heapify(queue)
    drop = math.tan(math.radians(REACH_ANGLE))
    steps = [(a, b, cell * math.hypot(a, b))
             for a in (-1, 0, 1) for b in (-1, 0, 1) if a or b]
    while queue:
        minus_h, i = heapq.heappop(queue)
        here, r, c = -minus_h, i // cols, i % cols
        top, far = line[i], gone[i]
        for a, b, d in steps:
            if not (0 <= r + a < rows and 0 <= c + b < cols):
                continue
            j = i + a * cols + b
            h = ground[j]
            if h >= here or far + d > MAX_REACH:
                continue
            new = top - drop * d
            if new <= h:
                continue
            if j not in line:
                heapq.heappush(queue, (-h, j))
            elif new <= line[j]:
                continue
            line[j], gone[j] = new, far + d
    reached = np.zeros(height.size, bool)
    reached[np.fromiter(line, "int64", len(line))] = True
    return reached.reshape(height.shape) & ~prone


def settlement_table(zones, council, names, transform, crs):
    """Hectares of settlement in each zone, by council and period."""
    with rasterio.open(HERE / "wsf_kagera/kagera_wsf_index.tif") as src:
        index, t = src.read(1), src.transform
    rows, cols = np.nonzero(index)
    lon, lat = t.c + (cols + 0.5) * t.a, t.f + (rows + 0.5) * t.e
    x, y = Transformer.from_crs("EPSG:4326", crs, always_xy=True).transform(lon, lat)
    r = ((transform.f - y) // -transform.e).astype(int)
    c = ((x - transform.c) // transform.a).astype(int)
    value = index[rows, cols]
    periods = ["built_by_jul2016_ha", "jul2016_jan2019_ha", "jan2019_jul2026_ha"]
    data = pd.DataFrame({
        "council": council[r, c],
        "zone": zones[r, c],
        "period": np.select([value == 1, value <= LAST_EARLY], periods[:2], periods[2]),
        "ha": 100 * pixel_area_km2(lat, t.a),
    })
    data = data[(data["council"] > 0) & (data["zone"] > 0)]
    data["council"] = data["council"].map(dict(enumerate(names, 1)))
    data["zone"] = data["zone"].map({PRONE: "on prone slope", BELOW: "below prone slope"})
    table = data.pivot_table(index=["council", "zone"], columns="period", values="ha",
                             aggfunc="sum", fill_value=0).reindex(columns=periods,
                                                                  fill_value=0)
    table["total_ha"] = table.sum(axis=1)
    return table


def main():
    OUT.mkdir(exist_ok=True)
    print("Reading elevation and slope ...")
    height, slope, empty, transform, crs = read_grids()
    councils = gpd.read_file(HERE / "kagera_councils.gpkg").to_crs(crs)
    council = rasterize(((g, i + 1) for i, g in enumerate(councils.geometry)),
                        height.shape, transform=transform, dtype="uint8")

    print("Finding the prone slopes ...")
    prone = find_prone(slope, empty)
    print("Following the ground downhill (about a minute) ...")
    below = find_below(prone, height, empty, transform.a)
    zones = np.where(prone, PRONE, np.where(below, BELOW, 0)).astype("uint8")
    table = settlement_table(zones, council, councils["council"].tolist(), transform, crs)
    zones[council == 0] = 0     # the map stops at the region boundary

    with rasterio.open(OUT / "kagera_slope_zones.tif", "w", driver="GTiff",
                       width=zones.shape[1], height=zones.shape[0], count=1,
                       dtype="uint8", crs=crs, transform=transform, nodata=0,
                       compress="deflate", tiled=True) as f:
        f.write(zones, 1)
        f.write_colormap(1, {PRONE: (200, 30, 30, 255), BELOW: (77, 189, 51, 255)})
    table.round(2).to_csv(OUT / "kagera_settlement_near_prone_slopes.csv")

    cell_km2 = transform.a ** 2 / 1e6
    print(f"  Prone slopes: {(zones == PRONE).sum() * cell_km2:.1f} km2")
    print(f"  Ground below them: {(zones == BELOW).sum() * cell_km2:.1f} km2")
    for zone, ha in table.groupby("zone")["total_ha"].sum().items():
        print(f"  Settlement {zone}: {ha:.1f} ha")
    print("Done. Files are in", OUT)


if __name__ == "__main__":
    main()
