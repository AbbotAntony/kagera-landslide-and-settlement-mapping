"""
Kagera settlement growth, July 2016 to July 2026, with no hand digitising.

Source: World Settlement Footprint (WSF) Tracker, DLR and MindEarth, CC BY 4.0
        https://doi.org/10.5281/zenodo.20424537

Needs Python 3.11 or newer. Install once:
    pip install zarr obstore rasterio geopandas requests

Outputs (folder set by OUT_DIR):
    kagera_wsf_index.tif     original value of each 10 m pixel (0 to 21 or more)
    kagera_wsf_periods.tif   1 = built before the earthquake (by July 2016)
                             2 = first built July 2016 to January 2019
                             3 = first built after January 2019
    kagera_wsf_area.csv      new settlement area (km2) in every six-month step
"""
import csv
import math
import os

import numpy as np
import rasterio
import requests
import zarr
from obstore.store import S3Store
from rasterio.features import geometry_mask
from rasterio.transform import from_origin
from rasterio.windows import Window
from rasterio.windows import transform as window_transform
from zarr.storage import ObjectStore

# ---------------- SETTINGS ----------------
HERE = os.path.dirname(os.path.abspath(__file__))
BOUNDARY = os.path.join(HERE, "kagera_region.gpkg")
                        # Kagera Region, from the 2022 census wards. "" = use BBOX
BBOX = (31.0, -1.75, 32.0, -0.95)   # west, south, east, north: Missenyi and Bukoba
OUT_DIR = os.path.join(HERE, "wsf_kagera")
                        # a "wsf_kagera" folder beside this script
LAST_POST_INDEX = 6     # 6 = January 2019, so all of 2018 counts as "after"
# ------------------------------------------

STAC = ("https://raw.githubusercontent.com/mindearth/opendata/main/"
        "collections/wsf/collection.json")
BLOCK = 2048


def index_to_date(i):
    """1 = July 2016, 2 = January 2017, 3 = July 2017, and so on."""
    months = 6 + (i - 1) * 6
    return f"{2016 + months // 12}-{months % 12 + 1:02d}"


def pixel_area_km2(lat, res):
    """Area of one pixel at each latitude (WGS84 ellipsoid)."""
    a, e2 = 6378.137, 0.00669437999014
    p = np.radians(lat)
    w = 1 - e2 * np.sin(p) ** 2
    d = np.radians(res)
    return (a * (1 - e2) / w ** 1.5 * d) * (a / np.sqrt(w) * np.cos(p) * d)


def open_store(address):
    """Open the public dataset; no account or password is needed."""
    bucket, prefix = address.removeprefix("s3://").split("/", 1)
    return ObjectStore(S3Store(bucket, prefix=prefix, region="us-west-2",
                               skip_signature=True), read_only=True)


def main(store=None):
    os.makedirs(OUT_DIR, exist_ok=True)
    # only the newest release is kept online, so look up its name and grid
    reply = requests.get(STAC, timeout=60)
    reply.raise_for_status()
    asset = reply.json()["assets"]["zarr"]
    address = asset["alternate"]["s3"]["href"]
    res, _, left, _, _, top = asset["proj:transform"]
    print("Reading", address)

    data = zarr.open_array(store or open_store(address), path="0/wsf_tracker", mode="r")
    if list(data.shape) != list(asset["proj:shape"]):
        raise SystemExit(f"Grid has changed: {data.shape}. Check the dataset page.")

    shapes, bbox = None, BBOX
    if BOUNDARY:
        import geopandas as gpd
        region = gpd.read_file(BOUNDARY).to_crs(4326)
        shapes, bbox = list(region.geometry), tuple(region.total_bounds)

    west, south, east, north = bbox
    c0, c1 = math.floor((west - left) / res), math.ceil((east - left) / res)
    r0, r1 = math.floor((top - north) / res), math.ceil((top - south) / res)
    width, height = c1 - c0, r1 - r0
    transform = from_origin(left + c0 * res, top - r0 * res, res, res)
    print(f"Clip: {width} x {height} pixels")

    profile = dict(driver="GTiff", width=width, height=height, count=1,
                   dtype="uint8", crs="EPSG:4326", transform=transform, nodata=0,
                   compress="deflate", tiled=True, blockxsize=256, blockysize=256)
    area = np.zeros(256)

    with rasterio.open(f"{OUT_DIR}/kagera_wsf_index.tif", "w", **profile) as raw, \
         rasterio.open(f"{OUT_DIR}/kagera_wsf_periods.tif", "w", **profile) as per:
        per.write_colormap(1, {1: (255, 230, 0, 255), 2: (230, 30, 30, 255),
                               3: (60, 120, 220, 255)})
        for r in range(0, height, BLOCK):
            h = min(BLOCK, height - r)
            lat = top - (r0 + r + np.arange(h) + 0.5) * res
            row_area = pixel_area_km2(lat, res)
            for c in range(0, width, BLOCK):
                w = min(BLOCK, width - c)
                block = np.asarray(data[r0 + r:r0 + r + h, c0 + c:c0 + c + w])
                win = Window(c, r, w, h)
                if shapes:
                    outside = geometry_mask(shapes, (h, w),
                                            window_transform(win, transform))
                    block = np.where(outside, 0, block).astype("uint8")
                raw.write(block, 1, window=win)
                periods = np.zeros_like(block)
                periods[block == 1] = 1
                periods[(block >= 2) & (block <= LAST_POST_INDEX)] = 2
                periods[block > LAST_POST_INDEX] = 3
                per.write(periods, 1, window=win)
                area += np.bincount(block.ravel(), minlength=256,
                                    weights=np.repeat(row_area, w))
            print(f"  {min(r + BLOCK, height)} of {height} rows done")

    last = int(np.max(np.nonzero(area[1:])[0]) + 1) if area[1:].any() else 0
    if last == 0:
        raise SystemExit("No settlement pixels found: check BOUNDARY or BBOX.")
    total = 0.0
    with open(f"{OUT_DIR}/kagera_wsf_area.csv", "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(["index", "built_up_by", "new_area_km2", "total_area_km2"])
        for i in range(1, last + 1):
            total += area[i]
            out.writerow([i, index_to_date(i), round(area[i], 4), round(total, 4)])

    k = LAST_POST_INDEX
    print("\nSettlement area (km2)")
    print(f"  Built by {index_to_date(1)} (before earthquake): {area[1]:.2f}")
    print(f"  First built {index_to_date(1)} to {index_to_date(k)}: {area[2:k+1].sum():.2f}")
    print(f"  First built {index_to_date(k)} to {index_to_date(last)}: {area[k+1:].sum():.2f}")
    print("Files saved in", os.path.abspath(OUT_DIR))


if __name__ == "__main__":
    main()
