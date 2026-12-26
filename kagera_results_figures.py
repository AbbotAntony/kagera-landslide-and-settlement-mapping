"""
Kagera results figures: settlement growth and settlement near landslide-prone slopes.

How to use: keep this file in the project folder (beside the wsf_kagera folder) and run it.

Install once:
    pip install numpy pandas matplotlib rasterio geopandas pyproj

Reads:
    wsf_kagera/kagera_wsf_index.tif, wsf_kagera/kagera_wsf_area.csv
    slope_results/kagera_settlement_near_prone_slopes.csv
    kagera_councils.gpkg

Writes to results_figures/:
    fig1_settlement_growth.png          growth over time and by council
    fig2_settlement_near_slopes.png     settlement on and below prone slopes
    growth_by_council.csv               the numbers behind figure 1c

Growth rate = new area / area at the start of the period / years in the period.
Landslide-prone = 25 degrees or steeper, in patches of 1 ha or more.
"""
from pathlib import Path

import geopandas as gpd
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import rasterio
from pyproj import Geod
from rasterio.features import rasterize
from rasterio.windows import Window
from rasterio.windows import transform as window_transform

# ---------------- SETTINGS ----------------
HERE = Path(__file__).resolve().parent
OUT = HERE / "results_figures"
EPICENTRE = (31.6181, -1.0355)   # longitude, latitude (USGS ShakeMap Atlas v4)
LAST_EARLY = 6                   # index 6 = January 2019
YEARS_EARLY, YEARS_LATE = 2.5, 7.5
DPI = 300
RED, BLUE, GREY = "#D7301F", "#2166AC", "#8C8C8C"
EARLY, LATE = "Jul 2016 – Jan 2019", "Jan 2019 – Jul 2026"
# ------------------------------------------


def pixel_area_km2(lat, res):
    """Area of one pixel at each latitude (WGS84 ellipsoid)."""
    a, e2 = 6378.137, 0.00669437999014
    p = np.radians(lat)
    w = 1 - e2 * np.sin(p) ** 2
    d = np.radians(res)
    return (a * (1 - e2) / w ** 1.5 * d) * (a / np.sqrt(w) * np.cos(p) * d)


def read_settlement(councils):
    """One row for each 10 m settlement pixel: date index, area, council, distance."""
    earth = Geod(ellps="WGS84")
    shapes = [(g, i + 1) for i, g in enumerate(councils.to_crs(4326).geometry)]
    parts = []
    with rasterio.open(HERE / "wsf_kagera/kagera_wsf_index.tif") as src:
        for r in range(0, src.height, 2048):
            win = Window(0, r, src.width, min(2048, src.height - r))
            block = src.read(1, window=win)
            rows, cols = np.nonzero(block)
            if rows.size == 0:
                continue
            council = rasterize(shapes, block.shape, dtype="uint8",
                                transform=window_transform(win, src.transform))
            lon = src.transform.c + (cols + 0.5) * src.transform.a
            lat = src.transform.f + (r + rows + 0.5) * src.transform.e
            metres = earth.inv(np.full(lon.size, EPICENTRE[0]),
                               np.full(lon.size, EPICENTRE[1]), lon, lat)[2]
            parts.append(pd.DataFrame({
                "index": block[rows, cols],
                "km2": pixel_area_km2(lat, src.transform.a),
                "council": council[rows, cols],
                "km_away": metres / 1000,
            }))
    return pd.concat(parts, ignore_index=True)


def growth_by_council(pixels, names):
    """Area, yearly growth and median distance to the epicentre, nearest first."""
    period = np.select([pixels["index"] == 1, pixels["index"] <= LAST_EARLY],
                       ["start", "early"], "late")
    t = pixels.groupby([pixels["council"], period])["km2"].sum().unstack(fill_value=0.0)
    t = t.reindex(index=range(1, len(names) + 1),
                  columns=["start", "early", "late"], fill_value=0.0)
    t["early_rate"] = 100 * t["early"] / t["start"] / YEARS_EARLY
    t["late_rate"] = 100 * t["late"] / (t["start"] + t["early"]) / YEARS_LATE
    t["km_away"] = pixels.groupby("council")["km_away"].median()
    t.index = names
    return t.sort_values("km_away")


# ---------------- drawing ----------------
plt.rcParams.update({
    "font.family": "sans-serif", "font.sans-serif": ["Arial", "DejaVu Sans"],
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
    "legend.fontsize": 8, "xtick.labelsize": 8, "ytick.labelsize": 8,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.titlelocation": "left", "axes.axisbelow": True, "legend.frameon": False,
    "figure.constrained_layout.use": True,
})


def letter(ax, text):
    ax.annotate(text, (0, 1), xycoords="axes fraction", xytext=(-14, 5),
                textcoords="offset points", ha="right", va="bottom",
                fontsize=11, fontweight="bold")


def light_grid(ax, axis):
    ax.grid(axis=axis, color="#E3E3E3", lw=0.6)


def save(fig, name):
    fig.savefig(OUT / name, dpi=DPI)
    plt.close(fig)
    print("  saved", name)


def figure_growth(councils):
    t = pd.read_csv(HERE / "wsf_kagera/kagera_wsf_area.csv").dropna(how="all")
    when = pd.to_datetime(t["built_up_by"])
    years = when.dt.year + (when.dt.month - 1) / 12
    fig = plt.figure(figsize=(7.2, 6.4))
    grid = fig.add_gridspec(2, 2, height_ratios=[1, 1.25])
    a, b, c = (fig.add_subplot(grid[0, 0]), fig.add_subplot(grid[0, 1]),
               fig.add_subplot(grid[1, :]))

    a.plot(years, t["total_area_km2"], "-o", color="#333333", ms=3, lw=1.3)
    a.set_ylim(0, t["total_area_km2"].max() * 1.12)
    a.set_ylabel("Settlement area (km²)")
    a.set_title("Total settlement area")
    light_grid(a, "y")

    new = t["index"] > 1
    early = t["index"][new] <= LAST_EARLY
    # each bar covers the six months that end on its date
    b.bar(years[new] - 0.25, t["new_area_km2"][new], width=0.42,
          color=np.where(early, RED, BLUE))
    b.set_ylabel("New area in six months (km²)")
    b.set_title("New settlement")
    b.set_ylim(0, t["new_area_km2"][new].max() * 1.12)
    b.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=RED, label=EARLY),
                      plt.Rectangle((0, 0), 1, 1, color=BLUE, label=LATE)],
             loc="upper right")
    light_grid(b, "y")
    for ax in (a, b):
        ax.axvline(2016.69, color="#6B6B6B", lw=1, ls="--")
        ax.set_xlim(2016.2, 2026.8)
        ax.set_xticks(range(2017, 2027, 3))
    a.text(2016.85, 8, "Earthquake, 10 Sept 2016", fontsize=8, color="#555555")

    y = np.arange(len(councils))[::-1]
    c.hlines(y, councils["late_rate"], councils["early_rate"],
             color="#BBBBBB", lw=1.3, zorder=1)
    c.plot(councils["early_rate"], y, "o", color=RED, ms=6, label=EARLY)
    c.plot(councils["late_rate"], y, "s", color=BLUE, ms=5.5, label=LATE)
    c.set_yticks(y, [f"{n} ({d:.0f} km)" for n, d in councils["km_away"].items()])
    c.set_ylim(-0.6, len(councils) - 0.4)
    c.set_xlim(0, 18)
    c.set_xticks(range(0, 19, 3))
    light_grid(c, "x")
    c.set_xlabel("Settlement growth (% of area at start of period, per year)")
    c.set_ylabel("Council (median km\nto epicentre)")
    c.set_title("Growth by council, nearest to the epicentre first")
    c.legend(loc="center right", bbox_to_anchor=(1, 0.62), frameon=True,
             facecolor="white", edgecolor="none", framealpha=1)
    for ax, s in zip((a, b, c), "abc"):
        letter(ax, s)
    save(fig, "fig1_settlement_growth.png")


def figure_near_slopes():
    t = pd.read_csv(HERE / "slope_results/kagera_settlement_near_prone_slopes.csv")
    t = t.dropna(subset=["council"])
    parts = [("built_by_jul2016_ha", GREY, "Built by Jul 2016", None),
             ("jul2016_jan2019_ha", RED, EARLY, None),
             ("jan2019_jul2026_ha", BLUE, LATE, "////")]
    order = t.groupby("council")["total_ha"].sum().sort_values().index
    fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.5), sharey=True)
    for ax, zone, title in zip(axes, ("below prone slope", "on prone slope"),
                               ("Below a landslide-prone slope",
                                "On a landslide-prone slope")):
        z = t[t["zone"] == zone].set_index("council").reindex(order).fillna(0)
        left = np.zeros(len(z))
        for column, colour, label, hatch in parts:
            ax.barh(z.index, z[column], left=left, color=colour, label=label,
                    hatch=hatch, edgecolor="white", lw=0.5, height=0.7)
            left += z[column].to_numpy()
        ax.set_xlim(0, left.max() * 1.08)
        ax.set_title(title)
        ax.set_xlabel("Settlement area (ha)" if zone.startswith("below")
                      else "Settlement area (ha), smaller scale")
        light_grid(ax, "x")
    letter(axes[0], "a")
    letter(axes[1], "b")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside lower center", ncols=3)
    save(fig, "fig2_settlement_near_slopes.png")


def main():
    OUT.mkdir(exist_ok=True)
    councils = gpd.read_file(HERE / "kagera_councils.gpkg")
    print("Reading the settlement pixels ...")
    pixels = read_settlement(councils)
    print(f"  {len(pixels):,} pixels, {pixels['km2'].sum():.2f} km2")
    table = growth_by_council(pixels, councils["council"].tolist())
    table.rename(columns={
        "start": "built_by_jul2016_km2", "early": "new_jul2016_jan2019_km2",
        "late": "new_jan2019_jul2026_km2",
        "early_rate": "growth_2016_2019_pct_per_year",
        "late_rate": "growth_2019_2026_pct_per_year",
        "km_away": "median_km_to_epicentre",
    }).round(3).to_csv(OUT / "growth_by_council.csv", index_label="council")

    print("Drawing ...")
    figure_growth(table)
    figure_near_slopes()
    print("Done. Files are in", OUT)


if __name__ == "__main__":
    main()
