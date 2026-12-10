"""Load the Earth Engine exports in data/gee/ and drop cloudy days.

Column names stay as exported, e.g. no2_1330_median = NO2 at ~1:30 pm, median across Greater Tokyo.
Run `python -m analysis.load_gee` for a quick data check.
"""
from pathlib import Path

import geopandas as gpd
import numpy as np
import pandas as pd
import rasterio
from rasterio.features import rasterize

ROOT = Path(__file__).resolve().parents[1]
GEE_DIR = ROOT / "data" / "gee"
TAG = "2019_2025_GREATER_TOKYO"
AOI = "GREATER_TOKYO"

GRID_CRS = "EPSG:6677"             # metric CRS the hex grid was built in
HEX_SPACING_M = 3000 * np.sqrt(3)  # center-to-center distance of neighboring hexes

SEASONS = ["DJF", "MAM", "JJA", "SON"]
YEARS = list(range(2019, 2026))

# Dynamic World classes; 255 = outside the study area.
LC_NODATA = 255
BUILT_CLASS = 6
TREE_CLASS = 1
GREEN_CLASSES = [1, 2, 3, 4, 5]   # trees, grass, flooded vegetation, crops, shrub

# Share of the area that needs data to keep a day.
MIN_AQ_VALID_FRAC = 0.5    # NO2 / CO: at least half the area cloud-free
MIN_LST_VALID_FRAC = 0.3   # one Landsat pass only covers part of the area

RASTERS = {
    "lst": f"Tokyo_LST_seasonal_{TAG}.tif",
    "airtemp": f"Tokyo_airtemp_seasonal_{TAG}.tif",
    "no2": f"Tokyo_AQ_NO2_seasonal_{TAG}.tif",
    "co": f"Tokyo_AQ_CO_seasonal_{TAG}.tif",
    "landcover": f"Tokyo_landcover_summer_{TAG}.tif",
}


def _daily_csv(name):
    df = pd.read_csv(GEE_DIR / name, parse_dates=["date"])
    df["season"] = pd.Categorical(df["season"], SEASONS, ordered=True)
    return df


def load_aq_daily(min_valid_frac=MIN_AQ_VALID_FRAC):
    """One row per day: NO2 and CO at ~1:30 pm, median across the AOI.

    A pollutant's value is set to NaN on days when less than min_valid_frac of the area
    had data (None keeps every day).
    """
    df = _daily_csv(f"Tokyo_AQ_daily_{TAG}.csv")
    if min_valid_frac is not None:
        for p in ["no2", "co"]:
            df.loc[df[f"{p}_valid_frac"] < min_valid_frac, f"{p}_1330_median"] = np.nan
    return df


def load_lst_daily(min_valid_frac=MIN_LST_VALID_FRAC):
    """One row per Landsat pass date: LST at ~10:30 am, median across the clear land pixels."""
    df = _daily_csv(f"Tokyo_LST_daily_{TAG}.csv")
    if min_valid_frac is not None:
        df = df[df["lst_valid_frac"] >= min_valid_frac]
    return df.reset_index(drop=True)


def load_airtemp_daily():
    """One row per day: air temperature at ~10:30 am and ~1:30 pm, and the day's peak at the hottest grid cell."""
    return _daily_csv(f"Tokyo_airtemp_daily_{TAG}.csv")


def load_hex_grid():
    """Hex polygons (lon/lat) with hex_id."""
    gdf = gpd.read_file(GEE_DIR / f"Tokyo_hex_grid_{AOI}.geojson")
    gdf["hex_id"] = gdf["hex_id"].astype(int)
    return gdf.set_crs("EPSG:4326", allow_override=True)


def _hex_zones(grid, src):
    """hex_id of each pixel by its center (-1 outside the grid)."""
    return rasterize(zip(grid.geometry, grid["hex_id"]), out_shape=src.shape,
                     transform=src.transform, fill=-1, dtype="int32")


def hex_raster_means(key, prefix, column):
    """Average of a seasonal GeoTIFF's pixels in each hex, for every year and season.

    Matches Earth Engine's own NO2 hex values (r = 0.9995).
    """
    grid = load_hex_grid()
    rows = []
    with rasterio.open(GEE_DIR / RASTERS[key]) as src:
        names = list(src.descriptions)
        zones = _hex_zones(grid, src)
        for period in [str(y) for y in YEARS] + ["all"]:
            for season in SEASONS:
                v = src.read(names.index(f"{prefix}_{period}_{season}") + 1).astype(float)
                ok = (zones >= 0) & np.isfinite(v)
                means = pd.Series(v[ok]).groupby(zones[ok]).mean()
                rows.append(pd.DataFrame({"hex_id": means.index, "period": period,
                                          "season": season, column: means.to_numpy()}))
    return pd.concat(rows, ignore_index=True)


def hex_landcover_shares():
    """% built-up, green (all vegetation) and trees per hex for each summer (LC_<year>, LC_all)."""
    grid = load_hex_grid()
    rows = []
    with rasterio.open(GEE_DIR / RASTERS["landcover"]) as src:
        zones = _hex_zones(grid, src)
        for i, name in enumerate(src.descriptions):
            lc = src.read(i + 1)
            ok = (zones >= 0) & (lc != LC_NODATA)
            v = lc[ok]
            shares = pd.DataFrame({"built": v == BUILT_CLASS, "green": np.isin(v, GREEN_CLASSES),
                                   "trees": v == TREE_CLASS})
            pct = shares.groupby(zones[ok]).mean() * 100
            rows.append(pct.rename_axis("hex_id").reset_index().assign(period=name.split("_")[1]))
    return pd.concat(rows, ignore_index=True)


def hex_neighbors(grid):
    """{hex_id: [ids of the up-to-6 touching hexes]} from center distances."""
    centers = grid.to_crs(GRID_CRS).set_index("hex_id").centroid
    ids = centers.index.to_numpy()
    x, y = centers.x.to_numpy(), centers.y.to_numpy()
    d = np.hypot(x[:, None] - x[None, :], y[:, None] - y[None, :])
    near = (d > 0) & (d <= HEX_SPACING_M * 1.1)
    return {ids[i]: ids[near[i]].tolist() for i in range(len(ids))}


def _fill_from_neighbors(df, grid, col, passes=3):
    """Fill missing values with the average of neighboring hexes.

    ERA5-Land has no data over the sea, so some coastal hexes have no air temperature.
    """
    nbrs = hex_neighbors(grid)
    out = []
    for _, g in df.groupby(["period", "season"], observed=True):
        s = g.set_index("hex_id")[col]
        for _ in range(passes):
            missing = s.index[s.isna()]
            if missing.empty:
                break
            s.loc[missing] = [s.reindex(nbrs.get(h, [])).mean() for h in missing]
        out.append(g.assign(**{col: s.loc[g["hex_id"]].to_numpy()}))
    return pd.concat(out).sort_index()


def load_hex_seasonal(fill_t2m=True):
    """One row per hex, season and year ('2019'..'2025' or 'all').

    Adds CO and land cover (% built-up, green and trees) from the GeoTIFFs.
    t2m_filled marks air temperatures estimated from neighboring hexes.
    """
    df = pd.read_csv(GEE_DIR / f"Tokyo_hex_seasonal_{TAG}.csv", dtype={"period": str})
    df["hex_id"] = df["hex_id"].astype(int)
    df = df.merge(hex_raster_means("co", "CO", "co_1330"), on=["hex_id", "period", "season"], how="left")
    df = df.merge(hex_landcover_shares(), on=["hex_id", "period"], how="left")
    df["season"] = pd.Categorical(df["season"], SEASONS, ordered=True)
    df["t2m_filled"] = df["t2m_1030"].isna()
    if fill_t2m:
        df = _fill_from_neighbors(df, load_hex_grid(), "t2m_1030")
    return df.reset_index(drop=True)


def qc_report():
    """Print a quick check of every export."""
    aq_all, aq = load_aq_daily(min_valid_frac=None), load_aq_daily()
    for p in ["no2", "co"]:
        col = f"{p}_1330_median"
        print(f"AQ daily {p.upper()}: {aq_all[col].notna().sum()} days with data, "
              f"{aq[col].notna().sum()} with at least {MIN_AQ_VALID_FRAC:.0%} of the area")

    lst_all, lst = load_lst_daily(min_valid_frac=None), load_lst_daily()
    print(f"LST daily: {len(lst_all)} pass dates, {len(lst)} with at least {MIN_LST_VALID_FRAC:.0%} of the land clear")

    t = load_airtemp_daily()
    print(f"Air temp daily: {len(t)} days, {t.isna().any(axis=1).sum()} with missing values")

    hexes = load_hex_seasonal()
    print(f"Hex seasonal: {len(hexes)} rows, air temp filled from neighbors in "
          f"{hexes['t2m_filled'].sum()} rows, still missing {hexes['t2m_1030'].isna().sum()}")

    for key, name in RASTERS.items():
        if not (GEE_DIR / name).exists():   # the LST GeoTIFF is too large for the repository
            print(f"{key}: {name} not found, skipped")
            continue
        with rasterio.open(GEE_DIR / name) as src:
            first = src.read(1)
            empty = (first == LC_NODATA).mean() if key == "landcover" else np.isnan(first).mean()
            print(f"{key}: {src.count} bands, {src.width}x{src.height}, "
                  f"{empty:.0%} no-data in {src.descriptions[0]}")


if __name__ == "__main__":
    qc_report()
