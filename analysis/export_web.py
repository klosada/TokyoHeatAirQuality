"""Write the data files the project page reads (web/data/): the hex grid, the map values and the chart data.

Run `python -m analysis.export_web`.
"""
import json

import numpy as np
import pandas as pd
from shapely.geometry import mapping

from analysis import stats as S
from analysis import load_gee as L

WEB_DATA = L.ROOT / "web" / "data"
# Map layer -> (hex column, decimals).
HEX_LAYERS = {"lst": ("lst_1030", 1), "t2m": ("t2m_1030", 1), "no2": ("no2_1330", 1),
              "co": ("co_1330", 2), "built": ("built", 0), "green": ("green", 0)}


def _clean(x):
    """JSON-safe: numpy scalars to Python, NaN to None."""
    if isinstance(x, dict):
        return {str(k): _clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_clean(v) for v in x]
    if isinstance(x, (np.floating, float)):
        return None if np.isnan(x) else float(x)
    if isinstance(x, np.integer):
        return int(x)
    if isinstance(x, np.bool_):
        return bool(x)
    return x


def _round(values, decimals):
    return [None if pd.isna(v) else round(float(v), decimals) for v in values]


def _write(name, obj):
    path = WEB_DATA / name
    path.write_text(json.dumps(_clean(obj), separators=(",", ":")))
    print(f"{path.relative_to(L.ROOT)}: {path.stat().st_size / 1024:.0f} KB")


def export_hexes():
    grid = L.load_hex_grid().sort_values("hex_id").reset_index(drop=True)
    order = grid["hex_id"].tolist()

    features = []
    for i, row in grid.iterrows():
        geom = mapping(row.geometry)
        geom["coordinates"] = [[[round(x, 5), round(y, 5)] for x, y in ring]
                               for ring in geom["coordinates"]]
        features.append({"type": "Feature", "id": i,
                         "properties": {"i": i, "hex_id": int(row["hex_id"])},
                         "geometry": geom})
    _write("hex_grid.geojson", {"type": "FeatureCollection", "features": features})

    hexes = S.add_bivariate_classes(L.load_hex_seasonal())
    layers = {}
    for (period, season), g in hexes.groupby(["period", "season"], observed=True):
        g = g.set_index("hex_id").reindex(order)
        layer = {key: _round(g[col], d) for key, (col, d) in HEX_LAYERS.items()}
        layer["bi"] = [None if pd.isna(b) else int(b) for b in g["biclass"]]
        layer["t2m_filled"] = [bool(f) if not pd.isna(f) else None for f in g["t2m_filled"]]
        layers[f"{period}|{season}"] = layer

    # One color scale per season (2nd-98th percentile), shared by every year.
    yearly = hexes[hexes["period"] != "all"]
    domains = {s: {key: yearly.loc[yearly["season"] == s, col].quantile([0.02, 0.98]).round(1).tolist()
                   for key, (col, _) in HEX_LAYERS.items() if key in ("lst", "t2m", "no2", "co")}
               for s in L.SEASONS}
    breaks = {s: {"lst": b["lst_1030"], "no2": b["no2_1330"]} for s, b in S.tercile_breaks(hexes).items()}
    hotspot_years = {s: S.hotspot_years(s).reindex(order).fillna(0).astype(int).tolist() for s in L.SEASONS}
    _write("hex_values.json", {
        "periods": ["all"] + [str(y) for y in L.YEARS],
        "seasons": L.SEASONS,
        "layers": layers,
        "breaks": breaks,
        "domains": domains,
        "hotspot_years": hotspot_years,
    })


def export_charts():
    cycle = S.seasonal_cycle()
    ann = S.annual()
    d = S.daily_no2_temp()
    summer = S.hexes_for("JJA")

    _write("charts.json", {
        "months": list(range(1, 13)),
        "cycle": {c: _round(cycle[c], 2) for c in cycle.columns},
        "annual": {"year": ann.index.tolist(), **{c: _round(ann[c], 2) for c in ann.columns}},
        "daily": {"date": d["date"].dt.strftime("%Y-%m-%d").tolist(),
                  "season": d["season"].astype(str).tolist(),
                  S.T2M_1330: _round(d[S.T2M_1330], 1),
                  S.NO2: _round(d[S.NO2], 1)},
        "hex_scatter_summer": {"built": _round(summer["built"], 1),
                               "green": _round(summer["green"], 1),
                               "lst_1030": _round(summer["lst_1030"], 2),
                               "no2_1330": _round(summer["no2_1330"], 1)},
        "stats": S.summary(),
    })


if __name__ == "__main__":
    WEB_DATA.mkdir(parents=True, exist_ok=True)
    export_hexes()
    export_charts()
