"""Statistics behind the project page.

Each day has one reading per measure, taken at the satellite pass time as the median across
Greater Tokyo: NO2 and CO at ~1:30 pm, surface and air temperature at ~10:30 am.
Run `python -m analysis.stats` to print the main results.
"""
import numpy as np
import pandas as pd
from scipy.stats import pearsonr

from analysis import load_gee as L

STUDY_YEARS = (2019, 2025)   # Dec 2018 is only used for the first winter on the map
HOT_DAY_C = 30               # JMA "midsummer day" (manatsubi): daily maximum >= 30 C
EXTREME_DAY_C = 35           # JMA "extremely hot day" (moshobi): daily maximum >= 35 C

NO2 = "no2_1330_median"
CO = "co_1330_median"
LST = "lst_1030_median"
T2M_1030 = "t2m_1030_median"
T2M_1330 = "t2m_1330_median"
T2M_PEAK = "t2m_peak_hottest"


def _study_years(df):
    return df[df["date"].dt.year.between(*STUDY_YEARS)].assign(
        year=lambda d: d["date"].dt.year, month=lambda d: d["date"].dt.month)


def daily():
    """One row per day: NO2 and CO (cloud-filtered) and air temperature."""
    aq = L.load_aq_daily()[["date", NO2, CO]]
    t = L.load_airtemp_daily()[["date", "season", T2M_1030, T2M_1330, T2M_PEAK]]
    return _study_years(t.merge(aq, on="date", how="left"))


def lst_daily():
    """One row per clear Landsat day."""
    return _study_years(L.load_lst_daily())


def _box(s, name):
    """Median, quartiles, min and max as columns name, name_q1, name_q3, name_min, name_max."""
    return pd.DataFrame({name: s.median(), f"{name}_q1": s.quantile(0.25), f"{name}_q3": s.quantile(0.75),
                         f"{name}_min": s.min(), f"{name}_max": s.max()})


def seasonal_cycle():
    """Daily readings grouped by month, 2019-2025."""
    d = daily().groupby("month")
    return pd.concat([_box(d[NO2], NO2), _box(d[CO], CO), _box(d[T2M_1030], T2M_1030),
                      _box(lst_daily().groupby("month")[LST], LST)], axis=1)


def annual():
    """Daily readings grouped by year: NO2, CO, summer temperatures and hot days."""
    d = daily()
    by_year = d.groupby("year")
    summer = d[d["month"].isin([6, 7, 8])].groupby("year")
    lst = lst_daily()
    lst_summer = lst[lst["month"].isin([6, 7, 8])].groupby("year")[LST]
    out = pd.concat([_box(by_year[NO2], NO2), _box(by_year[CO], CO),
                     _box(summer[T2M_1030], f"{T2M_1030}_summer"),
                     _box(lst_summer, f"{LST}_summer")], axis=1)
    out[f"{LST}_summer_days"] = lst_summer.size()
    # Daily peak at the hottest grid cell, i.e. the hottest place in Greater Tokyo that day.
    out["hot_days"] = (d[T2M_PEAK] >= HOT_DAY_C).groupby(d["year"]).sum()
    out["extreme_days"] = (d[T2M_PEAK] >= EXTREME_DAY_C).groupby(d["year"]).sum()
    return out


def winter_summer_ratio():
    """How much higher NO2 is in winter than summer, and whether the same hexes are worst in both."""
    d = daily()
    hexes = L.load_hex_seasonal()
    allyrs = hexes[hexes["period"] == "all"].pivot(index="hex_id", columns="season", values="no2_1330")
    return {
        "regional": d.loc[d["season"] == "DJF", NO2].median() / d.loc[d["season"] == "JJA", NO2].median(),
        "pattern_r": allyrs["DJF"].corr(allyrs["JJA"]),
    }


def daily_no2_temp():
    """Days with NO2, with the air temperature at the same time (~1:30 pm)."""
    return daily().dropna(subset=[NO2])


def no2_by_temperature(bin_width=3):
    """Median NO2 in 3 C bins of air temperature at ~1:30 pm (bins with at least 10 days)."""
    d = daily_no2_temp()
    lo = np.floor(d[T2M_1330].min() / bin_width) * bin_width
    edges = np.arange(lo, d[T2M_1330].max() + bin_width, bin_width)
    g = d.groupby(pd.cut(d[T2M_1330], edges, right=False), observed=True)[NO2]
    out = pd.DataFrame({"median": g.median(), "days": g.size()})
    out["t_low"] = [b.left for b in out.index]
    out["t_high"] = [b.right for b in out.index]
    return out[out["days"] >= 10].reset_index(drop=True)


def no2_peak_temperatures(within=0.9):
    """Air temperature range of the bins whose median NO2 is within 10% of the highest bin."""
    b = no2_by_temperature()
    top = b[b["median"] >= within * b["median"].max()]
    return {"t_low": top["t_low"].min(), "t_high": top["t_high"].max()}


def no2_temp_correlation():
    """Pearson r of daily NO2 with air temperature at ~1:30 pm, overall and within each season."""
    d = daily_no2_temp()
    out = {"all": pearsonr(d[NO2], d[T2M_1330])}
    for s, g in d.groupby("season", observed=True):
        out[s] = pearsonr(g[NO2], g[T2M_1330])
    return {k: {"r": v.statistic, "p": v.pvalue} for k, v in out.items()}


# ---------- Hex statistics (summer, all years unless noted) ----------

def hexes_for(season="JJA", period="all"):
    h = L.load_hex_seasonal()
    return h[(h["period"] == period) & (h["season"] == season)]


def hex_correlations():
    """Pearson r between hex values in each season (all-years composite)."""
    rows = []
    for s in L.SEASONS:
        g = hexes_for(s)
        rows.append({"season": s,
                     "built_lst": g["built"].corr(g["lst_1030"]),
                     "green_lst": g["green"].corr(g["lst_1030"]),
                     "built_no2": g["built"].corr(g["no2_1330"]),
                     "no2_lst": g["no2_1330"].corr(g["lst_1030"])})
    return pd.DataFrame(rows).set_index("season")


def built_vs_green_lst(season="JJA", share=50):
    """Surface temperature of mostly built-up vs mostly green hexes, and the slope per 10% built-up."""
    g = hexes_for(season).dropna(subset=["built", "lst_1030"])   # one edge hex has no land cover pixel
    slope = np.polyfit(g["built"], g["lst_1030"], 1)[0]
    built, green = g[g["built"] > share], g[g["green"] > share]
    return {"lst_built": built["lst_1030"].mean(), "n_built": len(built),
            "lst_green": green["lst_1030"].mean(), "n_green": len(green),
            "difference": built["lst_1030"].mean() - green["lst_1030"].mean(),
            "lst_per_10pp_built": slope * 10}


def tercile_breaks(hexes):
    """Low / medium / high cut-offs for LST and NO2 per season, from all years together."""
    yearly = hexes[hexes["period"] != "all"]
    return {s: {v: yearly.loc[yearly["season"] == s, v].quantile([1 / 3, 2 / 3]).tolist()
                for v in ["lst_1030", "no2_1330"]}
            for s in L.SEASONS}


def add_bivariate_classes(hexes):
    """Add heat_class, no2_class (0 low, 1 medium, 2 high) and biclass = no2_class + 3 * heat_class."""
    brk = tercile_breaks(hexes)
    out = hexes.copy()
    for v, col in [("lst_1030", "heat_class"), ("no2_1330", "no2_class")]:
        out[col] = [int(np.searchsorted(brk[s][v], x, side="right"))
                    for s, x in zip(out["season"], out[v])]
    out["biclass"] = out["no2_class"] + 3 * out["heat_class"]
    return out


def hotspot_years(season="JJA"):
    """Years (out of 7) each hex was high for both LST and NO2 in this season."""
    hexes = add_bivariate_classes(L.load_hex_seasonal())
    yearly = hexes[(hexes["period"] != "all") & (hexes["season"] == season)]
    return (yearly["biclass"] == 8).groupby(yearly["hex_id"]).sum()


def hotspot_summary(season="JJA"):
    """Hexes high in both LST and NO2 (all years), and how built-up they are."""
    hexes = add_bivariate_classes(L.load_hex_seasonal())
    g = hexes[(hexes["period"] == "all") & (hexes["season"] == season)]
    hot = g["biclass"] == 8
    return {"n_hexes": int(hot.sum()), "n_total": len(g),
            "built_hotspot": g.loc[hot, "built"].mean(), "built_other": g.loc[~hot, "built"].mean(),
            "n_every_year": int((hotspot_years(season) == len(L.YEARS)).sum())}


def morans_i(season="JJA"):
    """Moran's I for hex LST and NO2: how clustered the values are."""
    from esda.moran import Moran
    from libpysal.weights import Queen

    gdf = L.load_hex_grid().merge(hexes_for(season), on="hex_id").to_crs(L.GRID_CRS)
    w = Queen.from_dataframe(gdf, use_index=False, silence_warnings=True)
    w.transform = "r"
    return {v: Moran(gdf[v].to_numpy(), w, permutations=999).I for v in ["lst_1030", "no2_1330"]}


def summary():
    """Numbers used on the project page."""
    return {
        "winter_summer": winter_summer_ratio(),
        "no2_peak_temps": no2_peak_temperatures(),
        "no2_temp": no2_temp_correlation(),
        "hot_day_c": HOT_DAY_C,
        "extreme_day_c": EXTREME_DAY_C,
        "built_green": built_vs_green_lst(),
        "hotspots_summer": hotspot_summary("JJA"),
        "hex_r": hex_correlations().round(3).to_dict(orient="index"),
    }


if __name__ == "__main__":
    pd.set_option("display.width", 160)
    s = summary()
    ws, pk, bt, hs = s["winter_summer"], s["no2_peak_temps"], s["built_green"], s["hotspots_summer"]
    print(f"NO2 winter / summer: {ws['regional']:.2f}x, same hexes most polluted in both r = {ws['pattern_r']:.2f}")
    print(f"NO2 peaks on days of {pk['t_low']:.0f}-{pk['t_high']:.0f} C at ~1:30 pm")
    for k, v in s["no2_temp"].items():
        print(f"Daily NO2 vs air temp ({k}): r = {v['r']:+.2f}, p = {v['p']:.3g}")
    print(f"Summer LST: >50% built {bt['lst_built']:.1f} C (n={bt['n_built']}), "
          f">50% green {bt['lst_green']:.1f} C (n={bt['n_green']}), +{bt['lst_per_10pp_built']:.2f} C per +10 pp built")
    print(f"Summer high heat + high NO2: {hs['n_hexes']}/{hs['n_total']} hexes, "
          f"{hs['built_hotspot']:.0f}% built vs {hs['built_other']:.0f}% elsewhere, {hs['n_every_year']} every summer")
    print("Moran's I (summer):", {k: round(v, 2) for k, v in morans_i("JJA").items()})
    print(hex_correlations().round(2))
    print(annual()[[NO2, CO, f"{T2M_1030}_summer", f"{LST}_summer", "hot_days", "extreme_days"]].round(1))
    print(no2_by_temperature().round(1))
