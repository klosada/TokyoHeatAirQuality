# Heat Islands & Air Quality Across Greater Tokyo

Code behind the [project page](https://katherinelosada.com/projects/tokyo-aq-heat/): satellite heat and air quality data for Greater Tokyo
(Tokyo, Kanagawa, Chiba and Saitama), 2019–2025, processed in Google Earth Engine and analyzed in Python.

## Data

| Measure | Source | Resolution | Time |
|---|---|---|---|
| Land surface temperature | Landsat 8 and 9, Collection 2 Level 2 | 30 m | ~10:30 am, every 8 days (clear skies) |
| NO₂, CO | Sentinel-5P TROPOMI, offline L3 | ~1 km | ~1:30 pm, daily |
| Air temperature | ERA5-Land, hourly and daily | ~11 km | hourly |
| Land cover | Google Dynamic World | 10 m | summer (June–August) |
| Boundaries | FAO GAUL 2015, level 1 (mainland only) | | |

## Structure

```
gee/
  tokyo_heat.js         surface and air temperature, land cover, hex grid, seasonal GeoTIFFs
  tokyo_airquality.js   daily NO2 and CO, seasonal GeoTIFFs
data/                 Earth Engine exports
analysis/
  load_gee.py           loads the exports and drops cloudy days
  stats.py              monthly and yearly summaries, hot days, correlations, hex classes
  export_web.py         writes the data files the project page reads
requirements.txt      Python packages
```

## Earth Engine exports

Column names follow `measure_time_statistic`: `1030` is about 10:30 am Japan time (the Landsat pass), `1330` about 1:30 pm (the Sentinel-5P pass), and `median` is the median across Greater Tokyo that day.

| File | One row per | Columns |
|---|---|---|
| `Tokyo_AQ_daily` | day | `no2_1330_median` (µmol/m²), `co_1330_median` (mmol/m²), `no2_valid_frac`, `co_valid_frac` (share of the area with data) |
| `Tokyo_LST_daily` | Landsat pass date | `lst_1030_median` (°C), `lst_valid_frac`, `landsat_scenes` |
| `Tokyo_airtemp_daily` | day | `t2m_1030_median`, `t2m_1330_median` (°C), `t2m_peak_hottest` (the day's peak at the hottest grid cell) |
| `Tokyo_hex_seasonal` | hex, season and year | `lst_1030`, `t2m_1030`, `no2_1330` |
| `Tokyo_hex_grid` | hex | 3 km-radius hexagons (~23 km²) |
| Seasonal GeoTIFFs | | Seasonal medians for surface temperature, air temperature, NO₂ and CO, plus summer land cover |

The surface temperature GeoTIFF (~200 MB) is too large for GitHub. Re-create it with `gee/tokyo_heat.js`.

## Processing notes

- **Cloudy days:** NO₂ and CO days need data over at least half of Greater Tokyo. Surface temperature days need at least 30% of the land clear, because one Landsat pass only covers part of the area.
- **Air temperature times:** ERA5-Land reports one value per hour, so 10:30 am is the average of the 10:00 and 11:00 values, and 1:30 pm the average of 13:00 and 14:00. This matches the satellite pass times.
- **Seasons:** winter combines December with the next January and February, so winter 2020 is December 2019 to February 2020.
- **Hexagons:** each value is the average of the pixels inside the hexagon. Coastal hexagons with no air temperature use their neighbors' average.
- **Land cover:** built-up = Dynamic World class 6. Green = trees, grass, flooded vegetation, crops and shrub (classes 1–5).
- **Hot days:** days the hottest grid cell reached 30 °C or 35 °C (the Japan Meteorological Agency's "midsummer day" and "extremely hot day").
- **Heat × NO₂ map:** surface temperature and NO₂ are each split into low, medium and high thirds per season, using all years together.
