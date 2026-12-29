# The Disappearing Darkness
Artificial nighttime light in Pakistan's national parks, 2012–2024 (VIIRS DNB monthly composites).

## Files
- park_nightlight_zones.js: Google Earth Engine script. Builds inside, 0–5 km and 5–10 km zones for each national park and exports mean radiance per zone and year as CSV.
- park_trend_stats.py: Python script. Applies the 2017 calibration offset (-0.15 nW/cm²/sr), then runs Mann-Kendall, Sen's slope, FDR correction and Wilcoxon tests, and saves tables and charts.

## Run order
1. Run the Earth Engine script for each park and download the CSVs from Google Drive.
2. Run park_trend_stats.py on the folder of CSVs.

Data: NOAA/VIIRS/DNB/MONTHLY_V1/VCMCFG and WCMC/WDPA/current/polygons (Google Earth Engine).
