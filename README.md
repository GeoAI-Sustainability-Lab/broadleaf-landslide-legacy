# Landslide and canopy disturbance history of forest slopes in Taiwan

This data set describes what had happened to forest slopes in Taiwan before 139 typhoons and heavy-rain events of 2009-2025. It
covers 13,487 landslides triggered by these events and random points in the forest of the same affected areas. For every point the
tables give the landslides mapped there before the event, the ground that was still bare, the canopy loss detected in the Landsat
series since 1988, the terrain, the forest type and canopy height, the rainfall of the event, and the position relative to the
landslide geologically sensitive areas. Two further tables describe the shape of the new landslides relative to earlier failed ground
and the recovery of the vegetation index after a failure.

All tables are derived from open government data of Taiwan and from open satellite products. The [sources](#sources-and-licences) are
listed below with their providers and licences. The code rebuilds the site classes from the dated records and recomputes every value in
`results/`.

Author: Yu-Chun Hsu, Department of Forestry, National Chung Hsing University, Taichung, Taiwan
([ORCID 0000-0002-6616-6906](https://orcid.org/0000-0002-6616-6906)). DOI of the data set:
[10.5281/zenodo.24031140](https://doi.org/10.5281/zenodo.24031140).

## Tables

| File in `data/` | Rows | Content |
|---|---|---|
| `events.csv` | 139 | events, their cutoff dates and the number of points in broadleaf forest |
| `points_2018_2025.csv.gz` | 40,559 | points of 39 events, all forest types: 7,454 landslides and 33,105 rows of random points |
| `points_2009_2017.csv.gz` | 76,553 | points of 100 events, broadleaf forest: 6,033 landslides and 70,520 rows of random points |
| `inventory_scars_within_100m.csv.gz` | 18,342 | landslide polygons of the event-based inventories within 100 m of the points of 2018-2025, with their dates |
| `annual_map_bare_ground_within_50m.csv.gz` | 25,465 | bare ground of the annual landslide maps within 50 m of the points of 2018-2025, with the image dates |
| `landtrendr_segments.csv.gz` | 79,231 | segments of the fitted Landsat series of the points of 2018-2025 |
| `nbr_after_failure.csv` | 687 | vegetation index before and after the last failure, points inside an earlier landslide |
| `ndvi_before_event.csv` | 13,409 | Sentinel-2 NDVI on the cutoff dates of nine events |
| `landslide_geometry_2018_2025.csv` | 5,744 | area of the new landslides, overlap with earlier failed ground and direction of the new ground |
| `landslide_geometry_2009_2017.csv` | 6,033 | the same for the events of 2009-2017 |
| `landsat_nbr_four_slopes.csv` | 1,490 | Landsat NBR of four landslides, one row per scene |
| `statutory_zones.csv` | 18 | landslide geologically sensitive areas and the dates of their announcement |
| `canopy_loss_threshold.csv`, `canopy_loss_recall_by_slope.csv` | 9, 5 | calibration of the threshold for canopy loss |

`data/data_dictionary.csv` describes every column, and `data/files.csv` gives the size and the SHA-256 checksum of every table.
Coordinates are in TWD97 / TM2 zone 121 (EPSG:3826).

`results/estimates.csv` holds the shares, odds ratios and other estimates that the code derives from the tables, with 95% intervals,
`results/auc_by_event.csv` the area under the curve of the predictions in every event, and `results/landslides_by_ranked_area.csv` the
share of the landslides in the part of the forest with the highest predicted susceptibility.

## Site classes

Every point belongs to one of four classes. Only records up to the cutoff date of the event count, which is the earliest date of the
image before the event among all landslide polygons of that event. A point that meets several criteria belongs to the first one in the
table.

| `site_class` | Name | Criterion before the event |
|---|---|---|
| 2 | bare scar | inside or within 50 m of bare ground in the annual landslide map of the cutoff year or the year before |
| 1 | revegetated scar | inside or within 50 m of a landslide polygon of the event-based inventories, not mapped as bare |
| 3 | canopy disturbance | fall of the Landsat NBR of 0.10 or more within three years |
| 0 | no recorded disturbance | none of these records |

Classes 1 to 3 together are called legacy sites. The annual maps start in 2017. For comparisons between the two periods, the columns
`scar_50m` (scar of the inventory, bare or not) and `canopy_loss` are available in both point tables.

## How the tables were made

- **Landslides.** Centroids of the polygons of the event-based landslide inventories in forest. Landslides of 2018-2025 are those of the
  point table of Hsu (2026).
- **Random points.** Uniform random points in forest. A point belongs to an event when it lies in the affected area, the 5 km grid cells
  that meet the bounding box of a landslide polygon of the event, so one point can belong to several events. The share of a class among
  the random points of an event therefore estimates its share of the forest area. The points of 2018-2025 are those of Hsu (2026). For
  2009-2017, 80,000 points were drawn, and points inside a landslide of the same event were left out.
- **Earlier landslides and bare ground.** Polygons of the event-based inventories (2004-2025) and of the annual landslide maps
  (2017-2024) near the points, kept with the dates of their images.
- **Canopy loss.** LandTrendr (Kennedy et al., 2010) on the yearly median NBR of April to October, Landsat Collection 2 Level 2, from 1988 to
  the year before the cutoff year (`code/landtrendr_earth_engine.py`). The threshold of 0.10 was calibrated with points inside earlier
  landslides and points without records.
- **Terrain.** Slope, aspect and curvature of the 20 m digital elevation model.
- **Rainfall.** Total and largest 24 h rainfall of GPM IMERG during the event, from one day before to one day after it.
- **Canopy height.** Value of the global canopy height maps at the point, with the date of the image.
- **Sensitive areas.** Overlay with the landslide geologically sensitive areas in the layer of 2026.
- **Shape of the landslides.** Overlap of every new landslide polygon with earlier failed ground (polygons of the inventories and, for
  2018-2025, bare ground of the annual maps, dated up to the cutoff date), and the direction from the overlapping to the new part relative to
  the slope.

## Notes on use

- A random point appears once for every event it belongs to. Intervals should respect this. The code draws whole events with replacement.
- Canopy loss is a spectral change. Its cause was not interpreted.
- The sensitive areas are those of 2026, also for earlier events. `statutory_zones.csv` gives the dates of announcement.
- Landslides before 2004 are not in the inventories. The inventories are mapped with a standard minimum area of 0.1 ha. Smaller landslides
  occur in some years, mostly 2023 and 2025, and the smallest landslide of 2009-2011 has 0.36 ha.
- The forest types were mapped from aerial photographs of 2010-2014 and are also used for the events before that time.

## Code

```
pip install -r requirements.txt
python code/run_all.py                 # recomputes all values from the tables and compares them with results/ (about 30 minutes on two cores)
python code/run_all.py --draws 100     # quick run with fewer bootstrap draws, compares the estimates without the intervals
```

| File in `code/` | Content |
|---|---|
| `common.py` | reading the tables, logistic regression with one intercept per event, event-level bootstrap |
| `site_classes.py` | rebuilds the history of the points of 2018-2025 from the dated records and compares it with the point table |
| `terrain_susceptibility.py` | cross-validated landslide susceptibility from terrain and rainfall |
| `concentration.py` | share of the landslides on every site class and odds ratios, in both periods, by slope, susceptibility and area |
| `settings.py` | odds ratios under other settings, differences between events |
| `distance_and_time.py` | odds ratios by distance, years since the failure or the canopy loss, and canopy height |
| `recovery.py` | state of the vegetation index inside revegetated scars |
| `renewed_failure.py` | position and size of the new landslides relative to earlier failed ground |
| `prediction.py` | prediction of the landslides of one period with a model of the other |
| `statutory_areas.py` | overlay with the landslide geologically sensitive areas |
| `forest_types.py` | bamboo and broadleaf forest, origin of the stands |
| `landtrendr_earth_engine.py` | extraction of the LandTrendr segments with Google Earth Engine |

## Sources and licences

The tables contain values derived at points or measured on polygons. The source layers themselves are not included and can be obtained
from the providers.

| Source | Provider | Where | Licence | Used for |
|---|---|---|---|---|
| Event-based landslide inventories 2004-2025 | Agency of Rural Development and Soil and Water Conservation (ARDSWC), Ministry of Agriculture, interpreted with National Cheng Kung University | Government Open Data Platform, one dataset per year with the title `NNN年事件型崩塌目錄` (NNN = year minus 1911), for example [160497](https://data.gov.tw/dataset/160497) (2022), [173374](https://data.gov.tw/dataset/173374) (2024) and [177455](https://data.gov.tw/dataset/177455) (2025), [description of the series](https://tech.ardswc.gov.tw/Results/EventBasedLandslideInventory) | Open Government Data License, version 1.0 | landslides, earlier landslides, events and cutoff dates |
| Annual landslide maps 2017-2024 | ARDSWC | [166573](https://data.gov.tw/dataset/166573), [166574](https://data.gov.tw/dataset/166574), [166575](https://data.gov.tw/dataset/166575), [166576](https://data.gov.tw/dataset/166576), [166577](https://data.gov.tw/dataset/166577), [166846](https://data.gov.tw/dataset/166846), [168661](https://data.gov.tw/dataset/168661), [176015](https://data.gov.tw/dataset/176015), [description of the series](https://tech.ardswc.gov.tw/Results/TaiwanLandslideInventory) | Open Government Data License, version 1.0 | bare ground |
| Distribution map of forest types, fourth national forest resource inventory | Forestry and Nature Conservation Agency, Ministry of Agriculture | [57873](https://data.gov.tw/dataset/57873) | Open Government Data License, version 1.0 | broadleaf forest in 2009-2017 |
| 20 m grid digital terrain model | Ministry of the Interior | [35430](https://data.gov.tw/dataset/35430) | Open Government Data License, version 1.0 | elevation, slope, aspect, curvature |
| Landslide geologically sensitive areas L0001-L0017 | Geological Survey and Mining Management Agency, Ministry of Economic Affairs | one dataset per area, for example [77886](https://data.gov.tw/dataset/77886), list with the dates of announcement [27744](https://data.gov.tw/dataset/27744) | Open Government Data License, version 1.0 | sensitive areas |
| County boundaries (TWD97) | National Land Surveying and Mapping Center, Ministry of the Interior | [7442](https://data.gov.tw/dataset/7442) | Open Government Data License, version 1.0 | county |
| Landsat 5, 7, 8 and 9 Collection 2 Level 2 | U.S. Geological Survey | Google Earth Engine, Microsoft Planetary Computer | public domain | canopy loss, vegetation index |
| Sentinel-2 Level-2A | European Union, Copernicus programme (ESA) | Earth Search on AWS | free, full and open use with attribution | NDVI |
| GPM IMERG Final Precipitation V07, half-hourly | NASA GES DISC (Huffman et al., 2023) | https://doi.org/10.5067/GPM/IMERG/3B-HH/07 | free and open | rainfall of the events |
| Global canopy height maps, second release, 1.2 m | Meta and World Resources Institute (Brandt et al., 2026) | [Registry of Open Data on AWS](https://registry.opendata.aws/dataforgood-fb-forestsv2/) | CC BY 4.0 | canopy height |
| Point table of landslides and random points in forest, 2018-2025, with forest type, stand origin and distances to roads and rivers | Hsu (2026) | https://doi.org/10.5281/zenodo.22702156 | MIT | points of 2018-2025 |

Attribution required by the Open Government Data License: Agency of Rural Development and Soil and Water Conservation, 2004-2025,
event-based landslide inventories and annual landslide maps; Forestry and Nature Conservation Agency, distribution map of forest types of
the fourth national forest resource inventory; Ministry of the Interior, 2025, 20 m grid digital terrain model; Geological Survey and
Mining Management Agency, 2026, landslide geologically sensitive areas; National Land Surveying and Mapping Center, 2025, county boundaries.
The Open Data is made available to the public under the Open Government Data License. Users can make use of it when complying with the
conditions and obligations of its terms. Open Government Data License: https://data.gov.tw/license

The tables contain modified Copernicus Sentinel data 2024-2025. Landsat data are courtesy of the U.S. Geological Survey.

The code and the derived tables are released under the MIT License (`LICENSE`). The source data remain under the terms of their providers,
and the attributions above have to be kept when the tables are reused.

## Citation

Hsu, Y.-C. Landslide and canopy disturbance history of forest slopes in Taiwan [Data set]. Zenodo.
https://doi.org/10.5281/zenodo.24031140

## Funding

National Science and Technology Council, Taiwan, Grant NSTC 114-2634-F-005-002 (Smart Sustainable New Agriculture Research Center, SMARTer)
and Grant NSTC 114-2121-M-005-007-MY2.

## References

- Brandt, J., Yi, S., Tolan, J., et al. (2026). CHMv2: Improvements in Global Canopy Height Mapping using DINOv3. Scientific Data 13, 1613.
  https://doi.org/10.1038/s41597-026-07882-0
- Hsu, Y.-C. (2026). Terrain-controlled analysis of bamboo forests and rainfall-triggered landslides in Taiwan: data, code and verification
  chain. Zenodo. https://doi.org/10.5281/zenodo.22702156
- Huffman, G.J., Stocker, E.F., Bolvin, D.T., Nelkin, E.J., Tan, J. (2023). GPM IMERG Final Precipitation L3 Half Hourly 0.1 degree x 0.1
  degree V07. NASA Goddard Earth Sciences Data and Information Services Center. https://doi.org/10.5067/GPM/IMERG/3B-HH/07
- Kennedy, R.E., Yang, Z., Cohen, W.B. (2010). Detecting trends in forest disturbance and recovery using yearly Landsat time series:
  1. LandTrendr - Temporal segmentation algorithms. Remote Sensing of Environment 114, 2897-2910.
  https://doi.org/10.1016/j.rse.2010.07.008
