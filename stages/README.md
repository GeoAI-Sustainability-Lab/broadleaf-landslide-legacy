# Stage scripts

The scripts are those that produced the registers, in run order. Module docstrings and comments were replaced by a one-line
description; code is unchanged except for the folder roots, written as placeholders:

- `@WORK@` the working folder; `verify/run_verify.py` rebuilds it from `data/frozen` and substitutes the placeholder;
- `@SOURCE@` the folder of the source layers as downloaded from the providers (see the main README);
- `@BAMBOO_REPO@` a clone of https://github.com/GeoAI-Sustainability-Lab/bamboo-landslide-terrain (event rainfall table).

Paths below `@WORK@` follow the original working layout: `g0` matching tables, `g1` tags and LandTrendr tables, `g3` per-point
attributes, `g5` rows of the 2009-2017 events, `v10/data` event-matched tags, `v10/an/<stage>` and `v11/an` stage outputs, `v27` inputs, tags and outputs of stage s9.

| Folder | Stage | Scripts |
|---|---|---|
| `s0_data_contract` | Matching of every point with the inventory polygons (within 100 m) and annual-map polygons (within 50 m), cutoff dates, event footprints. Reads the source layers. | `assemble_v1.py`, `bbox_scan.py`, `gate0_scan.py`, `run_catalogs.sh`, `run_state.sh`, `tag_v1.py` |
| `s1_landtrendr` | Landsat observation counts, LandTrendr fits and segments, threshold calibration, class 3 tags, Sentinel-2 check. Earth Engine. | `calibrate_v1.py`, `class3_tag_v1.py`, `gee_common.py`, `lt_segments.py`, `pilot_lt_v1.py`, `pilot_v1.py`, `run_lt_all.py`, `run_nobs_all.py`, `run_s2_all.py`, `s2_check_v1.py`, `visibility_v1.py` |
| `s2_event_tags` | Event-matched legacy tags evaluated per point and event under the earlier cutoff rule (`tags_event_v4.csv`). | `tag_event_v4.py` |
| `s3_models` | Main event-matched models and models of the island-wide design, attributable fractions, robustness. | `af_fresh_v1.py`, `clr_exact.py`, `final_models_v2.py`, `robust_v1.py` |
| `s4_unfailed_high_risk` | Landslide susceptibility model (terrain and event rainfall) and the class composition of cases and controls by susceptibility quintile. | `bright_spots_v1.py` |
| `s5_stand_origin` | Stand origin, canopy height and the bamboo contrast. | `canopy_inscar_v1.py`, `stand_origin_class3_recent_v1.py`, `stand_origin_sens2020_v1.py`, `stand_origin_v1.py` |
| `s6_replication` | Non-overlapping events of 2009-2017: sample build (source layers, Earth Engine) and analysis. | `build_catalog_v1.py`, `build_rows_v1.py`, `label_forest_type_v1.py`, `rep_analysis_v1.py`, `rep_explore_v1.py`, `run_lt_rep.py`, `terrain_v1.py`, `zoning_v1.py` |
| `s7_extensions` | Events of the 2009 inventory, slope bands, geologically sensitive areas, alternative estimators. | `af_log_interval_v2.py`, `extreme_v1.py`, `gsa_gap_v2.py`, `methods_cmp_v1.py`, `methods_cmp_v1b.py`, `slope_bands_v2.py` |
| `s8_attributable_fraction` | Attributable-fraction comparisons: look-back windows, radii, estimators, distance rings, event bootstrap. | `af_rings_v3.py`, `af_robust_v2.py`, `af_window_v2.py`, `afcore_v1.py`, `boot_event_draws_v1.py`, `rep2009_age_rows_v1.py`, `rep_event_share_v1.py` |
| `s9_event_cutoff` | One cutoff date per event for cases and controls (`tags_event_v5.csv`, `rep_rows_tagged_v5.csv`), all models of both periods with event-level bootstrap intervals (2,000 resamples of events), and the same models under the earlier cutoff rule for comparison. | `an27_main.py`, `an27_rep.py`, `an27_rep_b2.py`, `counts_s9.py`, `lib27.py`, `rep_rows_v5.py`, `tag_event_v5.py` |
| `s10_all_slope_overlay` | Overlay with the landslide geologically sensitive areas on all slopes: sections S10 of `an27_main.py` and R4 of `an27_rep.py` with the slope filter removed, after the run on slopes of 39.5 degrees or less has reproduced the registered values. | `gsa_all.py` |
| `s11_replication_early_cases` | Replication period: the broadleaf cases whose event cutoff falls in an earlier calendar year than the pre-event image of their own polygon, described and left out in a refit of the replication odds ratios, after the fit with all cases has reproduced the registered values. | `early_cases.py` |
| `s12_scar_state_and_zoning` | Bare against revegetated landslide scars with search radii of 0, 50 and 100 m (the models of stage s9 refitted with the event-level bootstrap after the registered values have been reproduced), class 1 cases inside and outside the inventory polygons, and two details of the overlay with the landslide geologically sensitive areas on all slopes. | `scar_state_zoning.py` |

Original run order after the event tags (`s2_event_tags/tag_event_v4.py`): `s3_models` final_models_v2, af_fresh_v1, robust_v1;
`s1_landtrendr/s2_check_v1`; `s4_unfailed_high_risk/bright_spots_v1`; `s5_stand_origin` stand_origin_v1, stand_origin_sens2020_v1,
stand_origin_class3_recent_v1; `s6_replication` rep_analysis_v1, rep_explore_v1; `s7_extensions` extreme_v1, slope_bands_v2, then
the remaining `s7_extensions` and `s8_attributable_fraction` scripts.

Stage `s9_event_cutoff` runs after all other stages: `tag_event_v5.py` (`MODE=common` writes `tags_event_v5.csv`, `MODE=own`
rebuilds `tags_event_v4.csv`), `rep_rows_v5.py` (source layers), then `an27_main.py`, `an27_rep.py` and `an27_rep_b2.py` with
the environment variables `TAGS` (`v5` one cutoff date per event, `v4` earlier cutoff rule) and `BOOT` (`1` event-level
bootstrap, `0` point estimates only), and `counts_s9.py`. With `TAGS=v4` the scripts assert the registered values of stages
`s3` to `s8` before writing their output.

Stage `s10_all_slope_overlay` runs after stage s9 and reads its scripts from the same working folder (`v27/code`), with `TAGS=v5` and the
event-level bootstrap (2,000 resamples of events, bootstrap labels with the suffix `:all`).

Stage `s11_replication_early_cases` also runs after stage s9 from the same working folder (`v27/code`). It reads `rep_rows_tagged_v5.csv` and
`rep_rows_v1.csv` (own cutoff dates of the 2009-2017 cases), with the event-level bootstrap of `lib27.py` (2,000 resamples of events,
bootstrap labels as registered).

Stage `s12_scar_state_and_zoning` also runs after stage s9 from the same working folder (`v27/code`). It reads `tags_event_v5.csv`,
`registers/main27_v5.json` as reference and `zoning_out_v1.csv`, with the event-level bootstrap of `lib27.py` (2,000 resamples of events,
bootstrap labels as registered).
