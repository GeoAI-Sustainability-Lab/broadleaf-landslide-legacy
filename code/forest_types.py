"""Bamboo against broadleaf forest, legacy sites by susceptibility from terrain and rainfall, and legacy sites by the origin of the stand, 2018-2025."""
import numpy as np
import pandas as pd

from common import TERRAIN, Estimates, EventLogit, points_2018_2025

RAIN = ["log_max24h", "log_total"]
ORIGIN = {"primary": ["primary"], "modified": ["modified natural"], "plantation": ["protective plantation", "productive plantation"]}


def bamboo(E):
    d = points_2018_2025(("bamboo", "broadleaf"))
    d["bamboo"] = (d.forest_type == "bamboo").astype(int)
    d["bamboo_slope"] = d.bamboo * d.slope_deg
    for name, q in (("all sites", d), ("legacy sites left out in broadleaf forest", d[(d.bamboo == 1) | (d.site_class == 0)]), ("legacy sites left out in both", d[d.site_class == 0])):
        m = EventLogit(q, ["bamboo", "bamboo_slope"]).bootstrap(f"bamboo, {name}")
        for slope in (20, 30, 40):
            E.add(f"bamboo against broadleaf forest at a slope of {slope} degrees, {name}", *m.contrast({"bamboo": 1, "bamboo_slope": slope}), unit="odds ratio")


def susceptibility(E, d):
    """Quintiles of the susceptibility predicted from terrain and rainfall. Cells: quintile with or without a legacy record."""
    d = d.assign(log_max24h=np.log1p(d.rain_max24h_mm), log_total=np.log1p(d.rain_total_mm), step=d.legacy * (d.terrain_rain_quintile - 1))
    for q in range(2, 6):
        d[f"q{q}"] = (d.terrain_rain_quintile == q).astype(int)
    m = EventLogit(d, ["legacy", "step"], TERRAIN + RAIN + [f"q{q}" for q in range(2, 6)]).bootstrap("susceptibility from terrain and rainfall, trend")
    E.add("all legacy sites, change of the odds ratio per quintile of susceptibility from terrain and rainfall", *m.odds_ratio("step"), unit="factor")
    cells = [f"q{q}_{k}" for q in range(1, 6) for k in ("none", "legacy")][1:]
    for q in range(1, 6):
        for k, v in (("none", 0), ("legacy", 1)):
            d[f"q{q}_{k}"] = ((d.terrain_rain_quintile == q) & (d.legacy == v)).astype(int)
    for where, x in (("", d), (", slopes up to 39.5 degrees", d[d.slope_deg <= 39.5])):
        m = EventLogit(x, cells, []).bootstrap("susceptibility from terrain and rainfall, cells" + where)
        E.add("no recorded disturbance in the highest quintile against legacy sites in the middle quintile" + where, *m.contrast({"q5_none": 1, "q3_legacy": -1}), unit="odds ratio")


def origin(E, d):
    d = d.copy()
    for k, v in ORIGIN.items():
        d[k] = d.stand_origin.isin(v).astype(int)
    d = d[(d.primary == 1) | (d.modified == 1) | (d.plantation == 1)]
    text = {"primary": "primary forest", "modified": "modified natural forest", "plantation": "plantations"}
    for k, t in text.items():
        E.add(f"legacy sites, share of the random points, {t}", 100 * d[(d.landslide == 0) & (d[k] == 1)].legacy.mean(), unit="%")
    for where, x in (("", d), (", slopes up to 39.5 degrees", d[d.slope_deg <= 39.5])):
        x = x.assign(legacy_modified=x.legacy * x.modified, legacy_plantation=x.legacy * x.plantation)
        m = EventLogit(x, ["legacy", "legacy_modified", "legacy_plantation"], TERRAIN + ["modified", "plantation"]).bootstrap("stand origin" + where)
        for k in ("modified", "plantation"):
            E.add(f"odds ratio of legacy sites, {text[k]} against primary forest{where}", *m.odds_ratio(f"legacy_{k}"), unit="factor")
    for name, x in (("all sites", d), ("no recorded disturbance", d[d.site_class == 0])):
        x = x.assign(modified_slope=x.modified * x.slope_from_20, plantation_slope=x.plantation * x.slope_from_20)
        m = EventLogit(x, ["modified", "plantation", "modified_slope", "plantation_slope"]).bootstrap(f"plantations, {name}")
        E.add(f"plantations against primary forest at a slope of 20 degrees, {name}", *m.odds_ratio("plantation"), unit="odds ratio")


def main():
    E, d = Estimates("forest types and stand origin"), points_2018_2025()
    bamboo(E)
    susceptibility(E, d)
    origin(E, d)
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
