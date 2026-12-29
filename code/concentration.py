"""Share of the landslides on every site class and the odds of a landslide there, in both periods, by slope and by terrain susceptibility."""
import numpy as np
import pandas as pd

from common import DATA, TERRAIN, Estimates, EventLogit, comparable, event_bootstrap, percent, points_2009_2017, points_2018_2025

CLASSES = {"bare": "bare scar", "revegetated": "revegetated scar", "canopy": "canopy disturbance"}
SHARED = {"inventory_scar": "inventory scar", "canopy_elsewhere": "canopy disturbance"}


def shares(E, d, terms, period, prefix=""):
    a, b = d[d.landslide == 1], d[d.landslide == 0]
    for t, text in terms.items():
        p, q = a[t].mean(), b[t].mean()
        E.add(f"{prefix}{text}, share of the landslides", 100 * p, period=period, unit="%")
        E.add(f"{prefix}{text}, share of the random points", 100 * q, period=period, unit="%")
        E.add(f"{prefix}{text}, frequency ratio", p / q, period=period, unit="ratio")


def sample(E, late, early):
    for d, period in ((late, "2018-2025"), (early, "2009-2017")):
        c = comparable(d)
        E.add("events with landslides in broadleaf forest", c.event_id.nunique(), period=period, unit="count")
        E.add("landslides", int(c.landslide.sum()), period=period, unit="count")
        E.add("rows of random points", int((c.landslide == 0).sum()), period=period, unit="count")
        E.add("random points", int(c[c.landslide == 0].point_id.nunique()), period=period, unit="count")
    n = late[late.landslide == 1].groupby("event_id").size()
    E.add("events with at least 50 landslides", int((n >= 50).sum()), unit="count")
    E.add("share of the landslides in events with at least 50 landslides", 100 * n[n >= 50].sum() / n.sum(), unit="%")
    y = late[late.landslide == 1].cutoff_date.str[:4].astype(int)
    E.add("share of the landslides in events of 2024 and 2025", 100 * (y >= 2024).mean(), unit="%")
    E.add("share of the landslides in events of 2009", 100 * early[early.landslide == 1].cutoff_date.lt("2009-11-01").mean(), period="2009-2017", unit="%")


def classes(E, late, early):
    shares(E, late, dict(CLASSES, legacy="all legacy sites"), "2018-2025")
    g = [x for _, x in late.groupby("event_id")]
    for v, text in ((1, "landslides"), (0, "random points")):
        E.add(f"all legacy sites, share of the {text}, every event with the same weight", 100 * np.mean([x[x.landslide == v].legacy.mean() for x in g]), unit="%")
    flat = late[late.slope_deg <= 39.5]
    for d, where in ((late, ""), (flat, ", slopes up to 39.5 degrees")):
        m = EventLogit(d, list(CLASSES)).bootstrap("site classes" + where)
        for t, text in CLASSES.items():
            E.add(text + where, *m.odds_ratio(t), unit="odds ratio")
        E.add("bare scar against revegetated scar" + where, *m.contrast({"bare": 1, "revegetated": -1}), unit="odds ratio")
        E.add("landslides attributable to legacy sites" + where, *percent(m.attributable_fraction()), unit="%")
        E.add("all legacy sites" + where, *EventLogit(d, ["legacy"]).bootstrap("all legacy sites" + where).odds_ratio("legacy"), unit="odds ratio")
    for d, period in ((late, "2018-2025"), (early, "2009-2017")):
        c = comparable(d)
        shares(E, c, dict(SHARED, legacy_shared="all legacy sites"), period, "shared definitions, ")
        m = EventLogit(d, list(SHARED)).bootstrap(f"shared definitions, {period}")
        E.model(m, SHARED, period, "shared definitions, ")
        E.add("shared definitions, all legacy sites", *EventLogit(d, ["legacy_shared"]).bootstrap(f"shared definitions, all legacy sites, {period}").odds_ratio("legacy_shared"), period=period, unit="odds ratio")


def by_terrain(E, late, early):
    for lo, hi in ((0, 20), (20, 30), (30, 39.5), (39.5, 50), (50, 90)):
        d = late[(late.slope_deg <= hi) & ((late.slope_deg > lo) if lo else True)]
        E.add(f"all legacy sites, slope of {lo} to {hi} degrees", *EventLogit(d, ["legacy"]).bootstrap(f"slope of {lo} to {hi} degrees").odds_ratio("legacy"), unit="odds ratio")
    for d, period in ((late, "2018-2025"), (early, "2009-2017")):
        d = d.copy()
        dummies = []
        for q in range(1, 6):
            d[f"legacy_q{q}"] = d.legacy_shared * (d.terrain_quintile == q)
            if q > 1:
                d[f"q{q}"] = (d.terrain_quintile == q).astype(int)
                dummies.append(f"q{q}")
        m = EventLogit(d, [f"legacy_q{q}" for q in range(1, 6)], TERRAIN + dummies).bootstrap(f"terrain quintiles, {period}")
        for q in range(1, 6):
            E.add(f"shared definitions, all legacy sites, quintile {q} of terrain susceptibility", *m.odds_ratio(f"legacy_q{q}"), period=period, unit="odds ratio")
        d["legacy_step"] = d.legacy_shared * (d.terrain_quintile - 1)
        m = EventLogit(d, ["legacy_shared", "legacy_step"], TERRAIN + dummies).bootstrap(f"terrain quintiles, trend, {period}")
        E.add("shared definitions, change of the odds ratio per quintile of terrain susceptibility", *m.odds_ratio("legacy_step"), period=period, unit="factor")
        d["legacy_slope"] = d.legacy_shared * d.slope_from_20
        m = EventLogit(d, ["legacy_shared", "legacy_slope"]).bootstrap(f"shared definitions, slope trend, {period}")
        E.add("shared definitions, change of the odds ratio per degree of slope", *m.odds_ratio("legacy_slope"), period=period, unit="factor")
    d = late.assign(legacy_slope=late.legacy * late.slope_from_20)
    E.add("all legacy sites, change of the odds ratio per degree of slope", *EventLogit(d, ["legacy", "legacy_slope"]).bootstrap("slope trend").odds_ratio("legacy_slope"), unit="factor")


def by_area(E, late, early):
    """Share of the landslide area on legacy sites. A landslide belongs to the site of its centroid."""
    a = [pd.read_csv(DATA / f"landslide_geometry_{p}.csv")[["point_id", "area_m2"]] for p in ("2018_2025", "2009_2017")]
    m, r = late[late.landslide == 1].merge(a[0], on="point_id"), early[early.landslide == 1].merge(a[1], on="point_id")
    share = lambda q: q.area_m2[q.legacy_shared == 1].sum() / q.area_m2.sum()
    old = r.cutoff_date < "2009-11-01"
    for q, text, period, name in ((m, "", "2018-2025", "area, 2018-2025"), (m.drop(index=m.area_m2.idxmax()), ", without the largest landslide", "2018-2025", "area, 2018-2025, without the largest landslide"),
                                  (r, "", "2009-2017", "area, 2009-2017"), (r[old], ", events of 2009", "2009-2017", None), (r[~old], ", events of 2010-2017", "2009-2017", "area, 2010-2017")):
        E.add("landslide area" + text, q.area_m2.sum() / 1e4, period=period, unit="ha")
        E.add("shared definitions, share of the landslides on legacy sites" + text, 100 * q.legacy_shared.mean(), period=period, unit="%")
        E.add("shared definitions, share of the landslide area on legacy sites" + text, *percent((share(q), event_bootstrap(q, share, name) if name else None)), period=period, unit="%")


def main():
    late, early = points_2018_2025(), points_2009_2017()
    E = Estimates("concentration")
    sample(E, late, early)
    classes(E, late, early)
    by_terrain(E, late, early)
    by_area(E, late, early)
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
