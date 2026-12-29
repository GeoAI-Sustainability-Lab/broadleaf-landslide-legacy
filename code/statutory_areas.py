"""Overlay with the landslide geologically sensitive areas (layer of 2026): coverage, legacy sites inside and outside, and areas changed in 2021-2022."""
import numpy as np
import pandas as pd

from common import DATA, N_BOOT, SEEDS, Estimates, EventLogit, event_bootstrap, points_2009_2017, points_2018_2025

AREAS = "landslide geologically sensitive areas"


def coverage(E, d):
    d = d.assign(either=((d.statutory_area == 1) | (d.legacy == 1)).astype(int))
    layers = (("statutory_area", AREAS), ("legacy", "legacy sites"), ("either", "sensitive areas and legacy sites together"))
    a, b = (lambda q: q[q.landslide == 1]), (lambda q: q[q.landslide == 0])
    f = lambda q: [100 * g(q)[k].mean() for k, _ in layers for g in (a, b)]
    more = lambda q: [100 * (g(q).either.mean() - g(q).statutory_area.mean()) for g in (a, b)]
    for (text, who), v, ci in zip([(t, w) for _, t in layers for w in ("landslides", "random points")], f(d), event_bootstrap(d, f, "coverage")):
        E.add(f"{text}, share of the {who}", v, ci, unit="%")
    for who, v, ci in zip(("landslides", "random points"), more(d), event_bootstrap(d, more, "coverage")):
        E.add(f"added to the sensitive areas by the legacy sites, {who}", v, ci, unit="percentage points")
    d["both"] = d.legacy * d.statutory_area
    m = EventLogit(d, ["legacy", "statutory_area", "both"]).bootstrap("legacy sites inside and outside the statutory areas")
    E.add("legacy sites outside the sensitive areas", *m.odds_ratio("legacy"), unit="odds ratio")
    E.add("legacy sites inside the sensitive areas", *m.contrast({"legacy": 1, "both": 1}), unit="odds ratio")


def coverage_2009_2017(E, d):
    d = d.assign(both=d.legacy_shared * d.statutory_area)
    m = EventLogit(d, ["legacy_shared", "statutory_area", "both"]).bootstrap("legacy sites outside the statutory areas, 2009-2017")
    E.add("shared definitions, legacy sites outside the sensitive areas", *m.odds_ratio("legacy_shared"), period="2009-2017", unit="odds ratio")


def outside(E, d, zones):
    """Records of the landslides on legacy sites outside the sensitive areas. A scar is newer when its first record is later than the announcement."""
    q = d[(d.landslide == 1) & (d.legacy == 1)]
    o = q[q.statutory_area == 0]
    E.add("landslides on legacy sites", len(q), unit="count")
    E.add("landslides on legacy sites outside the sensitive areas", len(o), unit="count")
    E.add("landslides on legacy sites, share outside the sensitive areas", 100 * len(o) / len(q), unit="%")
    announced = o.statutory_zone.map(zones.announcement_date)
    newer = (o.scar_50m_first > announced) | ((o.scar_inside == 1) & (o.scar_inside_first > announced))
    record = np.select([o.canopy == 1, o.scar_50m == 0, newer, o.scar_inside == 1],
                       ["canopy disturbance", "bare ground that is not in the inventory", "scar first recorded after the announcement", "inside a scar recorded before the announcement"], "within 50 m of a scar recorded before the announcement")
    for text, n in pd.Series(record).value_counts().items():
        E.add(f"landslides on legacy sites outside the sensitive areas, {text}", 100 * n / len(o), unit="%")


def changed_areas(E, d, zones, events):
    """Events with a cutoff date after the change of 26 December 2022: counties with an area changed in 2021-2022 and counties with the areas of 2014-2016."""
    date = {}
    for counties, day in zip(zones.counties, zones.announcement_date):
        for county in counties.split("; "):
            date[county] = max(date.get(county, ""), day)
    d = d[d.cutoff_date >= "2022-12-26"].assign(announced=lambda q: q.county.map(date), name=lambda q: q.event_id.map(events.event_name))
    groups = {"changed in 2021-2022": d[(d.announced >= "2021") & (d.announced <= "2022-12-31")], "unchanged since 2014-2016": d[d.announced < "2017"]}
    legacy = lambda q: q[(q.landslide == 1) & (q.legacy == 1)]
    share = lambda q: [100 * (legacy(q).statutory_area == 0).mean(), 100 * q[q.landslide == 1].statutory_area.mean(), 100 * q[q.landslide == 0].statutory_area.mean()]
    names, rng, out = sorted(d.name.unique()), np.random.default_rng(SEEDS["changed and unchanged statutory areas"]), {g: [] for g in groups}
    parts = {g: dict(list(q.groupby("name"))) for g, q in groups.items()}
    for _ in range(N_BOOT):
        s = [names[i] for i in rng.integers(0, len(names), len(names))]
        for g in groups:
            q = [parts[g][n] for n in s if n in parts[g]]
            out[g].append(share(pd.concat(q)) if q else [np.nan] * 3)
    E.add("events with a cutoff date after 26 December 2022", len(names), unit="count")
    for g, q in groups.items():
        ci = np.nanpercentile(np.array(out[g], float), [2.5, 97.5], axis=0)
        E.add(f"counties with the area {g}", q.county.nunique(), unit="count")
        for k, (text, v) in enumerate(zip(("landslides on legacy sites, share outside", "landslides, share inside", "random points, share inside"), share(q))):
            E.add(f"area {g}, {text}", v, (ci[0, k], ci[1, k]), unit="%")
        n = legacy(q).name
        two = n.isin(["凱米颱風", "0728豪雨"])
        for county, r in legacy(q).groupby("county").statutory_area.agg(["size", "mean"]).iterrows():
            if r["size"] >= 50:
                E.add(f"area {g}, {county}, landslides on legacy sites, share outside", 100 * (1 - r["mean"]), unit="%")
        E.add(f"area {g}, share of Typhoon Gaemi and the heavy rain of 28 July 2025 in the landslides on legacy sites", 100 * two.mean(), unit="%")


def main():
    late, early, E = points_2018_2025(), points_2009_2017(), Estimates("statutory areas")
    zones = pd.read_csv(DATA / "statutory_zones.csv").set_index("statutory_zone")
    coverage(E, late)
    coverage_2009_2017(E, early)
    outside(E, late, zones)
    changed_areas(E, late, zones, pd.read_csv(DATA / "events.csv").set_index("event_id"))
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
