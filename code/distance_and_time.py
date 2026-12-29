"""Odds of a landslide by the distance to a scar, the years since the failure or the canopy loss, and the canopy height before the event."""
import pandas as pd

from common import DATA, Estimates, EventLogit, event_bootstrap, percent, points_2009_2017, points_2018_2025


def flags(d, **conditions):
    """Mutually exclusive 0/1 columns. A row belongs to the first condition that it meets."""
    d, free = d.copy(), pd.Series(True, index=d.index)
    for name, c in conditions.items():
        d[name] = (c & free).astype(int)
        free &= d[name] == 0
    return d


def counts(E, d, labels, period="2018-2025"):
    for t, text in labels.items():
        E.add(f"{text}, landslides", int(d[(d.landslide == 1)][t].sum()), period=period, unit="count")
        E.add(f"{text}, rows of random points", int(d[(d.landslide == 0)][t].sum()), period=period, unit="count")


def distance(E, d):
    labels = {"bare_0": "inside a bare scar", "bare_50": "1-50 m from a bare scar", "scar_0": "inside a revegetated scar", "scar_50": "1-50 m from a revegetated scar", "scar_100": "50-100 m from a revegetated scar"}
    x = flags(d, bare_0=d.bare_inside == 1, bare_50=d.bare_50m == 1, scar_0=d.scar_inside == 1, scar_50=d.scar_50m == 1, scar_100=d.scar_100m == 1, loss=d.canopy_loss == 1)
    E.model(EventLogit(x, list(labels) + ["loss"]).bootstrap("distance"), labels)
    counts(E, x, labels)
    g = pd.read_csv(DATA / "landslide_geometry_2018_2025.csv")[["point_id", "overlap_share"]]
    a = x[(x.landslide == 1) & (x.revegetated == 1) & (x.scar_0 == 0)].merge(g, on="point_id")
    share = lambda q: (q.overlap_share > 0).mean()
    E.add("landslides 1-50 m from a revegetated scar whose polygon overlaps earlier failed ground", *percent((share(a), event_bootstrap(a, share, "polygon of landslides around revegetated scars"))), unit="%")


def age_and_state(E, d):
    """Years since the most recent failure within 50 m, for revegetated and for bare scars."""
    y, r, b = d.scar_50m_years, d.revegetated == 1, d.bare == 1
    labels = {"r_0": "revegetated scar, less than 1 year after the failure", "r_1": "revegetated scar, 1-10 years after the failure", "r_10": "revegetated scar, 10 years or more after the failure",
              "b_0": "bare scar, less than 1 year after the failure", "b_1": "bare scar, 1-10 years after the failure", "b_10": "bare scar, 10 years or more after the failure", "b_none": "bare scar, not in the inventory"}
    x = flags(d, r_0=r & (y < 1), r_1=r & (y < 10), r_10=r, b_none=b & y.isna(), b_0=b & (y < 1), b_1=b & (y < 10), b_10=b)
    m = EventLogit(x, list(labels) + ["canopy"]).bootstrap("age and state")
    E.model(m, labels)
    counts(E, x, labels)
    E.add("bare scar against revegetated scar, 1-10 years after the failure", *m.contrast({"b_1": 1, "r_1": -1}), unit="odds ratio")
    E.add("bare scar against revegetated scar, 10 years or more after the failure", *m.contrast({"b_10": 1, "r_10": -1}), unit="odds ratio")
    x = flags(d, a_0=r & (y < 5), a_5=r & (y < 10), a_10=r)
    m = EventLogit(x, ["a_0", "a_5", "a_10", "bare", "canopy"]).bootstrap("age of revegetated scars")
    E.model(m, {"a_0": "revegetated scar, 0-5 years after the failure", "a_5": "revegetated scar, 5-10 years after the failure"})
    E.add("revegetated scar, 0-5 years against 10 years or more after the failure", *m.contrast({"a_0": 1, "a_10": -1}), unit="odds ratio")
    c, y = d.canopy == 1, d.canopy_loss_years
    x = flags(d, c_0=c & (y < 10), c_10=c & (y < 20), c_20=c)
    m = EventLogit(x, ["revegetated", "bare", "c_0", "c_10", "c_20"]).bootstrap("years since canopy disturbance")
    E.model(m, {"c_0": "canopy disturbance, 0-10 years after the loss", "c_10": "canopy disturbance, 10-20 years after the loss", "c_20": "canopy disturbance, 20 years or more after the loss"})
    E.add("canopy disturbance, 0-10 against 10-20 years after the loss", *m.contrast({"c_0": 1, "c_10": -1}), unit="odds ratio")
    E.add("canopy disturbance, 0-10 against 20 years or more after the loss", *m.contrast({"c_0": 1, "c_20": -1}), unit="odds ratio")


def both_periods(E, d, period):
    s, y = d.inventory_scar == 1, d.scar_50m_years
    labels = {"a_0": "shared definitions, inventory scar, 0-5 years after the failure", "a_5": "shared definitions, inventory scar, 5-10 years after the failure", "a_10": "shared definitions, inventory scar, 10 years or more after the failure"}
    x = flags(d, a_0=s & (y < 5), a_5=s & (y < 10), a_10=s)
    E.model(EventLogit(x, list(labels) + ["canopy_elsewhere"]).bootstrap(f"age of inventory scars, {period}"), labels, period)
    counts(E, x, labels, period)
    c, y = d.canopy_elsewhere == 1, d.canopy_loss_years
    labels = {"c_0": "shared definitions, canopy disturbance, 0-5 years after the loss", "c_5": "shared definitions, canopy disturbance, 5-10 years after the loss",
              "c_10": "shared definitions, canopy disturbance, 10-20 years after the loss", "c_20": "shared definitions, canopy disturbance, 20 years or more after the loss"}
    x = flags(d, c_0=c & (y < 5), c_5=c & (y < 10), c_10=c & (y < 20), c_20=c)
    E.model(EventLogit(x, ["inventory_scar"] + list(labels)).bootstrap(f"years since canopy loss, {period}"), labels, period)
    counts(E, x, labels, period)


def canopy_height(E, d):
    """Events from 2020, because the images of the canopy height map end in 2019."""
    d = d[(d.event_id >= "E12") & d.canopy_height_m.notna()].copy()
    d["height_5m"] = d.canopy_height_m / 5
    y = d.scar_50m_years
    d["age_5"], d["age_10"] = ((d.revegetated == 1) & (y >= 5) & (y < 10)).astype(int), ((d.revegetated == 1) & (y >= 10)).astype(int)
    for k, text in ((1, "revegetated scars"), (0, "no recorded disturbance"), (3, "canopy disturbance")):
        x = d[d.site_class == k]
        for v, who in ((1, "landslides"), (0, "random points")):
            E.add(f"median canopy height, {text}, {who}", x[x.landslide == v].canopy_height_m.median(), unit="m")
            E.add(f"canopy height available, {text}, {who}", int((x.landslide == v).sum()), unit="count")
        m = EventLogit(x, (["age_5", "age_10"] if k == 1 else []) + ["height_5m"]).bootstrap(f"canopy height, {text}")
        E.add(f"canopy height, per 5 m, {text}", *m.odds_ratio("height_5m"), unit="odds ratio")
    x = d[(d.revegetated == 1) & (d.canopy_height_date > d.scar_50m_last)]
    E.add("canopy height, per 5 m, revegetated scars, height image after the last failure", *EventLogit(x, ["age_10", "height_5m"]).bootstrap("canopy height, image after the last failure").odds_ratio("height_5m"), unit="odds ratio")


def main():
    late, early, E = points_2018_2025(), points_2009_2017(), Estimates("distance and time")
    distance(E, late)
    age_and_state(E, late)
    both_periods(E, late, "2018-2025")
    both_periods(E, early, "2009-2017")
    canopy_height(E, late)
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
