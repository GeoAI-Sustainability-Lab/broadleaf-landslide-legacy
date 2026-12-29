"""State of the vegetation inside revegetated scars before the event, and the odds of a landslide by that state, 2018-2025."""
import numpy as np
import pandas as pd

from common import DATA, Estimates, EventLogit, event_bootstrap, percent, points_2018_2025

YEARS = [f"nbr_p{k}" for k in range(18)]
STATES = {"regained": "NBR fell below 90% of the level before the failure and regained it", "no_drop": "NBR never observed below 90%", "below": "NBR still below 90%"}
TWO_EVENTS = ["Typhoon Gaemi", "Heavy rain of 28 July"]


def series():
    """Fitted NBR at the points inside revegetated scars, as a ratio of the year before the failure."""
    t = pd.read_csv(DATA / "nbr_after_failure.csv")
    t = t[t.site_class == 1].copy()
    ratio = t[YEARS].div(t.nbr_before_failure, axis=0)
    t["ratio"] = t.nbr_before_event / t.nbr_before_failure
    t["state"] = np.where(t.ratio < 0.9, "below", np.where(ratio.min(axis=1) < 0.9, "regained", "no_drop"))
    t["drop"] = t.nbr_before_failure - t[YEARS[:4]].min(axis=1)
    return t


def median_years(d):
    """Median of the Kaplan-Meier estimate: first year in which at most half of the points are still below 90%."""
    s = 1.0
    for y in np.sort(d.years.unique()):
        s *= 1 - ((d.years == y) & (d.reached == 1)).sum() / (d.years >= y).sum()
        if s <= 0.5:
            return float(y)
    return np.nan


def years_to_90(t):
    """Years from the failure to the first return to 90% after the lowest value of years 0 to 3. Points that did not return are censored."""
    out = []
    for _, u in t.iterrows():
        w = u[YEARS].to_numpy(float) / u.nbr_before_failure
        low = int(np.nanargmin(w[:4]))
        k = [i for i in range(low + 1, 18) if w[i] >= 0.9]
        out.append((u.event_id, k[0] if k else int(np.isfinite(w).sum()) - 1, int(bool(k))))
    return pd.DataFrame(out, columns=["event_id", "years", "reached"])


def main():
    E, d, t = Estimates("vegetation recovery"), points_2018_2025(), series()
    names = pd.read_csv(DATA / "events.csv").set_index("event_id").event_name_en
    a = t[t.landslide == 1]
    ratio = a[YEARS].div(a.nbr_before_failure, axis=0)
    for y in (1, 5, 10, 15):
        E.add(f"NBR {y} years after the failure, median of the landslides inside revegetated scars", 100 * ratio[f"nbr_p{y}"].median(), unit="% of the year before the failure")
        E.add(f"landslides inside revegetated scars with an NBR {y} years after the failure", int(ratio[f"nbr_p{y}"].notna().sum()), unit="count")

    d["inside"] = ((d.revegetated == 1) & (d.scar_inside == 1)).astype(int)
    d["around"] = ((d.revegetated == 1) & (d.scar_inside == 0)).astype(int)
    d = d.merge(t[["point_id", "event_id", "state", "ratio", "drop"]], on=["point_id", "event_id"], how="left")
    d["young"] = (d.inside == 1) & (d.scar_inside_years < 1)                                 # failed less than one year before the cutoff date
    for s in STATES:
        d[s] = ((d.inside == 1) & (d.state == s)).astype(int)
    x = d[~d.young]
    b = x[(x.inside == 1) & (x.landslide == 1)]
    reached = lambda q: (q.ratio >= 0.9).mean()
    E.add("landslides inside revegetated scars, failed one year or more before", len(b), unit="count")
    E.add("landslides inside revegetated scars at 90% of the NBR before the failure", *percent((reached(b), event_bootstrap(b, reached, "share at 90 percent of the NBR"))), unit="%")
    for s, text in STATES.items():
        q = x[x[s] == 1]
        E.add(f"inside revegetated scars, {text}, landslides", int((q.landslide == 1).sum()), unit="count")
        E.add(f"inside revegetated scars, {text}, rows of random points", int((q.landslide == 0).sum()), unit="count")
        E.add(f"inside revegetated scars, {text}, random points", q[q.landslide == 0].point_id.nunique(), unit="count")

    def states(data, name, setting="", clustered=False):
        m = EventLogit(data, list(STATES) + ["around", "bare", "canopy"])
        E.model(m if clustered else m.bootstrap(name), {s: f"inside revegetated scars, {text}{setting}" for s, text in STATES.items()}, clustered=clustered)

    states(x, "NBR state")
    states(x, None, ", errors clustered by point", True)
    states(d, "NBR state, scars of less than one year included", ", failures of less than one year before included")
    states(x[x.inside_same_event == 0], "NBR state, random points outside the landslides of the event", ", random points inside landslides of the same event left out")
    states(x[~x.event_id.map(names).isin(TWO_EVENTS)], "NBR state, without two events", ", without Typhoon Gaemi and the heavy rain of 28 July 2025")
    out = pd.DataFrame([{s: np.exp(EventLogit(x[x.event_id != e], list(STATES) + ["around", "bare", "canopy"]).coef[s]) for s in STATES} for e in b[b.regained == 1].event_id.unique()])
    for s, text in STATES.items():
        E.add(f"inside revegetated scars, {text}, one event left out at a time, smallest and largest estimate", None, (out[s].min(), out[s].max()), unit="odds ratio")
    n = b[b.regained == 1].event_id.map(names)
    E.add("landslides after the NBR regained 90%, share of Typhoon Gaemi and the heavy rain of 28 July 2025", 100 * n.isin(TWO_EVENTS).mean(), unit="%")

    for name, low, high, text in (("NBR ratio, limited", 0.5, 1.2, "ratio limited to 0.5-1.2"), ("NBR ratio", -np.inf, np.inf, "ratio not limited")):
        r = x.assign(step=np.where(x.inside == 1, (x.ratio.clip(low, high) - 1) / 0.1, 0.0))
        m = EventLogit(r, ["inside", "step", "around", "bare", "canopy"]).bootstrap(name)
        E.add(f"inside revegetated scars, NBR at the level before the failure, {text}", *m.odds_ratio("inside"), unit="odds ratio")
        E.add(f"inside revegetated scars, per 10 percentage points of the NBR ratio, {text}", *m.odds_ratio("step"), unit="factor")

    k = years_to_90(a.merge(b[["point_id", "event_id"]])[lambda q: q["drop"] >= 0.1])
    E.add("landslides inside revegetated scars with an NBR loss of 0.10 or more", len(k), unit="count")
    E.add("of these, returned to 90% of the NBR before the failure", int(k.reached.sum()), unit="count")
    E.add("median time to 90% of the NBR before the failure", median_years(k), event_bootstrap(k, median_years, "years to 90 percent of the NBR"), unit="years")

    # canopy disturbance: NBR before the event against the NBR at the start of the loss
    s = pd.read_csv(DATA / "landtrendr_segments.csv.gz")
    last = s.sort_values("end_year").groupby(["point_id", "cutoff_year"]).end_nbr.last().rename("nbr_last")
    loss = s[(s.start_nbr - s.end_nbr >= 0.1 - 1e-9) & (s.end_year - s.start_year <= 3)].sort_values("end_year").groupby(["point_id", "cutoff_year"]).start_nbr.last().rename("nbr_start")
    c = d.assign(cutoff_year=d.cutoff_date.str[:4].astype(int)).join(last, on=["point_id", "cutoff_year"]).join(loss, on=["point_id", "cutoff_year"])
    q = c.nbr_last / c.nbr_start
    c["canopy_low"], c["canopy_high"] = ((c.canopy == 1) & (q < 0.9)).astype(int), ((c.canopy == 1) & (q >= 0.9)).astype(int)
    c["inside_low"], c["inside_high"] = ((c.inside == 1) & (c.ratio < 0.9)).astype(int), ((c.inside == 1) & (c.ratio >= 0.9)).astype(int)
    m = EventLogit(c, ["inside_low", "inside_high", "around", "bare", "canopy_low", "canopy_high"]).bootstrap("NBR state of canopy disturbance")
    E.model(m, {"canopy_low": "canopy disturbance, NBR below 90% of the level before the loss", "canopy_high": "canopy disturbance, NBR at 90% or more of the level before the loss"})

    # Sentinel-2 NDVI on the cutoff date of nine events; cloud, shadow and defective pixels left out
    v = pd.read_csv(DATA / "ndvi_before_event.csv").rename(columns={"image_date": "cutoff_date"})
    n = d[(d.landslide == 1) & d.cutoff_date.isin(v.cutoff_date.unique())].merge(v, on=["point_id", "cutoff_date"], how="left")
    ok = ~n.scene_classification.isin([0, 1, 2, 3, 8, 9, 10]) & n.ndvi.notna()
    E.add("landslides of the nine events with a Sentinel-2 image on the cutoff date", len(n), unit="count")
    E.add("of these, with a clear pixel", int(ok.sum()), unit="count")
    for key, text in ((0, "no recorded disturbance"), (3, "canopy disturbance"), (1, "revegetated scar"), (2, "bare scar")):
        u = n[ok & (n.site_class == key)].ndvi
        E.add(f"median NDVI before the event, {text}, landslides (10th and 90th percentile)", u.median(), (u.quantile(0.1), u.quantile(0.9)), unit="NDVI")
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
