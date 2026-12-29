"""Odds ratios of the three classes of legacy sites under other settings, 2018-2025, and the differences between events."""
import math

import numpy as np
import pandas as pd
from scipy.special import expit
from scipy.stats import t as student

from common import TERRAIN, Estimates, EventLogit, points_2018_2025, set_classes

CLASSES = {"bare": "bare scar", "revegetated": "revegetated scar", "canopy": "canopy disturbance"}
EARTHQUAKE = "2024-04-03"


def write(E, m, setting, clustered=False):
    E.model(m, {t: f"{text}, {setting}" for t, text in CLASSES.items()}, clustered=clustered)


def with_blocks(d, km):
    """Indicators of the spatial blocks. Blocks and events without a landslide or without a random point carry no information and are left out."""
    x, n = d.assign(block=np.floor(d.x / (km * 1000)).astype(int).astype(str) + "_" + np.floor(d.y / (km * 1000)).astype(int).astype(str)), 0
    while len(x) != n:
        n = len(x)
        for column in ("block", "event_id"):
            g = x.groupby(column).landslide.agg(["sum", "size"])
            x = x[x[column].isin(g[(g["sum"] > 0) & (g["sum"] < g["size"])].index)]
    return pd.concat([x, pd.get_dummies(x.block, prefix="block", drop_first=True, dtype=float)], axis=1)


def other_settings(E, d):
    fit = lambda x, name, covariates=TERRAIN: EventLogit(x, list(CLASSES), covariates).bootstrap(name)
    own = d.copy()
    for k, name in ((1, "revegetated"), (2, "bare"), (3, "canopy")):
        own[name] = (own.site_class_own_cutoff == k).astype(int)
    write(E, EventLogit(own, list(CLASSES)), "cutoff date of the own polygon for landslides, errors clustered by point", clustered=True)
    write(E, fit(set_classes(d, d.scar_inside, d.bare_inside), "search radius of 0 m"), "search radius of 0 m")
    E.add("bare scar against revegetated scar, search radius of 0 m", *fit(set_classes(d, d.scar_inside, d.bare_inside), "search radius of 0 m").contrast({"bare": 1, "revegetated": -1}), unit="odds ratio")
    write(E, fit(set_classes(d, d.scar_100m, d.bare_50m), "search radius of 100 m"), "search radius of 100 m for revegetated scars")
    x = d.assign(log_max24h=np.log1p(d.rain_max24h_mm), log_total=np.log1p(d.rain_total_mm))
    write(E, fit(x, "rainfall of the event", TERRAIN + ["log_max24h", "log_total"]), "with total and maximum 24 h rainfall")
    x = d.assign(log_road=np.log1p(d.distance_road_m), log_river=np.log1p(d.distance_river_m))
    write(E, fit(x, "distance to roads and rivers", TERRAIN + ["log_road", "log_river"]), "with distance to roads and rivers")
    for km in (20, 10):
        x = with_blocks(d, km)
        write(E, EventLogit(x, list(CLASSES), blocks=[c for c in x if c.startswith("block_")]), f"with blocks of {km} km, errors clustered by point", clustered=True)
    write(E, fit(d[~((d.landslide == 1) & (d.centroid_in_polygon == 0))], "centroid inside the polygon"), "landslides with the centroid outside their polygon left out")
    write(E, fit(d[d.delineated_twice == 0], "landslides delineated once"), "landslides delineated twice left out")
    write(E, fit(d[~((d.landslide == 1) & (d.landslide_area_ha < 0.1))], "landslides of 0.1 ha or more"), "landslides smaller than 0.1 ha left out")
    write(E, fit(d[d.inside_same_event == 0], "random points outside the landslides of the event"), "random points inside landslides of the same event left out")
    quake = (d.landslide == 1) & (d.cutoff_date.str[:4] == "2024") & (d.own_pre_event_image <= EARTHQUAKE)
    write(E, fit(d[~quake], "without possible earthquake landslides"), "landslides that may date from the earthquake of 3 April 2024 left out")
    write(E, fit(d[d.cutoff_date < "2024"], "events of 2018-2023"), "events of 2018-2023")
    out = pd.DataFrame([{t: math.exp(v) for t, v in EventLogit(d[d.event_id != e], list(CLASSES)).coef.items()} for e in sorted(d.event_id.unique())])
    for t, text in CLASSES.items():
        E.add(f"{text}, one event left out at a time, smallest and largest estimate", None, (out[t].min(), out[t].max()), unit="odds ratio")


def conditional_likelihood(eta, y):
    """Exact conditional likelihood of one event: log of the elementary symmetric function and the probability of every row being a landslide."""
    N, n1 = len(eta), int(y.sum())
    F = np.full((N + 1, n1 + 1), -np.inf)
    F[0, 0] = 0
    for i in range(1, N + 1):
        F[i, 0], F[i, 1:] = 0, np.logaddexp(F[i - 1, 1:], eta[i - 1] + F[i - 1, :-1])
    B, p = np.full(n1 + 1, -np.inf), np.empty(N)
    B[0] = 0
    for i in range(N, 0, -1):
        s = F[i - 1, :n1] + B[n1 - 1::-1]
        m = s.max()
        p[i - 1] = np.exp(eta[i - 1] + m + np.log(np.exp(s - m).sum()) - F[N, n1]) if np.isfinite(m) else 0
        C = B.copy()
        C[1:] = np.logaddexp(B[1:], eta[i - 1] + B[:-1])
        B = C
    return F[N, n1], p


def conditional(E, d):
    """Conditional logistic regression, errors clustered by point."""
    m = EventLogit(d, list(CLASSES))
    X, y, rows, b = m.X, m.y, [np.flatnonzero(m.event == k) for k in range(len(m.events))], m.coef_all.copy()

    def residual(b_):
        eta, r = X @ b_, np.empty(len(y))
        for i in rows:
            r[i] = y[i] - conditional_likelihood(eta[i], y[i])[1]
        return r

    def information(b_, h=1e-5):
        H = np.array([(X.T @ residual(b_ + h * e) - X.T @ residual(b_ - h * e)) / (2 * h) for e in np.eye(len(b_))])
        return -(H + H.T) / 2

    for _ in range(25):
        step = np.linalg.solve(information(b), X.T @ residual(b))
        b = b + step
        if np.abs(step).max() < 1e-8:
            break
    V, g = np.linalg.inv(information(b)), pd.factorize(m.data.point_id.to_numpy()[m.order])[0]
    S, G, (n, k) = np.zeros((g.max() + 1, len(b))), g.max() + 1, X.shape
    np.add.at(S, g, X * residual(b)[:, None])
    se = np.sqrt(np.diag(V @ (S.T @ S) @ V * G / (G - 1) * (n - 1) / (n - k)))
    for j, (t, text) in enumerate(CLASSES.items(), len(TERRAIN)):
        E.add(f"{text}, conditional logistic regression, errors clustered by point", math.exp(b[j]), (math.exp(b[j] - 1.96 * se[j]), math.exp(b[j] + 1.96 * se[j])), unit="odds ratio")


def between_events(E, d):
    """Odds ratio of legacy sites in every event with at least 50 landslides, pooled with random effects (DerSimonian and Laird)."""
    b, v = [], []
    for _, x in d.groupby("event_id"):
        if x.landslide.sum() < 50:
            continue
        m = EventLogit(x, ["legacy"])
        D = np.column_stack([m.X, np.ones(len(m.y))])
        p = expit(m.X @ m.coef_all + m.intercepts[0])
        b.append(m.coef["legacy"])
        v.append(np.linalg.inv(D.T @ (D * (p * (1 - p))[:, None]))[len(TERRAIN), len(TERRAIN)])
    b, w, k = np.array(b), 1 / np.array(v), len(b)
    Q = (w * (b - (w * b).sum() / w.sum()) ** 2).sum()
    tau2 = max(0, (Q - (k - 1)) / (w.sum() - (w ** 2).sum() / w.sum()))
    w = 1 / (np.array(v) + tau2)
    mean, se = (w * b).sum() / w.sum(), math.sqrt(1 / w.sum())
    half = student.ppf(0.975, k - 2) * math.sqrt(tau2 + se ** 2)
    E.add("events pooled with random effects", k, unit="count")
    E.add("all legacy sites, pooled over the events, 95% interval of the mean", math.exp(mean), (math.exp(mean - 1.96 * se), math.exp(mean + 1.96 * se)), unit="odds ratio")
    E.add("all legacy sites, pooled over the events, 95% prediction interval of one event", math.exp(mean), (math.exp(mean - half), math.exp(mean + half)), unit="odds ratio")


def main():
    d, E = points_2018_2025(), Estimates("settings")
    other_settings(E, d)
    conditional(E, d)
    between_events(E, d)
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
