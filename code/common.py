"""Shared functions: the tables, the logistic regression with one intercept per event, the event-level bootstrap and the list of estimates."""
import csv
import math
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import expit

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
N_BOOT = 2000
TERRAIN = ["slope_deg", "slope_squared", "aspect_east", "aspect_south", "plan_curvature", "profile_curvature", "elevation_m"]
CLASS_NAMES = {0: "no recorded disturbance", 1: "revegetated scar", 2: "bare scar", 3: "canopy disturbance"}
SEEDS = {row["bootstrap"]: int(row["seed"]) for row in csv.DictReader(open(Path(__file__).with_name("seeds.csv"), encoding="utf-8"))}


# ------------------------------------------------------------------------------------------------------------------ tables
def _derive(d):
    d["slope_squared"] = d.slope_deg ** 2
    d["slope_from_20"] = d.slope_deg - 20
    # definitions that can be applied to both periods: scars of the inventory within 50 m, and canopy loss elsewhere
    d["inventory_scar"] = (d.scar_50m == 1).astype(int)
    d["canopy_elsewhere"] = ((d.canopy_loss == 1) & (d.scar_50m == 0)).astype(int)
    d["legacy_shared"] = ((d.inventory_scar == 1) | (d.canopy_elsewhere == 1)).astype(int)
    return d


def points_2018_2025(forest_types=("broadleaf",)):
    """Points of the 39 events of 2018-2025. Every row is one point in one event."""
    d = pd.read_csv(DATA / "points_2018_2025.csv.gz", low_memory=False)
    d = _derive(d[d.forest_type.isin(forest_types)].copy())
    for k, name in ((1, "revegetated"), (2, "bare"), (3, "canopy")):
        d[name] = (d.site_class == k).astype(int)
    d["legacy"] = (d.site_class > 0).astype(int)
    return d.reset_index(drop=True)


def points_2009_2017():
    """Points of the events of 2009-2017 (broadleaf forest)."""
    return _derive(pd.read_csv(DATA / "points_2009_2017.csv.gz", low_memory=False)).reset_index(drop=True)


def comparable(d):
    """Rows of the events that have at least one landslide and one random point."""
    g = d.groupby("event_id").landslide.agg(["sum", "size"])
    return d[d.event_id.isin(g[(g["sum"] > 0) & (g["sum"] < g["size"])].index)]


def set_classes(d, scar, bare):
    """Site classes with another search radius for the scars."""
    d = d.copy()
    c = np.where(bare == 1, 2, np.where(scar == 1, 1, 0))
    c = np.where((c == 0) & (d.canopy_loss == 1), 3, c)
    d["revegetated"], d["bare"], d["canopy"] = (c == 1).astype(int), (c == 2).astype(int), (c == 3).astype(int)
    d["legacy"] = (c > 0).astype(int)
    return d


# ------------------------------------------------------------------------------------------------------------------- model
def newton(X, y, event, weight, start, penalty=0.0, tol=1e-10, max_iter=100):
    """Logistic regression with one intercept per event and one weight per event. The rows are sorted by event and `start` holds the first
    row of every event. The intercepts are profiled out of Newton's method. `penalty` is a ridge penalty per coefficient (0 = none).
    Returns the coefficients, the intercepts and whether it converged."""
    w = weight[event]
    total = lambda v: np.add.reduceat(v, start, axis=0)
    n1, n = total(y), np.diff(np.r_[start, len(y)])
    a, b, k = np.log((n1 + 0.5) / (n - n1 + 0.5)), np.zeros(X.shape[1]), np.broadcast_to(penalty, X.shape[1])

    def loglik(b_, a_):
        e = X @ b_ + a_[event]
        return float(np.sum(w * (y * e - np.logaddexp(0, e))) - (k * b_ ** 2).sum() / 2)

    current = loglik(b, a)
    for _ in range(max_iter):
        p = expit(X @ b + a[event])
        v, r = w * p * (1 - p), w * (y - p)
        Xv = X * v[:, None]
        g_a, h_a, h_ab = total(r), total(v), total(Xv)
        m = h_ab / h_a[:, None]
        db = np.linalg.solve(X.T @ Xv + np.diag(k) - m.T @ h_ab, X.T @ r - k * b - m.T @ g_a)
        da = (g_a - h_ab @ db) / h_a
        step = 1.0
        while True:
            new = loglik(b + step * db, a + step * da)
            if new >= current - 1e-12 or step < 1e-6:
                break
            step /= 2
        b, a, current = b + step * db, a + step * da, new
        if max(np.abs(step * db).max(), np.abs(step * da).max()) < tol:
            return b, a, True
    return b, a, False


class EventLogit:
    """Odds of a landslide at a point against the random points of the same event, controlled for the covariates (terrain by default)."""

    def __init__(self, data, terms, covariates=TERRAIN, blocks=()):
        d = comparable(data)
        self.data, self.terms, self.covariates = d, list(terms) + list(blocks), list(covariates)
        # a weak penalty keeps the effects of blocks finite in which the landslides of an event are separated from its random points
        self.penalty = np.r_[np.zeros(len(self.covariates) + len(terms)), np.full(len(blocks), 1e-6)]
        code, self.events = pd.factorize(d.event_id)
        order = np.argsort(code, kind="stable")
        Z = d[self.covariates].to_numpy(float)
        if self.covariates:
            Z = (Z - Z.mean(0)) / Z.std(0)
        self.X = np.column_stack([Z, d[self.terms].to_numpy(float)])[order]
        self.y, self.event, self.order = d.landslide.to_numpy(float)[order], code[order], order
        self.size = np.bincount(self.event)
        T = self.X[:, len(self.covariates):]
        self.indicator = np.array([set(np.unique(T[:, j])) <= {0.0, 1.0} for j in range(len(self.terms))])
        self.in_landslides = np.array([np.bincount(self.event, T[:, j] * self.y, len(self.events)) for j in range(len(self.terms))]).T
        self.in_samples = np.array([np.bincount(self.event, T[:, j] * (1 - self.y), len(self.events)) for j in range(len(self.terms))]).T
        self.landslides = np.bincount(self.event, self.y, len(self.events))
        b, self.intercepts, ok = self.fit(np.ones(len(self.events)))
        assert ok, "the model did not converge"
        self.coef_all, self.coef = b, dict(zip(self.terms, b[len(self.covariates):]))
        self.boot = None

    def fit(self, weight):
        keep = weight > 0
        rows = keep[self.event]
        size = self.size[keep]
        return newton(self.X[rows], self.y[rows], np.repeat(np.arange(len(size)), size), weight[keep].astype(float), np.r_[0, np.cumsum(size)[:-1]], self.penalty)

    def bootstrap(self, name, n=None):
        """Events are drawn with replacement. A draw without a landslide or a random point in one of the classes has no finite odds ratio and is left out."""
        rng, K, out, rho = np.random.default_rng(SEEDS[name]), len(self.events), [], []
        for _ in range(N_BOOT if n is None else n):
            w = np.bincount(rng.integers(0, K, K), minlength=K)
            if ((w @ self.in_landslides == 0) | (w @ self.in_samples == 0))[self.indicator].any():
                continue
            try:
                b, _, ok = self.fit(w)
            except np.linalg.LinAlgError:
                continue
            if ok:
                out.append(b[len(self.covariates):])
                rho.append(w @ self.in_landslides / (w @ self.landslides))
        self.boot, self.boot_share = np.array(out), np.array(rho)
        return self

    def contrast(self, weights):
        """Odds ratio of a combination of terms, for example {"bare": 1, "revegetated": -1}, with its 95% interval."""
        value = math.exp(sum(w * self.coef[t] for t, w in weights.items()))
        if self.boot is None:
            return value, None
        return value, tuple(math.exp(v) for v in interval(sum(w * self.boot[:, self.terms.index(t)] for t, w in weights.items())))

    def odds_ratio(self, term):
        return self.contrast({term: 1})

    def attributable_fraction(self):
        """Share of the landslides attributable to the classes (Bruzzi et al. 1985)."""
        share = lambda r, b: (r * (1 - np.exp(-b))).sum(-1)
        value = float(share(self.in_landslides.sum(0) / self.landslides.sum(), np.array(list(self.coef.values()))))
        return value, None if self.boot is None else interval(share(self.boot_share, self.boot))

    def clustered(self, column="point_id"):
        """95% intervals of the odds ratios from standard errors clustered by point."""
        p, K = self.X.shape[1], len(self.events)
        D = np.column_stack([self.X, np.eye(K)[self.event]])
        q = expit(self.X @ self.coef_all + self.intercepts[self.event])
        H = np.linalg.inv(D.T @ (D * (q * (1 - q))[:, None]) + np.diag(np.r_[self.penalty, np.zeros(K)]))
        g = pd.factorize(self.data[column].to_numpy()[self.order])[0]
        G = g.max() + 1
        S = np.zeros((G, p + K))
        np.add.at(S, g, D * (self.y - q)[:, None])
        n, k = D.shape
        V = H @ (S.T @ S) @ H * G / (G - 1) * (n - 1) / (n - k)
        se = np.sqrt(np.diag(V))[len(self.covariates):p]
        return {t: (math.exp(self.coef[t] - 1.96 * s), math.exp(self.coef[t] + 1.96 * s)) for t, s in zip(self.terms, se)}


def interval(x):
    return tuple(float(v) for v in np.percentile(np.asarray(x, float), [2.5, 97.5]))


def percent(estimate):
    value, ci = estimate
    return 100 * value, None if ci is None else tuple(100 * v for v in ci)


def event_bootstrap(d, statistic, name, n=None):
    """95% interval of a statistic of the rows of d, events drawn with replacement."""
    rng = np.random.default_rng(SEEDS[name])
    code, events = pd.factorize(d.event_id)
    rows = [np.flatnonzero(code == k) for k in range(len(events))]
    out = [statistic(d.iloc[np.concatenate([rows[k] for k in rng.integers(0, len(rows), len(rows))])]) for _ in range(N_BOOT if n is None else n)]
    lo, hi = np.nanpercentile(np.array(out, float), [2.5, 97.5], axis=0)
    return (float(lo), float(hi)) if np.ndim(lo) == 0 else [(float(a), float(b)) for a, b in zip(lo, hi)]


# --------------------------------------------------------------------------------------------------------------- estimates
class Estimates:
    """Rows of results/estimates.csv."""

    def __init__(self, section):
        self.section, self.rows = section, []

    def add(self, quantity, value, ci=None, period="2018-2025", unit=""):
        low, high = (None, None) if ci is None else ci
        self.rows.append({"section": self.section, "period": period, "quantity": quantity, "unit": unit, "value": value, "low": low, "high": high})

    def model(self, m, labels, period="2018-2025", prefix="", clustered=False):
        """Odds ratios of the terms of a model. `labels` gives the text of every term that is written out."""
        ci = m.clustered() if clustered else {}
        for t, text in labels.items():
            v, c = m.odds_ratio(t)
            self.add(prefix + text, v, ci.get(t, c), period, "odds ratio")

    def frame(self):
        return pd.DataFrame(self.rows)
