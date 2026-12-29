"""Prediction of the landslides of one period with a model of the other period: terrain alone, and terrain with the records of earlier landslides and canopy loss."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from sklearn.ensemble import RandomForestClassifier

from common import N_BOOT, SEEDS, TERRAIN, Estimates, comparable, interval, newton, points_2009_2017, points_2018_2025

MODELS = {"terrain": [], "scars": ["inventory_scar"], "canopy": ["canopy_elsewhere"], "both": ["inventory_scar", "canopy_elsewhere"], "landsat": ["canopy_loss"]}
TEXT = {"terrain": "terrain", "scars": "terrain and inventory scars", "both": "terrain, inventory scars and canopy disturbance", "landsat": "terrain and canopy loss detected by Landsat at any place"}
SHARES = (0.1, 0.2, 0.3)


class Transfer:
    """Models of the training period, applied to the events of the test period."""

    def __init__(self, train, test, models=MODELS):
        self.train, self.test = comparable(train).reset_index(drop=True), comparable(test).reset_index(drop=True)
        self.models = models
        mean, sd = self.train[TERRAIN].astype(float).mean().to_numpy(), self.train[TERRAIN].astype(float).std(ddof=0).to_numpy()
        design = lambda d, extra: np.column_stack([(d[TERRAIN].to_numpy(float) - mean) / sd, d[extra].to_numpy(float)])
        code, self.train_events = pd.factorize(self.train.event_id)
        order = np.argsort(code, kind="stable")
        self.size, self.y = np.bincount(code), self.train.landslide.to_numpy(float)[order]
        self.X = {k: design(self.train, v)[order] for k, v in models.items()}
        self.event = code[order]
        self.Z = {k: design(self.test, v) for k, v in models.items()}
        code, self.test_events = pd.factorize(self.test.event_id)
        y = self.test.landslide.to_numpy()
        self.a = [np.flatnonzero((code == k) & (y == 1)) for k in range(len(self.test_events))]
        self.b = [np.flatnonzero((code == k) & (y == 0)) for k in range(len(self.test_events))]
        self.n1, self.n0 = np.array([len(i) for i in self.a]), np.array([len(i) for i in self.b])
        self.pairs = (self.n1 * self.n0).astype(float)
        shared = np.column_stack([self.train[c].to_numpy(float)[order] for c in ("inventory_scar", "canopy_elsewhere")])
        self.counts = [np.array([np.bincount(self.event, shared[:, j] * v, len(self.size)) for j in range(2)]).T for v in (self.y, 1 - self.y)]

    def scores(self, name, weight=None):
        """Predicted susceptibility (without the intercept of the event) of the test points."""
        weight = np.ones(len(self.size)) if weight is None else weight
        keep = weight > 0
        rows, size = keep[self.event], self.size[keep]
        b, _, ok = newton(self.X[name][rows], self.y[rows], np.repeat(np.arange(len(size)), size), weight[keep].astype(float), np.r_[0, np.cumsum(size)[:-1]])
        if not ok:
            raise np.linalg.LinAlgError
        return self.Z[name] @ b

    def auc(self, s):
        """Area under the curve in every test event."""
        out = np.empty(len(self.a))
        for k, (i, j) in enumerate(zip(self.a, self.b)):
            r = rankdata(np.r_[s[i], s[j]])[:len(i)]
            out[k] = (r.sum() - len(i) * (len(i) + 1) / 2) / (len(i) * len(j))
        return out

    def rank(self, s):
        """Share of the random points of the same event with a higher score than the landslide (ties count half)."""
        out = []
        for i, j in zip(self.a, self.b):
            z, n = np.sort(s[j]), len(j)
            high, low = np.searchsorted(z, s[i], "right"), np.searchsorted(z, s[i], "left")
            out.append((n - high + 0.5 * (high - low)) / n)
        return out

    def draws(self, name, models, statistic):
        """Events of both periods drawn with replacement, models refitted in every draw."""
        rng, K, J = np.random.default_rng(SEEDS[name]), len(self.size), len(self.a)
        for _ in range(N_BOOT):
            w = np.bincount(rng.integers(0, K, K), minlength=K)
            if any((w @ c == 0).any() for c in self.counts):
                continue
            try:
                r = {k: statistic(self.scores(k, w)) for k in models}
            except np.linalg.LinAlgError:
                continue
            yield r, rng.integers(0, J, J)


def compare(E, t, period):
    """Area under the curve within the test events, averaged with the number of landslide-random point pairs of the event as weight."""
    A = {k: t.auc(t.scores(k)) for k in MODELS}
    mean = lambda a, i=slice(None): float(np.average(a[i], weights=t.pairs[i]))
    large = t.n1 >= 10
    keys = list(MODELS)
    G = np.array([[mean(r[k], i) for k in keys] + [(r["both"] - r["terrain"])[i[large[i]]].mean()] for r, i in t.draws(f"area under the curve, tested on {period}", keys, t.auc)])
    col = {k: G[:, j] for j, k in enumerate(keys)}
    add = lambda text, v, c=None, unit="AUC": E.add(text, v, None if c is None else interval(c), period=period, unit=unit)
    E.add("events of the training period", len(t.size), period=period, unit="count")
    E.add("events of the test period", len(t.a), period=period, unit="count")
    for k, text in TEXT.items():
        add(f"area under the curve, {text}", mean(A[k]), col[k])
    gain = lambda text, p, q: add(f"gain in the area under the curve, {text}", mean(A[p] - A[q]), col[p] - col[q])
    gain("inventory scars and canopy disturbance", "both", "terrain")
    gain("canopy loss detected by Landsat at any place", "landsat", "terrain")
    gain("canopy disturbance beyond terrain and inventory scars", "both", "scars")
    share = 100 * (col["landsat"] - col["terrain"]) / (col["both"] - col["terrain"])
    add("gain with Landsat canopy loss as a share of the gain with both records", 100 * mean(A["landsat"] - A["terrain"]) / mean(A["both"] - A["terrain"]), share, "%")
    d = A["both"] - A["terrain"]
    E.add("events with a higher area under the curve with both records", int((d > 0).sum()), period=period, unit="count")
    E.add("events with at least 10 landslides", int(large.sum()), period=period, unit="count")
    E.add("of these, with a higher area under the curve with both records", int((d[large] > 0).sum()), period=period, unit="count")
    add("gain in the area under the curve, both records, mean of the events with at least 10 landslides", float(d[large].mean()), G[:, -1])
    rest = np.arange(len(d)) != t.pairs.argmax()
    add("gain in the area under the curve, both records, without the largest test event", mean(d, rest))
    names = {"terrain": "terrain", "landsat": "terrain_landsat_loss", "scars": "terrain_scars", "both": "terrain_both_records"}
    return pd.DataFrame({"period": period, "event_id": t.test_events, "landslides": t.n1, "random_points": t.n0, **{f"auc_{v}": A[k] for k, v in names.items()}})


def highest_susceptibility(E, t, period):
    """Share of the landslides in the part of the affected forest with the highest predicted susceptibility."""
    keys = ["terrain", "both", "scars", "landsat"]
    P = {k: t.rank(t.scores(k)) for k in keys}
    G = {k: [] for k in keys}
    for r, i in t.draws(f"highest susceptibility, tested on {period}", keys, t.rank):
        for k in keys:
            G[k].append((np.concatenate([r[k][j] for j in i]) <= 0.1).mean())
    G, V = {k: np.array(v) for k, v in G.items()}, {k: (np.concatenate(P[k]) <= 0.1).mean() for k in keys}
    text = "landslides in the 10% of the forest area with the highest susceptibility"
    for k in ("terrain", "landsat", "scars", "both"):
        E.add(f"{text}, {TEXT[k]}", 100 * V[k], interval(100 * G[k]), period=period, unit="%")
    for p, q, s in (("both", "terrain", "both records against terrain"), ("landsat", "terrain", "Landsat canopy loss against terrain"), ("scars", "terrain", "inventory scars against terrain"), ("both", "scars", "canopy disturbance beyond terrain and inventory scars")):
        E.add(f"{text}, {s}", 100 * (V[p] - V[q]), interval(100 * (G[p] - G[q])), period=period, unit="percentage points")
    x = np.round(np.arange(0, 1.0001, 0.01), 2)
    curve = lambda k: [100 * (np.concatenate(P[k]) <= v).mean() for v in x]
    return pd.DataFrame({"period": period, "forest_area_percent": 100 * x, "landslides_percent_terrain": curve("terrain"), "landslides_percent_both_records": curve("both")})


def other_models(E, train, test, period):
    mean = lambda t, a: float(np.average(a, weights=t.pairs))
    for loss in (0.15, 0.20):
        x, y = train.copy(), test.copy()
        for d in (x, y):
            d["canopy_loss"] = ((d.canopy_loss == 1) & (d.canopy_loss_nbr >= loss)).astype(int)
            d["canopy_elsewhere"] = ((d.canopy_loss == 1) & (d.inventory_scar == 0)).astype(int)
        t = Transfer(x, y)
        base = t.auc(t.scores("terrain"))
        E.add(f"gain in the area under the curve, both records, canopy loss of {loss:.2f} or more", mean(t, t.auc(t.scores("both")) - base), period=period, unit="AUC")
        E.add(f"gain in the area under the curve, Landsat canopy loss of {loss:.2f} or more", mean(t, t.auc(t.scores("landsat")) - base), period=period, unit="AUC")
    if period == "2018-2025":
        t = Transfer(train[train.cutoff_date >= "2009-11-01"], test)
        E.add("gain in the area under the curve, both records, training without the events of 2009", mean(t, t.auc(t.scores("both")) - t.auc(t.scores("terrain"))), period=period, unit="AUC")
    # random forest in place of the logistic model; the random points of an event weigh as much as its landslides
    t, columns, s = Transfer(train, test), [c for c in TERRAIN if c != "slope_squared"], {}
    g = t.train.groupby("event_id").landslide.agg(["sum", "size"])
    w = np.where(t.train.landslide == 1, 1.0, t.train.event_id.map(g["sum"] / (g["size"] - g["sum"])))
    for k, extra in (("terrain", []), ("both", MODELS["both"])):
        f = RandomForestClassifier(n_estimators=500, min_samples_leaf=50, max_features="sqrt", random_state=1, n_jobs=-1)
        f.fit(t.train[columns + extra].to_numpy(float), t.train.landslide, sample_weight=w)
        s[k] = t.auc(f.predict_proba(t.test[columns + extra].to_numpy(float))[:, 1])
    E.add("gain in the area under the curve, both records, random forest", mean(t, s["both"] - s["terrain"]), period=period, unit="AUC")


def main():
    late, early, E, events, curves = points_2018_2025(), points_2009_2017(), Estimates("prediction of the other period"), [], []
    for train, test, period in ((early, late, "2018-2025"), (late, early, "2009-2017")):
        t = Transfer(train, test)
        events.append(compare(E, t, period))
        curves.append(highest_susceptibility(E, t, period))
        other_models(E, train, test, period)
        d = comparable(test)
        for v, who in ((1, "landslides"), (0, "random points")):
            q = d[(d.landslide == v)]
            E.add(f"{who} with a canopy loss detected by Landsat", 100 * q.canopy_loss.mean(), period=period, unit="%")
            E.add(f"{who} with a canopy loss, share on or within 50 m of an inventory scar", 100 * q[q.canopy_loss == 1].inventory_scar.mean(), period=period, unit="%")
    E.tables = {"auc_by_event.csv": pd.concat(events), "landslides_by_ranked_area.csv": pd.concat(curves)}
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
