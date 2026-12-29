"""Landslide susceptibility from terrain and from terrain and rainfall, 2018-2025: cross-validated scores and their quintiles for the points of all forest types."""
import numpy as np
import pandas as pd

from common import DATA, TERRAIN, Estimates
from scipy.special import expit
from scipy.stats import rankdata

SEED = 20260928


def logit(X, y):
    """Logistic regression with one intercept."""
    mean, sd = X.mean(0), X.std(0)
    D, b = np.column_stack([np.ones(len(y)), (X - mean) / sd]), np.zeros(X.shape[1] + 1)
    for _ in range(50):
        p = expit(D @ b)
        step = np.linalg.solve(D.T @ (D * (p * (1 - p))[:, None]), D.T @ (y - p))
        b += step
        if np.abs(step).max() < 1e-12:
            break
    return lambda Z: np.column_stack([np.ones(len(Z)), (Z - mean) / sd]) @ b


def auc(y, s):
    r, n1 = rankdata(s), y.sum()
    return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(y) - n1))


def main():
    d, E = pd.read_csv(DATA / "points_2018_2025.csv.gz", low_memory=False), Estimates("terrain susceptibility")
    d["slope_squared"], d["log_max24h"], d["log_total"] = d.slope_deg ** 2, np.log1p(d.rain_max24h_mm), np.log1p(d.rain_total_mm)
    block = np.floor(d.x / 20000).astype(int).astype(str) + "_" + np.floor(d.y / 20000).astype(int).astype(str)
    names = np.array(sorted(block.unique()))
    fold = block.map(dict(zip(names, np.random.default_rng(SEED).integers(0, 5, len(names))))).to_numpy()
    y = d.landslide.to_numpy()
    for column, covariates, text in (("terrain_quintile", TERRAIN, "terrain"), ("terrain_rain_quintile", TERRAIN + ["log_max24h", "log_total"], "terrain and rainfall")):
        X, s = d[covariates].to_numpy(float), np.empty(len(d))
        for f in range(5):
            s[fold == f] = logit(X[fold != f], y[fold != f])(X[fold == f])
        q = np.searchsorted(np.quantile(s[y == 0], [0.2, 0.4, 0.6, 0.8]), s, side="right") + 1
        E.add(f"area under the curve of the cross-validated scores, {text}", auc(y, s), unit="AUC")
        E.add(f"rows of the point table with another quintile, {text}", int((q != d[column]).sum()), unit="count")
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
