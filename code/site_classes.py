"""Rebuilds the site classes of the points of 2018-2025 from the records before the cutoff date of every event and compares them with the point table."""
import numpy as np
import pandas as pd

from common import DATA, Estimates


def rebuild():
    d = pd.read_csv(DATA / "points_2018_2025.csv.gz", low_memory=False)
    key = d[["point_id", "event_id", "cutoff_date"]].assign(cutoff_year=lambda q: q.cutoff_date.str[:4].astype(int))
    out = key.copy()

    def join(records, name, columns):
        """Summary of the records of every row, 0 or missing where there is none."""
        g = records.groupby(["point_id", "event_id"]).agg(**columns)
        r = key.join(g, on=["point_id", "event_id"])
        for c in columns:
            out[f"{name}{c}"] = r[c].to_numpy()

    # scars of the inventory: the image after the failure is not later than the cutoff date; the polygon of the landslide itself does not count
    s = pd.read_csv(DATA / "inventory_scars_within_100m.csv.gz").merge(key, on="point_id")
    s = s[(s.point_id != "L" + s.inventory_year.astype(str) + "_" + s.record.astype(str)) & (s.post_event_image <= s.cutoff_date)]
    s["age"] = (pd.to_datetime(s.cutoff_date) - pd.to_datetime(s.post_event_image)).dt.days / 365.25
    columns = {"_years": ("age", "min"), "_last": ("post_event_image", "max"), "_first": ("post_event_image", "min")}
    for name, q in (("scar_inside", s[s.inside == 1]), ("scar_50m", s[s.distance_m <= 50]), ("scar_100m", s)):
        join(q, name, columns)
        out[name] = out[f"{name}_years"].notna().astype(int)
    # bare ground of the annual maps: map of the cutoff year or the year before, image not later than the cutoff date
    a = pd.read_csv(DATA / "annual_map_bare_ground_within_50m.csv.gz").merge(key, on="point_id")
    a = a[a.image_date <= a.cutoff_date]
    recent = a[a.map_year >= a.cutoff_year - 1]
    for name, q in (("bare_inside", recent[recent.inside == 1]), ("bare_50m", recent), ("bare_any_year", a[a.inside == 1])):
        join(q, name, {"_n": ("map_year", "size")})
        out[name] = out[f"{name}_n"].notna().astype(int)
    # canopy loss: last segment with a fall of the NBR of 0.10 or more within three years
    t = pd.read_csv(DATA / "landtrendr_segments.csv.gz").sort_values(["point_id", "cutoff_year", "end_year"])
    t["loss"] = t.start_nbr - t.end_nbr
    last = t.groupby(["point_id", "cutoff_year"]).end_nbr.last().rename("nbr_last")
    q = t[(t.loss >= 0.1 - 1e-9) & (t.end_year - t.start_year <= 3)].groupby(["point_id", "cutoff_year"]).last()
    r = key.join(q[["end_year", "loss", "start_nbr", "end_nbr"]], on=["point_id", "cutoff_year"]).join(last, on=["point_id", "cutoff_year"])
    out["canopy_loss"], out["canopy_loss_year"], out["canopy_loss_nbr"] = r.end_year.notna().astype(int), r.end_year, r.loss
    out["canopy_loss_years"], out["canopy_recovery_ratio"] = r.cutoff_year - r.end_year, (r.nbr_last - r.end_nbr) / r.loss
    out["site_class"] = np.select([out.bare_50m == 1, out.scar_50m == 1, out.canopy_loss == 1], [2, 1, 3], 0)
    return d, out


def main():
    E, (d, out) = Estimates("site classes rebuilt from the records"), rebuild()
    for c in ("scar_inside", "scar_50m", "scar_100m", "scar_inside_years", "scar_50m_years", "scar_inside_last", "scar_inside_first", "scar_50m_last", "scar_50m_first", "bare_inside", "bare_50m", "bare_any_year",
              "canopy_loss", "canopy_loss_year", "canopy_loss_nbr", "canopy_loss_years", "canopy_recovery_ratio", "site_class"):
        a, b = d[c], out[c]
        same = (np.isclose(a.astype(float), b.astype(float), atol=2e-3 if c == "canopy_recovery_ratio" else 2e-5, equal_nan=True)) if a.dtype.kind in "if" else (a.fillna("") == b.fillna("")).to_numpy()
        E.add(f"rows of the point table with another value of {c}", int((~same).sum()), unit="count")
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
