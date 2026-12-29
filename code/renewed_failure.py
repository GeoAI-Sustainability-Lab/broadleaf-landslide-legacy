"""Position of new landslides relative to earlier failed ground, their size, and canopy disturbance on earlier bare ground."""
import pandas as pd

from common import DATA, Estimates, EventLogit, event_bootstrap, percent, points_2009_2017, points_2018_2025

NOT_BARE = "canopy disturbance never mapped as bare"


def position(E, g, who, period):
    """Overlap = share of the new landslide on ground that had failed or was bare before the event. Direction = angle between the downslope direction
    and the line from the overlapping part (or the nearest earlier ground) to the new part: 135 degrees or more is upslope, 45 or less downslope."""
    add = lambda text, r, unit="%": E.add(f"{who}, {text}", *percent(r), period=period, unit=unit)
    boot = lambda q, f, name: (f(q), event_bootstrap(q, f, f"{who}, {name}"))
    E.add(f"{who}, new landslides", len(g), period=period, unit="count")
    add("new landslides that overlap earlier failed ground", boot(g, lambda q: (q.overlap_share > 0).mean(), "overlap"))
    three = lambda q: [(q.overlap_share <= 0).mean(), ((q.overlap_share > 0) & (q.overlap_share < 0.5)).mean(), (q.overlap_share >= 0.5).mean()]
    for text, v, ci in zip(("no overlap", "less than half on earlier failed ground", "half or more on earlier failed ground"), *boot(g, three, "overlap in three classes")):
        add(text, (v, ci))
    add("10 to 90% on earlier failed ground", boot(g, lambda q: ((q.overlap_share >= 0.1) & (q.overlap_share <= 0.9)).mean(), "overlap of 10 to 90 percent"))
    new = lambda q: 1 - (q.overlap_share * q.area_m2).sum() / q.area_m2.sum()
    add("share of the new landslide area outside earlier failed ground", (new(g), None))
    add("share of the new landslide area outside earlier failed ground, without the largest landslide", (new(g.drop(index=g.area_m2.idxmax())), None))
    e = g[(g.overlap_share < 0.5) & g.new_ground_angle_deg.notna()]
    direction = lambda q, w=None: [float(m.mean() if w is None else w[m].sum() / w.sum()) for m in (q.new_ground_angle_deg >= 135, (q.new_ground_angle_deg > 45) & (q.new_ground_angle_deg < 135), q.new_ground_angle_deg <= 45)]
    sides = ("upslope", "sideways", "downslope")
    E.add(f"{who}, new landslides with a direction (less than half on earlier failed ground)", len(e), period=period, unit="count")
    for text, v, ci in zip(sides, *boot(e, direction, "direction")):
        add(f"new ground {text}, by number", (v, ci))
    z = e[e.overlap_share > 0]
    E.add(f"{who}, new landslides with a direction and some overlap", len(z), period=period, unit="count")
    for text, v, ci in zip(sides, *boot(z, direction, "direction, overlapping only")):
        add(f"new ground {text}, by number, some overlap", (v, ci))
    area = e.area_m2 * (1 - e.overlap_share)
    for text, v in zip(sides, direction(e, area)):
        add(f"new ground {text}, by area", (v, None))
    e = e.drop(index=g.area_m2.idxmax(), errors="ignore")
    add("new ground downslope, by area, without the largest landslide", (direction(e, area[e.index])[2], None))


def size(E, c, scar, none, groups, name, period):
    for text, m in groups.items():
        E.add(f"median landslide area, {text}", c[m].area_m2.median() / 1e4, period=period, unit="ha")
    ratio = lambda q: q.area_m2[q[scar] == 1].median() / q.area_m2[q[none] == 1].median()
    E.add("median landslide area, scars against no recorded disturbance", ratio(c), event_bootstrap(c, ratio, name), period=period, unit="ratio")


def main():
    late, early, E = points_2018_2025(), points_2009_2017(), Estimates("renewed failure")
    new = ["area_m2", "overlap_share", "new_ground_angle_deg"]
    c = late[late.landslide == 1].merge(pd.read_csv(DATA / "landslide_geometry_2018_2025.csv")[["point_id", "overlap_bare_ground_any_year_share"] + new], on="point_id")
    r = early[early.landslide == 1].merge(pd.read_csv(DATA / "landslide_geometry_2009_2017.csv")[["point_id"] + new], on="point_id")
    c["scar"], c["none"] = ((c.revegetated == 1) | (c.bare == 1)).astype(int), (c.site_class == 0).astype(int)
    r["none"] = 1 - r.legacy_shared
    position(E, c[c.revegetated == 1], "revegetated scar", "2018-2025")
    position(E, c[c.bare == 1], "bare scar", "2018-2025")
    position(E, r[r.inventory_scar == 1], "inventory scar", "2009-2017")
    size(E, c, "scar", "none", {"revegetated scar": c.revegetated == 1, "bare scar": c.bare == 1, "revegetated and bare scars": c.scar == 1, "canopy disturbance": c.canopy == 1, "no recorded disturbance": c.none == 1}, "landslide size, 2018-2025", "2018-2025")
    size(E, r, "inventory_scar", "none", {"inventory scar": r.inventory_scar == 1, "no recorded disturbance": r.none == 1}, "landslide size, 2009-2017", "2009-2017")
    earlier = lambda q: (q.overlap_bare_ground_any_year_share > 0).mean()
    a, b = c[(c.canopy == 1) & c.canopy_loss_year.between(2016, 2019)], c[c.none == 1]
    E.add("landslides after a canopy loss of 2016-2019 outside the scars", len(a), unit="count")
    E.add("of these, new landslide overlaps bare ground of an earlier annual map", *percent((earlier(a), event_bootstrap(a, earlier, "earlier bare ground, canopy disturbance"))), unit="%")
    E.add("no recorded disturbance, new landslide overlaps bare ground of an earlier annual map", *percent((earlier(b), event_bootstrap(b, earlier, "earlier bare ground, no recorded disturbance"))), unit="%")
    E.add("canopy disturbance, new landslide overlaps bare ground of an earlier annual map", *percent((earlier(c[c.canopy == 1]), None)), unit="%")
    was_bare = (late.canopy == 1) & (late.bare_any_year == 1)
    E.add("canopy disturbance, landslides at points once mapped as bare", int((was_bare & (late.landslide == 1)).sum()), unit="count")
    E.add("canopy disturbance, rows of random points once mapped as bare", int((was_bare & (late.landslide == 0)).sum()), unit="count")
    E.add("canopy disturbance, points once mapped as bare left out", *EventLogit(late[~was_bare], ["revegetated", "bare", "canopy"]).bootstrap(NOT_BARE).odds_ratio("canopy"), unit="odds ratio")
    return E


if __name__ == "__main__":
    print(main().frame().to_string())
