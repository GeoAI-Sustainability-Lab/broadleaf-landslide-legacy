"""LandTrendr segments of the yearly Landsat NBR at the points of 2018-2025 (Google Earth Engine). Writes landtrendr_segments.csv.gz to the current folder.

Needs the packages earthengine-api and pyproj, an account for Earth Engine (run `earthengine authenticate` once) and the name of an Earth Engine
project in the environment variable EE_PROJECT. The table in data/ was made in this way, so this script is only needed for other points or years.
"""
import os

import ee
import pandas as pd
from pyproj import Transformer

from common import DATA

REGION = [119.9, 21.8, 122.1, 25.4]
FIRST_YEAR, MONTHS, BATCH = 1988, (4, 10), 400
SENSORS = [("LANDSAT/LT05/C02/T1_L2", "SR_B4", "SR_B7"), ("LANDSAT/LE07/C02/T1_L2", "SR_B4", "SR_B7"), ("LANDSAT/LC08/C02/T1_L2", "SR_B5", "SR_B7"), ("LANDSAT/LC09/C02/T1_L2", "SR_B5", "SR_B7")]
PARAMETERS = dict(maxSegments=6, spikeThreshold=0.9, vertexCountOvershoot=3, preventOneYearRecovery=True, recoveryThreshold=0.25, pvalThreshold=0.05, bestModelProportion=0.75, minObservationsNeeded=6)


def nbr(image, nir, swir):
    """NBR of the clear pixels: no dilated cloud, cirrus, cloud, cloud shadow, snow or water, and valid reflectance."""
    qa = image.select("QA_PIXEL")
    clear = ee.Image(1)
    for bit in (1, 2, 3, 4, 5, 7):
        clear = clear.And(qa.bitwiseAnd(1 << bit).eq(0))
    r = image.select([nir, swir]).multiply(0.0000275).add(-0.2)
    valid = r.gt(0).And(r.lt(1)).reduce(ee.Reducer.min())
    return r.normalizedDifference([nir, swir]).rename("NBR").updateMask(clear.And(valid))


def year(y, region):
    """Median of April to October. LandTrendr looks for increases, so the sign is changed."""
    c = None
    for name, nir, swir in SENSORS:
        s = ee.ImageCollection(name).filterBounds(region).filter(ee.Filter.calendarRange(y, y, "year")).filter(ee.Filter.calendarRange(*MONTHS, "month"))
        s = s.map(lambda i, a=nir, b=swir: nbr(i, a, b))
        c = s if c is None else c.merge(s)
    return c.median().multiply(-1000).toFloat().rename("NBR").set("system:time_start", ee.Date.fromYMD(y, 7, 1).millis())


def segments(point_id, cutoff_year, array, rmse):
    """Segments between the vertices of the fit. The rows of the array are year, source value, fitted value and vertex."""
    v = [k for k, flag in enumerate(array[3]) if flag == 1]
    return [{"point_id": point_id, "cutoff_year": cutoff_year, "start_year": int(array[0][i]), "end_year": int(array[0][j]), "start_nbr": round(array[2][i] / -1000, 5), "end_nbr": round(array[2][j] / -1000, 5), "rmse_nbr": round(rmse / 1000, 5)} for i, j in zip(v[:-1], v[1:])]


def main():
    ee.Initialize(project=os.environ["EE_PROJECT"])
    region, to_degrees = ee.Geometry.Rectangle(REGION), Transformer.from_crs(3826, 4326, always_xy=True)
    p = pd.read_csv(DATA / "points_2018_2025.csv.gz", usecols=["point_id", "x", "y", "cutoff_date"])
    p["cutoff_year"] = p.cutoff_date.str[:4].astype(int)
    out = []
    for cutoff_year, g in p.drop_duplicates(["point_id", "cutoff_year"]).groupby("cutoff_year"):
        series = ee.ImageCollection([year(y, region) for y in range(FIRST_YEAR, cutoff_year)])
        fit = ee.Algorithms.TemporalSegmentation.LandTrendr(timeSeries=series, **PARAMETERS)
        for k in range(0, len(g), BATCH):
            points = ee.FeatureCollection([ee.Feature(ee.Geometry.Point(to_degrees.transform(r.x, r.y)), {"point_id": r.point_id}) for r in g.iloc[k:k + BATCH].itertuples()])
            for f in fit.sampleRegions(collection=points, scale=30, geometries=False, tileScale=4).getInfo()["features"]:
                q = f["properties"]
                if q.get("LandTrendr") is not None:
                    out += segments(q["point_id"], cutoff_year, q["LandTrendr"], q["rmse"])
            print(cutoff_year, min(k + BATCH, len(g)), "of", len(g), flush=True)
    pd.DataFrame(out).to_csv("landtrendr_segments.csv.gz", index=False)


if __name__ == "__main__":
    main()
