"""Tests with known answers and with the included Central Europe extract (no download needed)."""

import sys
from pathlib import Path

import geopandas as gpd
import numpy as np
import pytest
from shapely.geometry import Point

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from src import data_processing as dp  # noqa: E402
from src import plotting  # noqa: E402
from src.filtering import filter_by_indicator, filter_by_quality, filter_by_region  # noqa: E402
from src.orientation_stats import (axial_mean, azimuth_to_compass, bootstrap_axial_mean_ci,  # noqa: E402
                                   gridded_axial_means, orientation_similarity_by_distance,
                                   rayleigh_test_axial, spatial_block_bootstrap)


@pytest.fixture(scope="module")
def records():
    return dp.to_geodataframe(dp.load_included_extract())


def axial_diff(a, b):
    return abs((a - b + 90) % 180 - 90)


# ---------------------------------------------------------------- axial statistics
@pytest.mark.parametrize("azimuths, expected", [([170, 10], 0), ([0, 180, 0], 0), ([80, 100], 90),
                                                ([30, 40, 50], 40)])
def test_axial_mean_known_answers(azimuths, expected):
    assert axial_diff(axial_mean(azimuths)["mean_deg"], expected) < 1e-6


@pytest.mark.parametrize("azimuths", [[0, 90], [0, 60, 120], [0, 45, 90, 135]])
def test_mean_is_undefined_when_orientations_cancel(azimuths):
    r = axial_mean(azimuths)
    assert r["R"] == 0 and np.isnan(r["mean_deg"])
    assert azimuth_to_compass(r["mean_deg"]) == "n/a"


def test_axial_mean_of_no_data():
    assert axial_mean([np.nan])["n"] == 0


def test_rotation_moves_the_mean_and_keeps_R():
    a = np.random.default_rng(0).normal(20, 15, 200)
    m0, m1 = axial_mean(a), axial_mean((a + 170) % 180)
    assert axial_diff(m1["mean_deg"], m0["mean_deg"] + 170) < 1e-6
    assert m1["R"] == pytest.approx(m0["R"])


def test_rayleigh():
    rng = np.random.default_rng(1)
    assert rayleigh_test_axial(rng.normal(30, 10, 50))["p_value"] < 1e-6
    assert rayleigh_test_axial(np.linspace(0, 180, 60, endpoint=False))["p_value"] > 0.9


# ---------------------------------------------------------------- spatial dependence
def clustered(rng, n_clusters=40, per_cluster=20):
    """Every cluster has its own orientation; the records inside it are nearly copies."""
    lon, lat = rng.uniform(5, 15, n_clusters), rng.uniform(46, 55, n_clusters)
    azi = rng.normal(150, 25, n_clusters)
    rep = lambda v, s: (np.repeat(v, per_cluster) + rng.normal(0, s, n_clusters * per_cluster))  # noqa: E731
    return rep(azi, 2) % 180, rep(lon, 0.02), rep(lat, 0.02)


def test_block_bootstrap_has_better_coverage_for_clustered_records():
    rng = np.random.default_rng(2)
    hits = {"independent": 0, "blocks": 0}
    n = 60
    for _ in range(n):
        a, lon, lat = clustered(rng)
        lo, hi = bootstrap_axial_mean_ci(a, n_boot=200)
        hits["independent"] += (150 - lo) % 180 <= (hi - lo) % 180
        b = spatial_block_bootstrap(a, lon, lat, 50, n_boot=400)
        hits["blocks"] += (150 - b["ci95_low"]) % 180 <= b["ci95_width"]
    assert hits["independent"] / n < 0.6
    assert hits["blocks"] / n > 0.85


def test_similarity_falls_with_distance_for_clustered_records():
    t = orientation_similarity_by_distance(*clustered(np.random.default_rng(3)), (0, 20, 400))
    assert t.similarity[0] > 0.95 > t.similarity[1] + 0.2


# ---------------------------------------------------------------- data and filters
def test_cleaning_handles_missing_orientation_and_coordinates():
    raw = dp.load_included_extract().head(4)[["ID", "LAT", "LON", "TYPE", "QUALITY", "REGIME",
                                              "COUNTRY", "LOCALITY", "DEPTH"]].copy()
    raw["AZI"] = [999, 180, 45, 200]
    raw.loc[raw.index[2], "LAT"] = np.nan
    out, log = dp.clean_wsm_data(raw)
    assert log["n_missing_coordinates"] == 1 and log["n_azi_999_no_orientation"] == 1
    assert log["n_azi_out_of_range"] == 1
    assert out["AZI"].isna().tolist() == [True, False, True] and out["AZI"][1] == 0


def test_included_extract_gives_the_documented_counts(records):
    ac = filter_by_quality(records, "C")
    assert (len(records), len(ac)) == (2216, 1019)
    de = filter_by_region(records, "Germany")
    assert (len(de), len(filter_by_quality(de, "C"))) == (791, 297)
    assert axial_mean(ac["AZI"])["mean_deg"] == pytest.approx(154.9, abs=0.05)
    assert set(filter_by_indicator(ac, "FM*")["TYPE"]) == {"FMS", "FMF", "FMA"} & set(ac["TYPE"])


def test_cells_without_a_clear_orientation_are_marked(records):
    g = gridded_axial_means(filter_by_quality(records, "C"))
    assert len(g) == 52 and 5 < (g["rayleigh_p"] >= 0.05).sum() < 20


@pytest.mark.parametrize("azimuth", [0, 45, 90, 135])
def test_map_symbols_point_along_the_azimuth(azimuth):
    """End points are projected, so the azimuth holds even far from the central meridian (10 E)."""
    p = gpd.GeoDataFrame({"LON": [2.5, 10, 19.5], "LAT": [46, 50, 55], "AZI": float(azimuth),
                          "QUALITY": "A"}, geometry=[Point(0, 0)] * 3, crs=4326)
    seg = plotting.shmax_segments(p)
    back = gpd.points_from_xy(seg[:, :, 0].ravel(), seg[:, :, 1].ravel(), crs=3035)
    back = gpd.GeoSeries(back).to_crs(4326)
    az, _, _ = plotting.GEOD.inv(back.x[0::2], back.y[0::2], back.x[1::2], back.y[1::2])
    assert max(axial_diff(v, azimuth) for v in np.atleast_1d(az)) < 0.5


# ---------------------------------------------------------------- download and app
def test_missing_file_triggers_the_download_and_a_bad_file_is_not_kept(tmp_path, monkeypatch):
    calls = []

    def fake(url, target):
        calls.append(url)
        Path(target).write_text("not the database")

    monkeypatch.setattr(dp.urllib.request, "urlretrieve", fake)
    with pytest.raises(RuntimeError, match="doi.org/10.5880/WSM.2025.001"):
        dp.load_wsm_data(tmp_path / "WSM_Database_2025.csv")
    assert calls == [dp.WSM_URL] and list(tmp_path.iterdir()) == []


def test_streamlit_app_runs_from_a_fresh_clone():
    testing = pytest.importorskip("streamlit.testing.v1")
    app = testing.AppTest.from_file(str(ROOT / "app" / "streamlit_app.py"), default_timeout=120).run()
    assert not app.exception
    assert [m.value for m in app.metric][:2] == ["2216", "1019"]
    app.selectbox[0].set_value("Germany").run()
    assert not app.exception and app.metric[1].value == "297"
