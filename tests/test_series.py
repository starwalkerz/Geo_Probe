"""
Offline tests for the geo-probe series primitive.

Network and raster surfaces are mocked. Numeric assertions use synthetic
arrays. Skip the numpy-dependent tests on environments without numpy.
"""

from __future__ import annotations

import sys
import types

import pytest

import geo_probe
from geo_probe import (
    GeoCoordinate,
    GeoProbeInputError,
    _export_aligned_tensor,
    _select_scene_series,
    build_geo_series,
)


def _ensure_rasterio_stub() -> None:
    """Ensure `import rasterio` succeeds even when rasterio is absent.

    The series builder checks `import rasterio` only to fail-fast. In tests
    we stub it so the function proceeds to the (mocked) STAC path.
    """
    if "rasterio" not in sys.modules:
        sys.modules["rasterio"] = types.ModuleType("rasterio")


def _mk_feature(date: str, cloud: float = 5.0, sid: str = "") -> dict:
    return {
        "id": sid or f"S2_{date}",
        "properties": {
            "datetime": f"{date}T10:00:00Z",
            "eo:cloud_cover": cloud,
        },
        "assets": {},
    }


# --------------------------------------------------------------------------
# Scene selection
# --------------------------------------------------------------------------


def test_select_scene_series_recent_dedup():
    features = [
        _mk_feature("2025-01-01", 10),
        _mk_feature("2025-01-03", 5),   # within 5 days of Jan-01 → deduped
        _mk_feature("2025-01-08", 15),
        _mk_feature("2025-01-15", 3),
    ]
    selected = _select_scene_series(
        features, max_scenes=10, min_days_between=5, temporal_mode="recent"
    )
    dates = [s["properties"]["datetime"][:10] for s in selected]
    assert dates[0] == "2025-01-15"
    assert "2025-01-03" not in dates
    assert len(selected) == 3


def test_select_scene_series_even_stratified():
    features = [
        _mk_feature(f"2025-01-{d:02d}", cloud=5) for d in range(1, 31, 3)
    ]
    selected = _select_scene_series(
        features, max_scenes=4, min_days_between=0, temporal_mode="even"
    )
    assert 1 <= len(selected) <= 4


def test_build_geo_series_rejects_bad_mode():
    with pytest.raises(GeoProbeInputError):
        build_geo_series(GeoCoordinate(0, 0), temporal_mode="peak_ndvi")


def test_build_geo_series_rejects_bad_tensor_format():
    with pytest.raises(GeoProbeInputError):
        build_geo_series(GeoCoordinate(0, 0), tensor_format="pickle")


# --------------------------------------------------------------------------
# No-scenes / dependency-missing paths
# --------------------------------------------------------------------------


def test_build_geo_series_no_candidates(monkeypatch):
    pytest.importorskip("numpy")
    _ensure_rasterio_stub()
    monkeypatch.setattr(
        geo_probe, "_fetch_stac_candidates",
        lambda *a, **kw: {"features": []},
    )
    result = build_geo_series(GeoCoordinate(0, 0), lookback_days=30)
    assert result["schema"] == "geo-probe.series"
    assert result["status"] == "no_scenes_found"
    assert result["scenes"] == []


def test_build_geo_series_reference_grid_failure(monkeypatch):
    pytest.importorskip("numpy")
    _ensure_rasterio_stub()
    monkeypatch.setattr(
        geo_probe, "_fetch_stac_candidates",
        lambda *a, **kw: {"features": [_mk_feature("2025-01-01")]},
    )
    # Scene has no `nir` asset → reference grid cannot be established
    result = build_geo_series(GeoCoordinate(0, 0), lookback_days=30)
    assert result["status"] == "reference_grid_failed"
    assert result["scenes"] == []


# --------------------------------------------------------------------------
# Tensor export shapes
# --------------------------------------------------------------------------


def test_export_aligned_tensor_numpy_shape():
    np = pytest.importorskip("numpy")
    H, W = 4, 4
    clear = np.ones((H, W), dtype=bool)
    ndvi = np.full((H, W), 0.6, dtype=np.float64)
    computed = [
        {"status": "ok", "ndvi_2d": ndvi, "ndmi_2d": ndvi * 0.2,
         "ndre_2d": ndvi * 0.4, "clear_mask": clear},
        {"status": "ok", "ndvi_2d": ndvi * 1.1, "ndmi_2d": ndvi * 0.2,
         "ndre_2d": ndvi * 0.4, "clear_mask": clear},
    ]
    meta = [
        {"scene_id": "A", "scene_datetime": "2025-01-01T10:00:00Z"},
        {"scene_id": "B", "scene_datetime": "2025-01-15T10:00:00Z"},
    ]
    out = _export_aligned_tensor(computed, meta, tensor_format="numpy")
    assert out["status"] == "ok"
    assert out["n_scenes"] == 2
    assert out["arrays"]["ndvi"]["shape"] == [2, H, W]
    assert out["arrays"]["clear_mask"]["dtype"] == "bool"
    assert isinstance(out["arrays"]["ndvi"]["data"], np.ndarray)


def test_export_aligned_tensor_base64_roundtrip():
    np = pytest.importorskip("numpy")
    import base64
    import io
    H, W = 3, 3
    clear = np.ones((H, W), dtype=bool)
    ndvi = np.full((H, W), 0.5, dtype=np.float64)
    computed = [{"status": "ok", "ndvi_2d": ndvi, "ndmi_2d": ndvi,
                 "ndre_2d": ndvi, "clear_mask": clear}]
    meta = [{"scene_id": "A", "scene_datetime": "2025-01-01T10:00:00Z"}]
    out = _export_aligned_tensor(computed, meta, tensor_format="base64")
    b64 = out["arrays"]["ndvi"]["data"]
    arr = np.load(io.BytesIO(base64.b64decode(b64)))
    assert arr.shape == (1, H, W)
    assert np.allclose(arr, 0.5)


def test_export_aligned_tensor_no_valid_scenes():
    out = _export_aligned_tensor([None, None], [], tensor_format="numpy")
    assert out["status"] == "no_valid_scenes"