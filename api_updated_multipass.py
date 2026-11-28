"""
JANUS Geo Probe local HTTP bridge.

Place this file at repo root beside geo_probe.py.
Run from the repository root:
    python -m geo_probe_api --host 127.0.0.1 --port 8765

Endpoints
---------
GET  /health                 — liveness + capability report
POST /api/probe              — single-date snapshot
POST /api/probe?schema=janus — snapshot translated to the legacy JANUS schema
POST /api/series             — pixel-aligned multi-date series with optional
                               base64-encoded .npy tensor export

Optional enrichment can be attached through:
    GEO_PROBE_ENRICHER=your_package.module:enrich
(legacy JANUS_GEO_PROBE_ENRICHER is also honoured)

An enricher is called as:
    enrich(coord=coord, result=snapshot, request=payload) -> dict | None

Keep model weights and provider credentials on the Python side; never send
API keys to the browser.
"""

from __future__ import annotations

import argparse
import importlib
import json
import logging
import math
import os
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from typing import Any
from urllib.parse import parse_qs, urlparse

from geo_probe import (
    SERIES_SCHEMA_NAME,
    SCHEMA_NAME,
    SCHEMA_VERSION,
    GeoCoordinate,
    GeoProbeInputError,
    build_geo_series,
    build_geo_snapshot,
)

LOG = logging.getLogger("geo_probe.api")
ALLOWED_ORIGINS = {
    "https://browser.dataspace.copernicus.eu",
    "https://dataspace.copernicus.eu",
    "http://localhost:3000",
    "http://127.0.0.1:3000",
    "http://localhost:5173",
    "http://127.0.0.1:5173",
}
_extra = os.environ.get("GEO_PROBE_ALLOWED_ORIGINS", "")
for _o in _extra.split(","):
    _o = _o.strip()
    if _o:
        ALLOWED_ORIGINS.add(_o)

MAX_BODY_BYTES = 1_000_000


def load_enricher():
    spec = (
        os.environ.get("GEO_PROBE_ENRICHER")
        or os.environ.get("JANUS_GEO_PROBE_ENRICHER")
        or ""
    ).strip()
    if not spec:
        return None
    if ":" not in spec:
        raise RuntimeError("Enricher must be specified as module:function")
    module_name, function_name = spec.split(":", 1)
    module = importlib.import_module(module_name)
    fn = getattr(module, function_name)
    if not callable(fn):
        raise RuntimeError(f"Configured enricher is not callable: {spec}")
    LOG.info("Loaded optional enrichment hook: %s", spec)
    return fn


ENRICHER = load_enricher()


def _try_load_janus_adapter():
    for modpath in (
        "integrations.janus",
        "geo_probe.integrations.janus",
        "janus.geo_probe.integrations.janus",
    ):
        try:
            mod = importlib.import_module(modpath)
            fn = getattr(mod, "to_janus_external_data", None)
            if fn is not None:
                return fn
        except ImportError:
            continue
    return None


JANUS_ADAPTER = _try_load_janus_adapter()


class LocalBridge(ThreadingHTTPServer):
    daemon_threads = True
    allow_reuse_address = True


class Handler(BaseHTTPRequestHandler):
    server_version = "GeoProbe-Bridge/1.0"

    def log_message(self, fmt, *args):
        LOG.info("%s - %s", self.address_string(), fmt % args)

    def _json(self, status: int, payload: dict[str, Any]):
        raw = json.dumps(payload, ensure_ascii=False, allow_nan=False).encode("utf-8")
        self.send_response(status)
        self.send_header("Content-Type", "application/json; charset=utf-8")
        self.send_header("Content-Length", str(len(raw)))
        self.send_header("Cache-Control", "no-store")
        self.send_header("X-Content-Type-Options", "nosniff")
        origin = self.headers.get("Origin")
        if origin in ALLOWED_ORIGINS:
            self.send_header("Access-Control-Allow-Origin", origin)
            self.send_header("Vary", "Origin")
        self.end_headers()
        self.wfile.write(raw)

    def _origin_ok(self) -> bool:
        origin = self.headers.get("Origin")
        return origin is None or origin in ALLOWED_ORIGINS

    def do_OPTIONS(self):
        if not self._origin_ok():
            return self._json(403, {"status": "error", "error": "Origin not allowed"})
        self.send_response(204)
        origin = self.headers.get("Origin")
        if origin in ALLOWED_ORIGINS:
            self.send_header("Access-Control-Allow-Origin", origin)
            self.send_header("Vary", "Origin")
        self.send_header("Access-Control-Allow-Methods", "GET, POST, OPTIONS")
        self.send_header("Access-Control-Allow-Headers", "Content-Type")
        self.send_header("Access-Control-Max-Age", "600")
        self.end_headers()

    def do_GET(self):
        if not self._origin_ok():
            return self._json(403, {"status": "error", "error": "Origin not allowed"})
        path = urlparse(self.path).path
        if path == "/health":
            return self._json(200, {
                "status": "ok",
                "service": "geo-probe",
                "schema": SCHEMA_NAME,
                "schema_version": SCHEMA_VERSION,
                "series_schema": SERIES_SCHEMA_NAME,
                "capabilities": ["snapshot", "series", "tensors"],
                "python_enricher": ENRICHER is not None,
                "janus_adapter_available": JANUS_ADAPTER is not None,
            })
        return self._json(404, {"status": "error", "error": "Not found"})

    def do_POST(self):
        if not self._origin_ok():
            return self._json(403, {"status": "error", "error": "Origin not allowed"})
        parsed = urlparse(self.path)
        if parsed.path == "/api/probe":
            return self._handle_probe(parsed)
        if parsed.path == "/api/series":
            return self._handle_series()
        return self._json(404, {"status": "error", "error": "Not found"})

    def _read_body(self) -> dict[str, Any]:
        length = int(self.headers.get("Content-Length", "0"))
        if length <= 0 or length > MAX_BODY_BYTES:
            raise ValueError("Request body missing or too large")
        payload = json.loads(self.rfile.read(length).decode("utf-8"))
        if not isinstance(payload, dict):
            raise ValueError("JSON body must be an object")
        return payload

    def _handle_probe(self, parsed):
        qs = parse_qs(parsed.query)
        requested_schema = (qs.get("schema", ["neutral"])[0] or "neutral").lower()
        if requested_schema not in {"neutral", "janus"}:
            return self._json(400, {
                "status": "error",
                "error": f"Unknown schema={requested_schema!r}; "
                         f"expected 'neutral' or 'janus'",
            })
        if requested_schema == "janus" and JANUS_ADAPTER is None:
            return self._json(503, {
                "status": "error",
                "error": (
                    "schema=janus requested, but the optional "
                    "'integrations.janus' adapter is not importable"
                ),
            })

        try:
            payload = self._read_body()

            lat = float(payload["latitude"])
            lon = float(payload["longitude"])
            radius = float(payload.get("radius_m", 500.0))
            if not all(math.isfinite(v) for v in (lat, lon, radius)):
                raise ValueError("Coordinates and radius must be finite numbers")

            coord = GeoCoordinate(
                latitude=lat, longitude=lon, radius_m=radius,
                label=str(payload.get("label", ""))[:200],
            )
            overrides = payload.get("sensor_overrides") or {}
            if not isinstance(overrides, dict):
                raise ValueError("sensor_overrides must be a JSON object")

            snapshot = build_geo_snapshot(
                coord=coord,
                crop_type=str(payload.get("crop_type", "generic"))[:40],
                lookback_days=int(payload.get("lookback_days", 90)),
                sensor_overrides=overrides,
                query_live_stac=bool(payload.get("query_live_stac", True)),
                extract_cogs=bool(payload.get("extract_cogs", True)),
            )

            enrichment: dict[str, Any] | None = None
            if ENRICHER is not None and payload.get("run_enrichment", True):
                extra = ENRICHER(coord=coord, result=snapshot, request=payload)
                if extra is not None:
                    if not isinstance(extra, dict):
                        raise TypeError(
                            "Enricher must return a dictionary or None"
                        )
                    enrichment = extra
                    snapshot["enrichment"] = extra

            if requested_schema == "janus":
                result = JANUS_ADAPTER(snapshot)
                engine = "geo-probe+janus"
                emitted_schema = "janus.external_data"
            else:
                result = snapshot
                engine = "geo-probe"
                emitted_schema = SCHEMA_NAME

            response: dict[str, Any] = {
                "status": "ok",
                "engine": engine,
                "schema": emitted_schema,
                "result": result,
            }
            if enrichment is not None:
                response["enrichment"] = enrichment
            return self._json(200, response)

        except KeyError as exc:
            return self._json(400, {
                "status": "error", "error": f"Missing field: {exc}"})
        except GeoProbeInputError as exc:
            return self._json(400, {"status": "error", "error": str(exc)})
        except (ValueError, TypeError, json.JSONDecodeError) as exc:
            return self._json(400, {"status": "error", "error": str(exc)})
        except Exception as exc:
            LOG.exception("Geo Probe snapshot request failed")
            return self._json(500, {
                "status": "error", "error": f"Probe failed: {exc}"})

    def _handle_series(self):
        try:
            payload = self._read_body()

            lat = float(payload["latitude"])
            lon = float(payload["longitude"])
            radius = float(payload.get("radius_m", 500.0))
            if not all(math.isfinite(v) for v in (lat, lon, radius)):
                raise ValueError("Coordinates and radius must be finite numbers")

            coord = GeoCoordinate(
                latitude=lat, longitude=lon, radius_m=radius,
                label=str(payload.get("label", ""))[:200],
            )

            dates = payload.get("dates")
            if dates is not None:
                if not isinstance(dates, list):
                    raise ValueError(
                        "dates must be a list of ISO date strings"
                    )
                dates = [str(d) for d in dates]

            include_tensors = bool(payload.get("include_tensors", False))
            result = build_geo_series(
                coord=coord,
                dates=dates,
                max_scenes=int(payload.get("max_scenes", 6)),
                max_cloud_cover=float(payload.get("max_cloud_cover", 35.0)),
                min_days_between=int(payload.get("min_days_between", 5)),
                temporal_mode=str(payload.get("temporal_mode", "recent")),
                lookback_days=int(payload.get("lookback_days", 90)),
                include_tensors=include_tensors,
                include_raw_bands=bool(payload.get("include_raw_bands", False)),
                # HTTP transport: always base64 for JSON safety
                tensor_format="base64" if include_tensors else "none",
                max_output_size=int(payload.get("max_output_size", 128)),
            )
            return self._json(200, {
                "status": "ok",
                "engine": "geo-probe",
                "schema": SERIES_SCHEMA_NAME,
                "result": result,
            })

        except KeyError as exc:
            return self._json(400, {
                "status": "error", "error": f"Missing field: {exc}"})
        except GeoProbeInputError as exc:
            return self._json(400, {"status": "error", "error": str(exc)})
        except (ValueError, TypeError, json.JSONDecodeError) as exc:
            return self._json(400, {"status": "error", "error": str(exc)})
        except Exception as exc:
            LOG.exception("Geo Probe series request failed")
            return self._json(500, {
                "status": "error", "error": f"Series failed: {exc}"})


def main():
    parser = argparse.ArgumentParser(
        description="Local HTTP bridge for geo-probe",
    )
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    args = parser.parse_args()
    if args.host not in {"127.0.0.1", "localhost", "::1"}:
        parser.error(
            "Security: this bridge may only bind to localhost/loopback"
        )
    server = LocalBridge((args.host, args.port), Handler)
    LOG.info(
        "geo-probe bridge listening at http://%s:%d (janus=%s, enricher=%s)",
        args.host, args.port,
        "yes" if JANUS_ADAPTER is not None else "no",
        "yes" if ENRICHER is not None else "no",
    )
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        LOG.info("Stopping bridge")
    finally:
        server.server_close()


if __name__ == "__main__":
    logging.basicConfig(
        level=logging.INFO,
        format="%(asctime)s %(levelname)s %(message)s",
    )
    main()