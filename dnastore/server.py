"""Local web dashboard (standard library only).

    python -m dnastore serve            # http://127.0.0.1:8000

Routes:
    GET  /                 the dashboard (files in web/)
    GET  /api/results      results/reproduction.json
    POST /api/encode       {text, whitening, parity}
    POST /api/simulate     population-model parameters -> curves
    POST /api/archive      {text, ...ArchiveConfig fields} -> snapshots
"""

from __future__ import annotations

import json
import mimetypes
import threading
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path

from . import archive, codec
from .experiments import RESULTS_FILE
from .population import Config, simulate, summarise

WEB_DIR = Path(__file__).resolve().parent.parent / "web"
MAX_BODY = 64 * 1024

# One heavy simulation at a time keeps the machine responsive.
_sim_lock = threading.Lock()


class BadRequest(ValueError):
    pass


def _num(body: dict, key: str, default, lo, hi, cast=float):
    value = body.get(key, default)
    try:
        value = cast(value)
    except (TypeError, ValueError):
        raise BadRequest(f"{key} must be a number") from None
    if not lo <= value <= hi:
        raise BadRequest(f"{key} must be between {lo} and {hi}")
    return value


def api_encode(body: dict) -> dict:
    text = str(body.get("text", ""))
    data = text.encode("utf-8")
    if len(data) > archive.MAX_INPUT_BYTES:
        raise BadRequest(f"text is limited to {archive.MAX_INPUT_BYTES} bytes")
    parity = _num(body, "parity", 0, 0, 56, int)
    whitening = bool(body.get("whitening", True))
    enc = codec.encode_bytes(data, whitening=whitening, parity=parity)
    plain = codec.encode_bytes(data, whitening=False, parity=parity)

    def stats(frags):
        joined = "".join(frags)
        return {
            "max_homopolymer": max(codec.max_homopolymer(f) for f in frags),
            "gc": round(codec.gc_fraction(joined), 4),
        }

    return {
        "bytes": len(data),
        "fragments": [
            {
                "index": f[: codec.INDEX_NT],
                "payload": f[codec.INDEX_NT : codec.INDEX_NT + codec.PAYLOAD_NT],
                "crc": f[codec.INDEX_NT + codec.PAYLOAD_NT :],
                "parity": i >= enc.data_fragments,
            }
            for i, f in enumerate(enc.fragments[:60])
        ],
        "total_fragments": len(enc.fragments),
        "data_fragments": enc.data_fragments,
        "parity_fragments": enc.parity_fragments,
        "stats": stats(enc.fragments),
        "stats_unwhitened": stats(plain.fragments),
        "density": [
            {"R": R, "density": round(codec.nominal_density(R, enc.data_fragments, len(enc.fragments)), 4)}
            for R in range(1, 5)
        ],
    }


def api_simulate(body: dict) -> dict:
    cfg = Config(
        u=_num(body, "u", 1e-6, 1e-9, 1e-4),
        s=_num(body, "s", 0.0, -0.1, 0.1),
        P=_num(body, "P", 1000, 10, 10000, int),
        generations=_num(body, "generations", 3000, 150, 6000, int),
        coverages=(_num(body, "coverage", 30, 1, 500),),
        seq_error=_num(body, "seq_error", 0.005, 0, 0.05),
        runs=_num(body, "runs", 40, 2, 200, int),
        linked_rate=_num(body, "linked_rate", 0.0, 0, 1e-4),
        seed=_num(body, "seed", 2026, 0, 2**31 - 1, int),
    )
    parity = _num(body, "parity", 0, 0, 56, int)
    if parity:
        cfg.fragments = 200 + parity
        cfg.outer_k = 200
    cfg.checkpoint_every = max(cfg.generations // 20, 1)
    with _sim_lock:
        return summarise(simulate(cfg))


def api_archive(body: dict) -> dict:
    text = str(body.get("text", ""))
    data = text.encode("utf-8")
    if not data:
        raise BadRequest("enter some text to store")
    if len(data) > archive.MAX_INPUT_BYTES:
        raise BadRequest(f"text is limited to {archive.MAX_INPUT_BYTES} bytes")
    generations = _num(body, "generations", 3000, 0, 10000, int)
    steps = _num(body, "steps", 4, 1, 12, int)
    readouts = tuple(round(generations * i / (steps - 1)) for i in range(steps)) if steps > 1 else (generations,)
    decoder = body.get("decoder", "crc")
    if decoder not in ("paper", "crc"):
        raise BadRequest("decoder must be 'paper' or 'crc'")
    cfg = archive.ArchiveConfig(
        u=_num(body, "u", 1e-6, 1e-9, 1e-4),
        s=_num(body, "s", 0.0, -0.1, 0.1),
        P=_num(body, "P", 1000, 10, 10000, int),
        copies=_num(body, "copies", 2, 1, 4, int),
        coverage=_num(body, "coverage", 30, 1, 200),
        seq_error=_num(body, "seq_error", 0.005, 0, 0.05),
        readouts=readouts,
        whitening=bool(body.get("whitening", True)),
        parity=_num(body, "parity", 0, 0, 56, int),
        decoder=decoder,
        seed=_num(body, "seed", 7, 0, 2**31 - 1, int),
    )
    with _sim_lock:
        return archive.run(data, cfg)


ROUTES = {"/api/encode": api_encode, "/api/simulate": api_simulate, "/api/archive": api_archive}


class Handler(BaseHTTPRequestHandler):
    server_version = "dnastore/1.0"

    def log_message(self, fmt, *args):  # quieter console
        pass

    def _send(self, status, body: bytes, ctype: str):
        self.send_response(status)
        self.send_header("Content-Type", ctype)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, status, obj):
        self._send(status, json.dumps(obj).encode(), "application/json")

    def do_GET(self):
        path = self.path.split("?", 1)[0]
        if path == "/api/results":
            if RESULTS_FILE.exists():
                self._send(HTTPStatus.OK, RESULTS_FILE.read_bytes(), "application/json")
            else:
                self._json(
                    HTTPStatus.NOT_FOUND,
                    {"error": "No results yet. Run: python -m dnastore reproduce"},
                )
            return
        rel = "index.html" if path in ("", "/") else path.lstrip("/")
        target = (WEB_DIR / rel).resolve()
        if WEB_DIR not in target.parents or not target.is_file():
            self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})
            return
        ctype = mimetypes.guess_type(target.name)[0] or "application/octet-stream"
        if ctype.startswith("text/") or ctype.endswith("javascript"):
            ctype += "; charset=utf-8"
        self._send(HTTPStatus.OK, target.read_bytes(), ctype)

    def do_POST(self):
        handler = ROUTES.get(self.path)
        if handler is None:
            self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})
            return
        length = int(self.headers.get("Content-Length") or 0)
        if length > MAX_BODY:
            self._json(HTTPStatus.REQUEST_ENTITY_TOO_LARGE, {"error": "request too large"})
            return
        try:
            body = json.loads(self.rfile.read(length) or b"{}")
            if not isinstance(body, dict):
                raise BadRequest("expected a JSON object")
            self._json(HTTPStatus.OK, handler(body))
        except (BadRequest, json.JSONDecodeError) as exc:
            self._json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
        except Exception as exc:  # report, don't crash the server
            self._json(HTTPStatus.INTERNAL_SERVER_ERROR, {"error": f"{type(exc).__name__}: {exc}"})


def serve(host: str = "127.0.0.1", port: int = 8000) -> None:
    httpd = ThreadingHTTPServer((host, port), Handler)
    print(f"DNA storage dashboard: http://{host}:{port}  (Ctrl+C to stop)")
    if not RESULTS_FILE.exists():
        print("Note: no results/reproduction.json yet; run `python -m dnastore reproduce`.")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        httpd.server_close()
