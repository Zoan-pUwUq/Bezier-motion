"""Browser interface: Python computes every numerical result, the browser draws.

Run with ``python -m bezier_motion.web``. The server uses only the standard
library, listens on 127.0.0.1 and serves one page plus two JSON endpoints:

GET  /api/config   example curves, quadrature rules, defaults and slider ranges
POST /api/compute  arc-length table, motion samples and speed profile for one
                   configuration (control points, rule, m, T)

Marker positions are sampled densely in time by the numerical core; the page
only interpolates between those samples to place markers between frames.
"""

import argparse
import json
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from importlib import resources
from numbers import Integral, Real
import webbrowser

import numpy as np

from .curve import CubicBezier, example_curves
from .motion import build_table, motion_parameters, motion_speeds
from .quadrature import QUADRATURE_RULES

TRAJECTORY_SAMPLES = 1001
SPEED_SAMPLES = 401
M_RANGE = (4, 512)
DURATION_RANGE = (1.0, 20.0)
DURATION_STEP = 0.25
MAX_REQUEST_BYTES = 16 * 1024
RULES = {rule.name: rule for rule in QUADRATURE_RULES}


def config():
    return {
        "curves": {name: curve.points.tolist() for name, curve in example_curves().items()},
        "rules": [{"name": rule.name, "label": rule.label, "q": rule.q}
                  for rule in QUADRATURE_RULES],
        "defaults": {"curve": "s_curve", "rule": "gauss2", "m": 64, "duration": 5.0},
        "ranges": {"m": list(M_RANGE), "duration": [*DURATION_RANGE, DURATION_STEP]},
    }


def _rounded(values):
    """Display arrays: 1e-10 absolute rounding keeps the JSON small."""
    return np.round(values, 10).tolist()


def compute(request):
    """Validate one request and run the numerical core on it."""
    if not isinstance(request, dict):
        raise ValueError("request must be a JSON object")
    rule = RULES.get(request.get("rule"))
    if rule is None:
        raise ValueError(f"rule must be one of {sorted(RULES)}")
    m = request.get("m")
    if isinstance(m, bool) or not isinstance(m, Integral) or not M_RANGE[0] <= m <= M_RANGE[1]:
        raise ValueError(f"m must be an integer in [{M_RANGE[0]}, {M_RANGE[1]}]")
    duration = request.get("duration")
    if (isinstance(duration, bool) or not isinstance(duration, Real)
            or not DURATION_RANGE[0] <= duration <= DURATION_RANGE[1]):
        raise ValueError(f"duration must be in [{DURATION_RANGE[0]}, {DURATION_RANGE[1]}] s")
    curve = CubicBezier(request.get("points"))

    table = build_table(curve, int(m), rule.method, rule.q or 2)
    tau = np.linspace(0.0, duration, TRAJECTORY_SAMPLES)
    t_uniform, t_arc, s_target = motion_parameters(table, tau, duration)
    speed_tau = np.linspace(0.0, duration, SPEED_SAMPLES)
    uniform_speed, arc_speed = motion_speeds(curve, table, speed_tau, duration)
    return {
        "rule": rule.name, "q": rule.q, "m": int(m), "duration": float(duration),
        "length": table.length, "evaluations": table.evaluations,
        "target_speed": table.length/duration,
        "trajectory": {
            "uniform": _rounded(curve.position(t_uniform)),
            "arc": _rounded(curve.position(t_arc)),
            "t_arc": _rounded(t_arc),
            "s_target": _rounded(s_target),
        },
        "speed": {
            "tau": _rounded(speed_tau),
            "uniform": _rounded(uniform_speed),
            "arc": _rounded(arc_speed),
        },
    }


def page():
    return resources.files(__package__).joinpath("static/index.html").read_bytes()


class Handler(BaseHTTPRequestHandler):
    server_version = "BezierMotionLab"

    def log_message(self, format, *args):
        """Keep the terminal quiet; errors are reported to the page."""

    def _send(self, status, body, content_type):
        self.send_response(status)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(len(body)))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        self.wfile.write(body)

    def _json(self, status, data):
        self._send(status, json.dumps(data).encode("utf-8"), "application/json")

    def do_GET(self):
        if self.path in ("/", "/index.html"):
            self._send(HTTPStatus.OK, page(), "text/html; charset=utf-8")
        elif self.path == "/api/config":
            self._json(HTTPStatus.OK, config())
        else:
            self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})

    def do_POST(self):
        if self.path != "/api/compute":
            self._json(HTTPStatus.NOT_FOUND, {"error": "not found"})
            return
        try:
            size = int(self.headers.get("Content-Length", "0"))
        except ValueError:
            size = -1
        if not 0 < size <= MAX_REQUEST_BYTES:
            self._json(HTTPStatus.BAD_REQUEST, {"error": "invalid request size"})
            return
        try:
            result = compute(json.loads(self.rfile.read(size)))
        except (ValueError, TypeError) as exc:
            self._json(HTTPStatus.BAD_REQUEST, {"error": str(exc)})
            return
        self._json(HTTPStatus.OK, result)


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--port", type=int, default=8000,
                        help="local port; a free one is chosen if it is busy (default 8000)")
    parser.add_argument("--no-browser", action="store_true",
                        help="print the address without opening a browser")
    args = parser.parse_args()
    if not 0 <= args.port <= 65535:
        parser.error("--port must be in [0, 65535]")
    try:
        server = ThreadingHTTPServer(("127.0.0.1", args.port), Handler)
    except OSError:
        server = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
        print(f"Port {args.port} is busy; using a free port instead.")
    url = f"http://127.0.0.1:{server.server_address[1]}/"
    print(f"Bézier Motion Lab: {url}  (Ctrl+C to stop)", flush=True)
    if not args.no_browser:
        webbrowser.open(url)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        server.server_close()


if __name__ == "__main__":
    main()
