"""GBM-TRACE real-time dashboard server for the TCGA-GBM pipeline (standard library only).

    python dashboard/server.py            # http://localhost:8050
    python dashboard/server.py --port 9000 --no-autorun

Endpoints
    GET  /                 dashboard page (dashboard/index.html)
    GET  /api/events       Server-Sent Events stream: stage, progress, log, dataset, results
    GET  /api/state        current snapshot (status, stages, recent log, dataset counts)
    GET  /api/results      latest results.json
    GET  /api/gene?q=EGFR  log2(TPM+1) of one gene for every sample
    GET  /api/report       outputs/report.md (TRIPOD+AI-structured analysis report)
    POST /api/run          start a pipeline run (409 if one is running)
    POST /api/autorun      body {"enabled": true|false}: re-run when files change

A watcher thread polls tcga_gbm/ every few seconds; adding, removing or replacing
a TSV is pushed to the browser at once and, with auto-run on, triggers a re-run.
"""

from __future__ import annotations

import argparse
import json
import queue
import sys
import threading
import time
import traceback
from collections import deque
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))

import tcga_gbm as pipeline  # noqa: E402


class Hub:
    """Shared state plus fan-out of events to every connected browser."""

    def __init__(self, autorun: bool, cfg=None):
        self.cfg = cfg or pipeline.Config()
        self.lock = threading.Lock()
        self.subscribers: set[queue.Queue] = set()
        self.log = deque(maxlen=300)
        self.status = "idle"          # idle | running | done | error
        self.stages = {k: {"key": k, "label": label, "status": "pending"} for k, label in pipeline.STAGES}
        self.progress = None
        self.dataset = {"counts": {}, "n_files": 0, "signature": None}
        self.result: pipeline.PipelineResult | None = None
        self.autorun = autorun
        self.run_count = 0
        self.last_run_signature = None

    # -- events --------------------------------------------------------------
    def subscribe(self) -> queue.Queue:
        q = queue.Queue(maxsize=1000)
        with self.lock:
            self.subscribers.add(q)
        return q

    def unsubscribe(self, q: queue.Queue) -> None:
        with self.lock:
            self.subscribers.discard(q)

    def publish(self, event: str, payload: dict) -> None:
        payload = {"t": time.time(), **payload}
        with self.lock:
            if event == "log":
                self.log.append(payload)
            subs = list(self.subscribers)
        for q in subs:
            try:
                q.put_nowait((event, payload))
            except queue.Full:  # a stalled browser tab must not block the pipeline
                pass

    def snapshot(self) -> dict:
        with self.lock:
            return {
                "status": self.status,
                "stages": list(self.stages.values()),
                "progress": self.progress,
                "log": list(self.log),
                "dataset": self.dataset,
                "autorun": self.autorun,
                "run_count": self.run_count,
                "has_results": self.result is not None,
                "quick": self.cfg.quick,
            }

    # -- pipeline callback ----------------------------------------------------
    def emit(self, event: str, **payload) -> None:
        if event == "stage":
            with self.lock:
                self.stages[payload["key"]].update(payload)
            if payload["status"] == "running":
                self.progress = None
        elif event == "progress":
            self.progress = payload
        self.publish(event, payload)

    # -- running --------------------------------------------------------------
    def start_run(self, reason: str) -> bool:
        with self.lock:
            if self.status == "running":
                return False
            self.status = "running"
            self.run_count += 1
            self.stages = {k: {"key": k, "label": label, "status": "pending"} for k, label in pipeline.STAGES}
        threading.Thread(target=self._run, args=(reason,), daemon=True).start()
        return True

    def _run(self, reason: str) -> None:
        self.publish("status", {"status": "running", "reason": reason, "run_count": self.run_count,
                                "stages": list(self.stages.values())})
        self.emit("log", level="info", message=f"Run #{self.run_count} started ({reason})")
        try:
            result = pipeline.run_pipeline(emit=self.emit, cfg=self.cfg)
            with self.lock:
                self.result = result
                self.status = "done"
                self.last_run_signature = result.results["dataset"]["signature"]
            self.emit("log", level="info", message=f"Run finished in {result.results['timings']['total']}s")
            self.publish("status", {"status": "done"})
            self.publish("results", {"generated_at": result.results["generated_at"]})
        except Exception as exc:  # surface the error in the dashboard, keep serving
            traceback.print_exc()
            with self.lock:
                self.status = "error"
                for s in self.stages.values():
                    if s["status"] == "running":
                        s["status"] = "error"
            self.emit("log", level="error", message=f"{type(exc).__name__}: {exc}")
            self.publish("status", {"status": "error", "stages": list(self.stages.values())})

    # -- folder watcher -------------------------------------------------------
    def watch(self, interval: float) -> None:
        while True:
            try:
                samples = pipeline.discover_samples()
                sig = pipeline.dataset_signature(samples)
                if sig != self.dataset["signature"]:
                    first = self.dataset["signature"] is None
                    counts = samples["group"].value_counts().to_dict() if len(samples) else {}
                    before = self.dataset["n_files"]
                    self.dataset = {"counts": {k: int(v) for k, v in counts.items()},
                                    "n_files": int(len(samples)), "signature": sig}
                    self.publish("dataset", self.dataset)
                    if not first:
                        diff = len(samples) - before
                        change = f"{diff:+d} files" if diff else "files modified"
                        self.emit("log", level="warn", message=f"Data folder changed ({change})")
                    if self.autorun and sig != self.last_run_signature:
                        self.start_run("data folder changed" if not first else "startup")
            except Exception as exc:
                print("watcher:", exc, file=sys.stderr)
            time.sleep(interval)


HUB: Hub


class Handler(BaseHTTPRequestHandler):
    server_version = "GBM-TRACE/" + pipeline.__version__

    def log_message(self, fmt, *args):  # keep the console quiet; SSE would spam it
        pass

    def _json(self, obj, status=HTTPStatus.OK):
        body = json.dumps(obj).encode()
        self.send_response(status)
        self.send_header("Content-Type", "application/json")
        self.send_header("Cache-Control", "no-store")
        self.send_header("Content-Length", str(len(body)))
        self.end_headers()
        self.wfile.write(body)

    def do_GET(self):
        url = urlparse(self.path)
        if url.path in ("/", "/index.html"):
            body = (HERE / "index.html").read_bytes()
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", "text/html; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        elif url.path == "/architecture.svg":
            body = (HERE.parent / "docs" / "architecture.svg").read_bytes()
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", "image/svg+xml")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        elif url.path == "/api/report":
            report = pipeline.REPORT_FILE
            if not report.exists():
                self._json({"error": "no report yet"}, HTTPStatus.NOT_FOUND)
                return
            body = report.read_bytes()
            self.send_response(HTTPStatus.OK)
            self.send_header("Content-Type", "text/markdown; charset=utf-8")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)
        elif url.path == "/api/state":
            self._json(HUB.snapshot())
        elif url.path == "/api/results":
            if HUB.result is not None:
                self._json(HUB.result.results)
            elif pipeline.RESULTS_FILE.exists():
                self._json(json.loads(pipeline.RESULTS_FILE.read_text()))
            else:
                self._json({"error": "no results yet"}, HTTPStatus.NOT_FOUND)
        elif url.path == "/api/gene":
            q = parse_qs(url.query).get("q", [""])[0]
            if HUB.result is None:
                self._json({"error": "pipeline has not finished a run yet"}, HTTPStatus.SERVICE_UNAVAILABLE)
                return
            data = HUB.result.gene_values(q)
            self._json(data or {"error": f"gene '{q}' not found"}, HTTPStatus.OK if data else HTTPStatus.NOT_FOUND)
        elif url.path == "/api/events":
            self._events()
        else:
            self._json({"error": "not found"}, HTTPStatus.NOT_FOUND)

    def do_POST(self):
        url = urlparse(self.path)
        length = int(self.headers.get("Content-Length") or 0)
        body = json.loads(self.rfile.read(length) or b"{}") if length else {}
        if url.path == "/api/run":
            ok = HUB.start_run("manual")
            self._json({"started": ok}, HTTPStatus.ACCEPTED if ok else HTTPStatus.CONFLICT)
        elif url.path == "/api/autorun":
            HUB.autorun = bool(body.get("enabled"))
            HUB.publish("autorun", {"enabled": HUB.autorun})
            self._json({"autorun": HUB.autorun})
        else:
            self._json({"error": "not found"}, HTTPStatus.NOT_FOUND)

    def _events(self):
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", "text/event-stream")
        self.send_header("Cache-Control", "no-cache")
        self.send_header("Connection", "keep-alive")
        self.end_headers()
        q = HUB.subscribe()
        try:
            self._send("snapshot", HUB.snapshot())
            while True:
                try:
                    event, payload = q.get(timeout=15)
                    self._send(event, payload)
                except queue.Empty:
                    self.wfile.write(b": keep-alive\n\n")
                    self.wfile.flush()
        except (BrokenPipeError, ConnectionResetError, OSError):
            pass
        finally:
            HUB.unsubscribe(q)

    def _send(self, event: str, payload: dict):
        self.wfile.write(f"event: {event}\ndata: {json.dumps(payload)}\n\n".encode())
        self.wfile.flush()


def main() -> None:
    global HUB
    ap = argparse.ArgumentParser(description="GBM-TRACE real-time dashboard")
    ap.add_argument("--host", default="127.0.0.1")
    ap.add_argument("--port", type=int, default=8050)
    ap.add_argument("--watch-interval", type=float, default=3.0, help="seconds between data-folder scans")
    ap.add_argument("--no-autorun", action="store_true", help="don't run on startup or when files change")
    ap.add_argument("--quick", action="store_true", help="fast development settings (results marked not for reporting)")
    args = ap.parse_args()

    HUB = Hub(autorun=not args.no_autorun, cfg=pipeline.quick_config() if args.quick else pipeline.Config())
    threading.Thread(target=HUB.watch, args=(args.watch_interval,), daemon=True).start()

    httpd = ThreadingHTTPServer((args.host, args.port), Handler)
    httpd.daemon_threads = True
    print(f"GBM-TRACE dashboard: http://{args.host}:{args.port}  (Ctrl+C to stop)")
    try:
        httpd.serve_forever()
    except KeyboardInterrupt:
        print("\nstopped")


if __name__ == "__main__":
    main()
