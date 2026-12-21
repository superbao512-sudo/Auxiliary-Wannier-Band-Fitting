"""Machine-readable task records. A failed task never claims prior output files."""
from __future__ import annotations

import hashlib
import json
import os
import sys
import tempfile
import time
import uuid
from datetime import datetime, timezone
from pathlib import Path
from . import __version__, workspace as ws


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def serializable(value):
    if isinstance(value, Path):
        return str(value)
    if hasattr(value, "item"):
        return value.item()
    raise TypeError("Unsupported metadata value: " + type(value).__name__)


def atomic_json(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = None
    try:
        with tempfile.NamedTemporaryFile(dir=str(path.parent), prefix=".awbf-", suffix=".tmp",
                                        mode="w", encoding="utf-8", delete=False) as out:
            tmp = Path(out.name)
            json.dump(data, out, ensure_ascii=False, indent=2, default=serializable, allow_nan=False)
            out.write("\n")
        os.replace(str(tmp), str(path))
    finally:
        if tmp and tmp.exists():
            tmp.unlink()


def snapshot(folder):
    if not folder.is_dir():
        return {}
    files = {}
    for f in sorted(folder.iterdir()):
        if f.is_file() and not f.name.startswith(".") and f.name != "last_run.json":
            st = f.stat()
            files[f.name] = (st.st_size, st.st_mtime_ns, st.st_ctime_ns)
    return files


def now():
    return datetime.now(timezone.utc).isoformat()


class Run:
    def __init__(self, args):
        self.start = time.monotonic()
        self.out = ws.backend_output_dir(args.backend)
        self.before = snapshot(self.out)
        self.data = {
            "schema_version": 1, "version": __version__, "run_id": uuid.uuid4().hex,
            "started_utc": now(), "task": args.task, "backend": args.backend,
            "options": vars(args).copy(), "workdir": str(ws.USER_WORK), "config": str(ws.INPUT_DAT),
            "config_sha256": digest(ws.INPUT_DAT) if ws.INPUT_DAT.is_file() else None,
            "input_dir": str(ws.backend_input_dir(args.backend)), "output_dir": str(self.out),
            "python": sys.version.split()[0], "interpreter": sys.executable,
            "warnings": [], "outputs": {}, "status": "running",
        }

    def finish(self, rc, error=None):
        self.data.update(finished_utc=now(), seconds=round(time.monotonic() - self.start, 3),
                         exit_code=rc, error=error)
        if rc:
            self.data["status"] = "error"
        elif self.data["status"] == "running":
            self.data["status"] = "ok"
        if ws.INPUT_DAT.is_file() and self.data["config_sha256"] is None:
            self.data["config_sha256"] = digest(ws.INPUT_DAT)
        self.data["libraries"] = {m: sys.modules[m].__version__ for m in ("numpy", "matplotlib")
                                  if m in sys.modules and hasattr(sys.modules[m], "__version__")}
        if self.data["task"] != "init" and self.out.is_dir():
            for name, stamp in snapshot(self.out).items():
                if self.before.get(name) != stamp:
                    self.data["outputs"][name] = {"bytes": stamp[0], "sha256": digest(self.out / name)}
            if self.data["task"] != "check":
                atomic_json(self.out / "last_run.json", self.data)
        # Do not create a missing workspace on a failed command.
        if ws.USER_WORK.is_dir() and ws.INPUT_DAT.is_file():
            line = json.dumps(self.data, ensure_ascii=False, default=serializable, allow_nan=False)
            with (ws.USER_WORK / "run_history.jsonl").open("a", encoding="utf-8") as stream:
                stream.write(line + "\n")
