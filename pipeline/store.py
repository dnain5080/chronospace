"""Where downloads are kept: data/raw here, or the folder named in WANDERER_DATA."""
import os
import time
from pathlib import Path

RAW = Path(os.environ.get("WANDERER_DATA") or Path(__file__).parent.parent / "data/raw")


def tidy(limit_mb, folder=RAW, keep_seconds=900):
    """Delete the oldest files until the folder is under the limit. Only for hosts with a small
    temporary disk; the server on your own computer never calls this."""
    files = sorted(((s.st_mtime, s.st_size, p) for p in folder.rglob("*") if p.is_file() for s in [p.stat()]), key=lambda f: f[0])
    total = sum(size for _, size, _ in files)
    for when, size, path in files:
        if total <= limit_mb * 1e6 or time.time() - when < keep_seconds:
            break
        path.unlink(missing_ok=True)
        total -= size
