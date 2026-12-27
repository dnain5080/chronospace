"""Wanderer on Vercel: the same server, run once per request. Vercel serves the pages themselves."""
import os
import sys
from pathlib import Path

# Only /tmp can be written to there. These must be set before astropy is loaded.
os.environ.setdefault("WANDERER_HOSTED", "1")
os.environ.setdefault("WANDERER_DATA", "/tmp/wanderer")
os.environ["HOME"] = os.environ["XDG_CACHE_HOME"] = os.environ["XDG_CONFIG_HOME"] = "/tmp"
sys.path.insert(0, str(Path(__file__).parent.parent))

from server.__main__ import Handler  # noqa: E402


class handler(Handler):  # Vercel looks for this name
    pass
