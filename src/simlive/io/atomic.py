"""Atomic small-file writes that survive Dropbox (or antivirus) briefly locking the target.

On Windows, os.replace fails with PermissionError [WinError 5] while another process (Dropbox sync, an indexer) holds
the destination open. The lock usually clears within a second, so retry with exponential backoff. Used for the
progress.json / status.json files the dashboard reads live; a 35-minute simulation must not die over one of them.
"""
import os
import time
from pathlib import Path


def atomic_write_text(path: str | Path, text: str, retries: int = 8, first_delay: float = 0.1,
                      max_delay: float = 5.0, strict: bool = True) -> bool:
    """Write `text` to `path` via a .tmp file and os.replace, retrying on PermissionError.

    Waits first_delay, 2*first_delay, ... (capped at max_delay) between attempts; the defaults wait about 15 s in
    total. Returns True on success. After the last attempt it re-raises if `strict`, else returns False (for files
    that are only informational, so a locked one is skipped and rewritten on the next update).
    """
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    delay = first_delay
    for attempt in range(retries + 1):
        try:
            tmp.write_text(text)
            os.replace(tmp, path)
            return True
        except PermissionError:
            if attempt == retries:
                if strict:
                    raise
                return False
            time.sleep(delay)
            delay = min(delay * 2, max_delay)
    return False
