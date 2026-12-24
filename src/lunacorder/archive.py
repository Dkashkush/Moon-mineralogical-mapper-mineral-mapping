"""NASA's PDS archive of M3: where a strip's files are, and a download that survives interruptions."""

from __future__ import annotations

import http.client
import os
import re
import time
import urllib.error
import urllib.request
from pathlib import Path

from .envi import EnviImage
from .m3 import find_scene_ids

ARCHIVE = "https://planetarydata.jpl.nasa.gov/img/data/m3"


def archive_urls(strip: str) -> list[str]:
    """Links to a global-mode strip's six files in the archive, e.g. ``M3G20090107T011405``.

    Reflectance is a Level 2 product (``_V01_RFL``); coordinates and viewing geometry come from
    Level 1B (``_V03_LOC`` and ``_V03_OBS``). Each header comes just before its image.
    """
    match = re.match(r"(?i)m3g\d{8}t\d{6}", strip)
    if match is None:
        raise ValueError(f"{strip!r} is not a global-mode strip ID such as M3G20090107T011405")
    strip = match.group(0).upper()
    season = "20081118_20090214" if strip[3:11] < "20090301" else "20090415_20090816"
    level2 = f"{ARCHIVE}/CH1M3_0004/DATA/{season}/{strip[3:9]}/L2/{strip}_V01_"
    level1 = f"{ARCHIVE}/CH1M3_0003/DATA/{season}/{strip[3:9]}/L1B/{strip}_V03_"
    return [f"{base}.{ext}" for base in (level2 + "RFL", level1 + "LOC", level1 + "OBS") for ext in ("HDR", "IMG")]


def download_strip(strip: str, folder: str | os.PathLike, tries: int = 10, wait_s: float = 30.0) -> str:
    """Download a strip (about 1.5 GB) into ``folder`` and return its scene ID.

    Complete files are left alone without asking the server, and partial ones are continued, so
    after an interruption just call it again. It gives up after ``tries`` attempts in a row that
    brought nothing.
    """
    folder = Path(folder)
    folder.mkdir(parents=True, exist_ok=True)
    urls = archive_urls(strip)
    for header_url, image_url in zip(urls[::2], urls[1::2]):
        present = {p.name.lower(): p for p in folder.iterdir()}  # their case may differ from the archive's
        header, image = (present.get(name.lower(), folder / name)
                         for name in (url.rsplit("/", 1)[-1] for url in (header_url, image_url)))
        if _is_complete(image):
            print(f"  {image.name}: already complete", flush=True)
            continue
        _fetch(header_url, header, tries, wait_s, resume=False)
        _fetch(image_url, image, tries, wait_s)
        if not _is_complete(image):
            raise OSError(f"{image} does not have the size its header describes. Delete it and download it again.")
    return next(s for s in find_scene_ids(folder) if s.lower().startswith(strip[:18].lower()))


def _is_complete(image: Path) -> bool:
    """True if the image has the size its header describes (and the header lists every band)."""
    try:
        envi = EnviImage.open(image)
        envi.memmap()
        return len(envi.band_names if envi.wavelengths is None else envi.wavelengths) == envi.bands
    except (OSError, ValueError, KeyError):
        return False


def _fetch(url: str, path: Path, tries: int, wait_s: float, resume: bool = True) -> None:
    """Download ``url`` until the server has sent all of it, adding to what ``path`` already holds.

    Asked to start in the middle of a large file, the archive first reads everything before that
    point, about 7 MB a second, and gives up after 300 seconds (seen in December 2026). So the
    wait grows with the size of the partial file, and if that fails twice, the file is read from
    its beginning and the part we have is skipped.
    """
    failures = 0
    while True:
        have = path.stat().st_size if resume and path.exists() else 0
        from_start = have > 0 and failures >= 2
        done, total, shown = have, None, 0.0
        problem = "the connection dropped"
        try:
            ask = {"Range": f"bytes={have}-"} if have and not from_start else {}
            wait = 60 if not ask else min(60 + have / 5e6, 330)
            with urllib.request.urlopen(urllib.request.Request(url, headers=ask), timeout=wait) as reply:
                skip = 0
                if reply.status == 206:  # the rest of the file
                    total = have + int(reply.headers.get("Content-Length") or 0)
                else:  # all of it
                    skip = have if from_start else 0
                    done = skip
                    total = int(reply.headers.get("Content-Length") or 0)
                    if skip:
                        print(f"    reading {path.name} from its beginning to reach {have / 1e6:,.0f} MB", flush=True)
                with path.open("ab" if done else "wb") as out:
                    while block := reply.read(1 << 20):
                        block, skip = block[skip:], max(skip - len(block), 0)
                        out.write(block)
                        done += len(block)
                        if total > 1e6 and (time.monotonic() - shown > 1 or done >= total):
                            shown = time.monotonic()
                            print(f"\r  {path.name}: {done / 1e6:,.0f} of {total / 1e6:,.0f} MB ", end="", flush=True)
        except urllib.error.HTTPError as err:
            if err.code == 416:  # nothing left to send
                return
            if err.code == 404:
                raise FileNotFoundError(f"NASA's archive has no {url}") from err
            problem = str(err)
        except (OSError, http.client.HTTPException) as err:
            problem = str(err) or type(err).__name__
        if shown:
            print(flush=True)
        if total is not None and done >= total:
            return
        failures = 0 if done > have else failures + 1
        if failures >= tries:
            raise OSError(f"NASA's archive is not answering ({problem}). Try again later: "
                          "the download continues where it stopped.")
        print(f"    {problem}; continuing in {wait_s:.0f} s", flush=True)
        time.sleep(wait_s)
