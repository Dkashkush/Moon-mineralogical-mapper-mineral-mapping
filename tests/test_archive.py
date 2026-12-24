"""The archive download, against a local server that hangs up in the middle of files."""

import re
import threading
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer

import pytest

from lunacorder import archive
from lunacorder.archive import archive_urls, download_strip
from lunacorder.m3 import M3Scene
from synthetic import write_scene

STRIP = "M3G20090107T011405"


def test_archive_urls():
    urls = archive_urls("m3g20090107t011405_v01")  # any case, with or without a version
    root = "https://planetarydata.jpl.nasa.gov/img/data/m3"
    assert urls[1] == f"{root}/CH1M3_0004/DATA/20081118_20090214/200901/L2/M3G20090107T011405_V01_RFL.IMG"
    assert urls[2] == f"{root}/CH1M3_0003/DATA/20081118_20090214/200901/L1B/M3G20090107T011405_V03_LOC.HDR"
    assert len(urls) == 6 and len(set(urls)) == 6
    assert "/20090415_20090816/200906/L2/" in archive_urls("M3G20090606T053022")[0]
    with pytest.raises(ValueError, match="global-mode"):
        archive_urls("M3T20090107T011405")  # target mode is archived elsewhere


@pytest.fixture
def server(tmp_path, monkeypatch):
    """Serves a synthetic strip under its archive names, at most ``limit`` bytes per connection."""
    write_scene(tmp_path / "made", scene_id=f"{STRIP}_V01", rows=30, cols=20)
    files = {}
    for p in (tmp_path / "made").iterdir():
        kind = re.search(r"(?i)rfl|loc|obs", p.name[len(STRIP):]).group(0).upper()
        files[f"{STRIP}_{'V01' if kind == 'RFL' else 'V03'}_{kind}{p.suffix.upper()}"] = p.read_bytes()

    class Handler(BaseHTTPRequestHandler):
        def do_GET(self):
            name = self.path.rsplit("/", 1)[-1]
            state["requests"].append((name, self.headers.get("Range")))
            data = files.get(name)
            if state["no_middle"] and self.headers.get("Range"):
                return  # hangs up without a word, as the archive does for the middle of a large file
            start = int(re.sub(r"\D", "", self.headers.get("Range") or "0"))
            if data is None or start >= len(data) > 0:
                self.send_error(404 if data is None else 416)
                return
            self.send_response(206 if start else 200)
            self.send_header("Content-Length", str(len(data) - start))
            self.end_headers()
            self.wfile.write(data[start:start + state["limit"]])  # fewer bytes than promised: hung up

        def log_message(self, *args):
            pass

    state = {"requests": [], "limit": 40_000, "files": files, "no_middle": False}
    httpd = ThreadingHTTPServer(("127.0.0.1", 0), Handler)
    threading.Thread(target=httpd.serve_forever, daemon=True).start()
    monkeypatch.setattr(archive, "ARCHIVE", f"http://127.0.0.1:{httpd.server_port}")
    monkeypatch.setenv("no_proxy", "*")
    yield state
    httpd.shutdown()
    httpd.server_close()


def test_download_continues_after_dropped_connections(server, tmp_path):
    out = tmp_path / "M3"
    assert download_strip(STRIP, out, wait_s=0) == f"{STRIP}_V01"
    assert {p.name: p.read_bytes() for p in out.iterdir()} == server["files"]
    assert any(name.endswith("RFL.IMG") and rng for name, rng in server["requests"])  # it was continued
    assert M3Scene.from_folder(out, f"{STRIP}_V01").read_reflectance().shape == (30, 20, 85)
    # complete files need no server at all
    server["requests"].clear()
    download_strip(STRIP.lower(), out, wait_s=0)
    assert server["requests"] == []


def test_half_finished_files_are_completed_in_place(server, tmp_path):
    """An interrupted wget leaves a short file under its final name, perhaps in lower case."""
    server["limit"] = 10**9
    out = tmp_path / "M3"
    download_strip(STRIP, out, wait_s=0)
    image, header = out / f"{STRIP}_V01_RFL.IMG", out / f"{STRIP}_V01_RFL.HDR"
    image.rename(out / image.name.lower())
    image, whole = out / image.name.lower(), image.name
    image.write_bytes(server["files"][whole][:5000])
    header.write_bytes(server["files"][header.name][:300])
    server["requests"].clear()
    assert download_strip(STRIP, out, wait_s=0) == f"{STRIP}_V01".lower()
    assert image.read_bytes() == server["files"][whole] and len(list(out.iterdir())) == 6
    assert server["requests"] == [(header.name, None), (whole, "bytes=5000-")]
    # a header cut short is noticed even if its image is complete
    header.write_bytes(server["files"][header.name][:300])
    download_strip(STRIP, out, wait_s=0)
    assert header.read_bytes() == server["files"][header.name]


def test_download_gives_up_with_a_clear_message(server, tmp_path):
    server["limit"] = 0
    with pytest.raises(OSError, match="continues where it stopped"):
        download_strip(STRIP, tmp_path / "M3", tries=3, wait_s=0)
    assert len(server["requests"]) == 3
    with pytest.raises(FileNotFoundError, match="has no http"):
        download_strip("M3G20090108T044645", tmp_path / "other", tries=3, wait_s=0)


def test_download_goes_on_if_the_server_cannot_start_in_the_middle(server, tmp_path, capsys):
    """Then the file is read from its beginning, and the part that is there already is skipped."""
    server["limit"] = 10**9
    out = tmp_path / "M3"
    download_strip(STRIP, out, wait_s=0)
    image = out / f"{STRIP}_V01_RFL.IMG"
    whole = server["files"][image.name]
    image.write_bytes(whole[:7000])
    server["requests"].clear()
    server["no_middle"] = True
    download_strip(STRIP, out, wait_s=0)
    assert image.read_bytes() == whole
    asked = [rng for name, rng in server["requests"] if name == image.name]
    assert asked == ["bytes=7000-", "bytes=7000-", None]
    assert "from its beginning" in capsys.readouterr().out
