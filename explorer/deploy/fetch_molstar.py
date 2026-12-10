"""Fetch the 3D viewer (PDBe Mol*, ``pdbe-molstar``) into ``static/molstar/``, self-hosted.

The PDB entry page embeds PDBe's packaged Mol* viewer. Its code is served by the explorer
itself (Streamlit's static file serving, ``/app/static/molstar/``), not from a CDN, so a
visitor's browser only contacts PDBe for the coordinates. This script downloads one pinned
release from the npm registry, checks it against the registry's SHA-512, and extracts the
plugin, its stylesheet and the licences. Run it once (the Docker image runs it while
building); it does nothing if that version is already in place.

    uv run python deploy/fetch_molstar.py

Licences: ``pdbe-molstar`` is Apache-2.0, the Mol* code bundled in it MIT
(``pdbe-molstar-plugin.js.LICENSE.txt``).
"""

from __future__ import annotations

import base64
import hashlib
import io
import os
import shutil
import sys
import tarfile
import tempfile
import urllib.request
from pathlib import Path

VERSION = "3.14.0"
URL = f"https://registry.npmjs.org/pdbe-molstar/-/pdbe-molstar-{VERSION}.tgz"
#: The registry's ``dist.integrity`` of that tarball.
INTEGRITY = (
    "sha512-ovznEIUSxtNxGPEo9i9wf89pp7wAeYLnFZHyqCSn8sjLittYtqIVI/"
    "YeZVR172AYpOFqE3Up4WW8u0cZgzfXcA=="
)
#: Files taken from the package (path inside the tarball -> name in static/molstar/).
FILES = {
    "package/build/pdbe-molstar-plugin.js": "pdbe-molstar-plugin.js",
    "package/build/pdbe-molstar-light.css": "pdbe-molstar-light.css",
    "package/build/pdbe-molstar-plugin.js.LICENSE.txt": "pdbe-molstar-plugin.js.LICENSE.txt",
    "package/LICENSE": "LICENSE",
}
DEFAULT_TARGET = Path(__file__).resolve().parents[1] / "static" / "molstar"
MARKER = "VERSION"
ATTEMPTS = 5


def integrity(data: bytes) -> str:
    return "sha512-" + base64.b64encode(hashlib.sha512(data).digest()).decode()


def download(url: str = URL) -> bytes:
    """The tarball; EBI-style refused connections happen, so try a few times."""
    last: Exception | None = None
    for _ in range(ATTEMPTS):
        try:
            with urllib.request.urlopen(url, timeout=60) as response:  # noqa: S310 (fixed URL)
                return response.read()
        except OSError as exc:
            last = exc
    raise RuntimeError(f"could not download {url}: {last}")


def install(data: bytes, target: Path) -> None:
    """Check ``data`` and extract :data:`FILES` into ``target``, replacing it atomically."""
    if integrity(data) != INTEGRITY:
        raise RuntimeError(f"pdbe-molstar {VERSION}: checksum mismatch, not installed")
    target.parent.mkdir(parents=True, exist_ok=True)
    staging = Path(tempfile.mkdtemp(prefix=".molstar-", dir=target.parent))
    staging.chmod(0o755)  # mkdtemp's 0700 would hide it from the image's non-root user
    try:
        with tarfile.open(fileobj=io.BytesIO(data), mode="r:gz") as archive:
            for member, name in FILES.items():
                source = archive.extractfile(member)
                if source is None:
                    raise RuntimeError(f"{member} missing from the package")
                (staging / name).write_bytes(source.read())
        (staging / MARKER).write_text(VERSION + "\n")
        if target.exists():
            shutil.rmtree(target)
        os.replace(staging, target)
    finally:
        shutil.rmtree(staging, ignore_errors=True)


def installed_version(target: Path) -> str | None:
    marker = target / MARKER
    return marker.read_text().strip() if marker.is_file() else None


def main(argv: list[str]) -> int:
    target = Path(argv[1]) if len(argv) > 1 else DEFAULT_TARGET
    if installed_version(target) == VERSION and all((target / n).is_file() for n in FILES.values()):
        print(f"pdbe-molstar {VERSION} already in {target}")
        return 0
    install(download(), target)
    print(f"pdbe-molstar {VERSION} installed in {target}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
