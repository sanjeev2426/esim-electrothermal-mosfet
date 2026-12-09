"""Download the official pinned ngspice 47 Windows archive with checksum verification."""
from pathlib import Path
import hashlib
import socket
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
URL = "https://netactuate.dl.sourceforge.net/project/ngspice/ng-spice-rework/47/ngspice-47_64.7z"
EXPECTED = "59225971bd68cdd1199443649aa4615a9e6d684933f205ab49006a3942518f5a"

def main():
    directory = ROOT / "vendor" / "downloads"
    directory.mkdir(parents=True, exist_ok=True)
    final = directory / "ngspice-47_verified.7z"
    partial = final.with_suffix(".part")
    if final.exists() and hashlib.sha256(final.read_bytes()).hexdigest() == EXPECTED:
        print(f"Verified archive already available: {final}")
        return
    for attempt in range(4):
        offset = partial.stat().st_size if partial.exists() else 0
        headers = {"User-Agent": "eSim-Electrothermal-Research/1.0"}
        if offset:
            headers["Range"] = f"bytes={offset}-"
        request = urllib.request.Request(URL, headers=headers)
        try:
            with urllib.request.urlopen(request, timeout=30) as response:
                append = offset and response.status == 206
                if append and not response.headers.get("Content-Range", "").startswith(f"bytes {offset}-"):
                    raise RuntimeError("Unexpected Content-Range")
                with partial.open("ab" if append else "wb") as stream:
                    total = offset if append else 0
                    print(f"Download attempt {attempt+1}, starting at {total} bytes", flush=True)
                    while True:
                        chunk = response.read(65536)
                        if not chunk:
                            break
                        stream.write(chunk)
                        stream.flush()
                        total += len(chunk)
                    print(f"Received {total} bytes", flush=True)
            actual = hashlib.sha256(partial.read_bytes()).hexdigest()
            if actual != EXPECTED:
                raise RuntimeError(f"Checksum mismatch: {actual}")
            partial.replace(final)
            print(f"SHA256 verified: {EXPECTED}\n{final}", flush=True)
            return
        except (OSError, socket.timeout) as error:
            print(f"Download interrupted: {error}", flush=True)
    raise SystemExit("Download incomplete; rerun to resume")

if __name__ == "__main__":
    main()
