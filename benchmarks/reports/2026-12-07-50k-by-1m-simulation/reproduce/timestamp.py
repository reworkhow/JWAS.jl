import sys
import subprocess
import time
from pathlib import Path

log = Path(sys.argv[1])
if log.exists():
    raise SystemExit(f"Refusing to replace {log}")
with log.open("x", buffering=1) as out:
    with subprocess.Popen(sys.argv[2:], stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                          text=True, encoding="utf-8", errors="replace") as proc:
        start = time.monotonic()
        for line in proc.stdout:
            out.write(f"{time.monotonic() - start:.6f}\t{line}")
        raise SystemExit(proc.wait())
