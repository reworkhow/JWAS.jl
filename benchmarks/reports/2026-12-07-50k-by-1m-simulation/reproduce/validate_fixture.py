"""Check the packed fixture's realized sizes and sample its decoded calls."""
import collections
import json
import math
from pathlib import Path
import struct
import sys

prefix = Path(sys.argv[1])
N, P = map(int, sys.argv[2:4])
sidecars = ("meta", "obsid.txt", "markerid.txt", "selected.i32", "mean.f32",
            "xpRinvx.f32", "afreq.f32", "jgb2")
files = {ext: Path(f"{prefix}.{ext}") for ext in sidecars}
stride = N // 4
assert N % 4 == 0
meta = dict(line.split("\t", 1) for line in files["meta"].read_text().splitlines())
assert (int(meta["nObs"]), int(meta["nMarkers"]), int(meta["stride_bytes"])) == (N, P, stride)
assert files["jgb2"].stat().st_size == P * stride
for sidecar in ("selected.i32", "mean.f32", "xpRinvx.f32", "afreq.f32"):
    assert files[sidecar].stat().st_size == 4 * P
for sidecar, expected in (("obsid.txt", N), ("markerid.txt", P)):
    with files[sidecar].open() as stream:
        assert sum(1 for _ in stream) == expected

def read_f32(stream, index):
    stream.seek(4 * index)
    return struct.unpack("<f", stream.read(4))[0]

samples = sorted(set(range(16)) | {i * (P - 1) // 63 for i in range(64)})
frequencies = []
lookup = [tuple(((byte >> step) & 3) for step in range(0, 8, 2)) for byte in range(256)]
with files["jgb2"].open("rb") as packed, files["mean.f32"].open("rb") as means, \
     files["xpRinvx.f32"].open("rb") as norms, files["afreq.f32"].open("rb") as afreq:
    for index in samples:
        packed.seek(index * stride)
        counts = collections.Counter(packed.read(stride))
        assert sum(counts.values()) == stride
        totals = [0] * 4
        for byte, count in counts.items():
            for dosage in lookup[byte]:
                totals[dosage] += count
        assert totals[3] == 0 and sum(totals) == N
        dosage_sum = totals[1] + 2 * totals[2]
        norm = totals[1] + 4 * totals[2] - dosage_sum**2 / N
        af = dosage_sum / (2 * N)
        assert math.isclose(dosage_sum / N, read_f32(means, index), rel_tol=1e-6)
        assert math.isclose(norm, read_f32(norms, index), rel_tol=1e-6)
        assert math.isclose(af, read_f32(afreq, index), rel_tol=1e-6)
        frequencies.append(af)
print(json.dumps(dict(individuals=N, markers=P, calls=N * P,
                      markers_independently_decoded=len(samples), sampled_min_freq=min(frequencies),
                      sampled_max_freq=max(frequencies),
                      packed_bytes=files["jgb2"].stat().st_size,
                      all_fixture_logical_bytes=sum(p.stat().st_size for p in files.values()),
                      packed_allocated_bytes=files["jgb2"].stat().st_blocks * 512,
                      all_fixture_allocated_bytes=sum(p.stat().st_blocks for p in files.values()) * 512),
                 indent=2))
