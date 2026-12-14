"""Expand archived numerical tables and verify the released uncompressed bytes."""
from pathlib import Path
import hashlib
import lzma

DATA = Path(__file__).resolve().parent / "data"
DIGESTS = {
    "detection": "ccaba5ec38f4fac8143bdf6f89b044efc792b70ecfd3ca3184cc7058fd9fea39",
    "traces": "a9ae93247441606c568cd4340e4742daff8ab8a955d46a5df8c7f6ed9454efba",
    "water_profiles": "2992591494b9499d121dc35550de2da91f871d3e920f1984bfd2af545f3d8327",
}
for name, expected in DIGESTS.items():
    raw = lzma.decompress((DATA / (name + ".csv.xz")).read_bytes())
    if hashlib.sha256(raw).hexdigest() != expected:
        raise ValueError("Digest mismatch: " + name)
    (DATA / (name + ".csv")).write_bytes(raw)
    print("Verified and expanded:", name)
