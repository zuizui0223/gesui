#!/usr/bin/env python3
"""Verify all archived bytes and restore the split ZIP. No third-party dependencies."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

ROOT = Path(__file__).resolve().parent

def check(data, record):
    if len(data) != record["bytes"]:
        raise ValueError(f"size mismatch: {record}")
    if hashlib.sha256(data).hexdigest() != record["sha256"]:
        raise ValueError(f"SHA256 mismatch: {record}")
    git_hash = hashlib.sha1(f"blob {len(data)}\0".encode() + data).hexdigest()
    if git_hash != record["git_blob_sha1"]:
        raise ValueError(f"Git blob SHA1 mismatch: {record}")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "restored")
    parser.add_argument("--verify-only", action="store_true")
    args = parser.parse_args()
    manifest = json.loads((ROOT / "MANIFEST.json").read_text(encoding="utf-8"))
    archives = manifest["archives"]
    if len(archives) != manifest["archive_count"]:
        raise ValueError("archive count mismatch")
    for record in archives:
        if "parts" in record:
            parts = []
            for part in record["parts"]:
                data = (ROOT / part["path"]).read_bytes()
                check(data, part)
                parts.append(data)
            data = b"".join(parts)
        else:
            data = (ROOT / record["path"]).read_bytes()
        check(data, record)
        with zipfile.ZipFile(io.BytesIO(data)) as z:
            bad = z.testzip()
            if bad is not None or len(z.namelist()) != record["zip_entries"]:
                raise ValueError(f"ZIP integrity failure: {record['name']}: {bad}")
        if not args.verify_only:
            args.out.mkdir(parents=True, exist_ok=True)
            target = args.out / record["name"]
            if target.exists():
                check(target.read_bytes(), record)
            else:
                with target.open("xb") as f:
                    f.write(data)
        print(f"OK {record['name']} ({len(data):,} bytes)")
    print(f"Verified {len(archives)} archives. No ecological model was rerun.")

if __name__ == "__main__":
    main()
