"""Downloading the FCMP input files into data/raw/ and verifying them.

Sources (pinned to one commit of the authors' repository) are listed in
metadata/sources.tsv; expected SHA-256 checksums are in metadata/checksums.sha256.
Files already present are not downloaded again, but are always re-verified.
Raw files are made read-only so the analysis cannot change them.
"""
import csv
import hashlib
import sys
import urllib.request
from pathlib import Path

RAW = Path("data/raw")
SOURCES = Path("metadata/sources.tsv")
CHECKSUMS = Path("metadata/checksums.sha256")


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    RAW.mkdir(parents=True, exist_ok=True)
    expected = {}
    for line in CHECKSUMS.read_text().splitlines():
        if line.strip():
            digest, path = line.split(maxsplit=1)
            expected[path.strip()] = digest

    failed = []
    with SOURCES.open(newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            dest = RAW / row["file"]
            key = dest.as_posix()
            if not dest.exists():
                print(f"downloading {row['file']} ...")
                tmp = dest.with_suffix(dest.suffix + ".part")
                urllib.request.urlretrieve(row["url"], tmp)
                tmp.rename(dest)
                dest.chmod(0o444)
            digest = sha256(dest)
            if key not in expected:
                failed.append(f"{key}: no expected checksum in {CHECKSUMS}")
            elif digest != expected[key]:
                failed.append(f"{key}: checksum mismatch")
            else:
                print(f"ok  {key}")

    if failed:
        sys.exit("verification failed:\n  " + "\n  ".join(failed))
    print("all input files present and verified")


if __name__ == "__main__":
    main()