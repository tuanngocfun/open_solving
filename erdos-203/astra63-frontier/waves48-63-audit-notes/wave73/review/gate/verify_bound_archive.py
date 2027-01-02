"""Verify that the extracted Wave73 inputs are the exact archived bytes.
Does not imply any mathematical claim has been checked."""
import argparse
import hashlib
from pathlib import Path
import zipfile

SHA = "9c5b85c80cb0025737061cf291ee5d9e1811d7db6491b6a52cb7cc9de31f5021"

def verify(archive, extracted):
    if hashlib.sha256(archive.read_bytes()).hexdigest() != SHA:
        raise ValueError("W73 archive digest mismatch")
    with zipfile.ZipFile(archive) as z:
        expected = set(z.namelist())
        if len(expected) != len(z.infolist()) or z.testzip() is not None:
            raise ValueError("W73 archive integrity failure")
        actual = set()
        for p in extracted.rglob("*"):
            if p.is_symlink():
                raise ValueError("symlink in extracted package")
            if p.is_file():
                actual.add(p.relative_to(extracted).as_posix())
        if actual != expected:
            raise ValueError("extracted file set differs from archive")
        for name in sorted(expected):
            if extracted.joinpath(name).read_bytes() != z.read(name):
                raise ValueError("extracted bytes differ from archive: "+name)
    return len(expected)

def main():
    p = argparse.ArgumentParser()
    p.add_argument("archive", type=Path)
    p.add_argument("extracted", type=Path)
    a = p.parse_args()
    print(f"PASS {verify(a.archive,a.extracted)} archived members match exact extracted bytes")

if __name__ == "__main__":
    main()
