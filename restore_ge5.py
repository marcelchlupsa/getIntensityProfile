"""Recreate original GE5 scans from the raw NPZs without overwriting data."""
from hashlib import sha256
from pathlib import Path

import numpy as np


def restore(root):
    folder = root / "npz"
    originals = root / "ge5"
    originals.mkdir(exist_ok=True)
    for line in (folder / "SHA256SUMS").read_text(encoding="ascii").splitlines():
        expected, name = line.split()
        if Path(name).name != name or not name.endswith(".edf.ge5"):
            raise ValueError(name)
        path = originals / name
        digest = sha256()
        if path.exists():
            with path.open("rb") as src:
                for chunk in iter(lambda: src.read(1024 * 1024), b""):
                    digest.update(chunk)
        else:
            with np.load(folder / (name + ".npz"), allow_pickle=False) as data:
                header, frames = data["header"], data["frames"]
            if (header.shape != (8192,) or header.dtype != np.uint8
                    or frames.shape not in ((10, 2048, 2048), (40, 2048, 2048))
                    or frames.dtype != np.dtype("<u2")):
                raise ValueError(f"Invalid arrays for {name}")
            digest.update(header)
            digest.update(frames)
            if digest.hexdigest() == expected:
                with path.open("xb") as dst:
                    header.tofile(dst)
                    frames.tofile(dst)
        if digest.hexdigest() != expected:
            raise ValueError(f"SHA-256 mismatch for {name}")
        print("Verified", name)


if __name__ == "__main__":
    restore(Path(__file__).resolve().parent)
