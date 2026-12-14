"""Recover P16–G16 case inputs offline from the two original Lund reports."""
from hashlib import sha256
from pathlib import Path
import argparse
import check_inputs
import continuation
import read
import read_outputs

EXPECTED = {
    "p16.csv": "a058f0bed0b63931863181fb86657c48db7480d65c65f0352982c180a39db1c4",
    "p16_inputs.csv": "c6620ae6cd76444ab5219cc60b24158369cf1963e8f1ee33651496f5e94f7b13",
    "continuation.csv": "06c16ea50fa24f87d9e736076e28542a0f91eb370f3475d846ecc99485e5b13b",
    "outputs.csv": "890a9ba405fc6d9b9e40a9842879924ea2e7dfc5926878ebc344c028a6012f18",
}


def prepare(folder):
    target = Path(__file__).resolve().parents[5] / "out/development/p16/inputs"
    target.mkdir(parents=True, exist_ok=True)
    for name, extract in [
        ("p16.csv", read.extract),
        ("p16_inputs.csv", lambda source: check_inputs.check(source, target)),
        ("continuation.csv", continuation.extract),
        ("outputs.csv", read_outputs.extract),
    ]:
        data = extract(folder).encode("ascii")
        if sha256(data).hexdigest() != EXPECTED[name]:
            raise ValueError(f"Review plot calibration before using {name}")
        path = target / name
        if path.exists() and path.read_bytes() != data:
            raise FileExistsError(f"Preserving modified input {path}")
        path.write_bytes(data)
        print(f"Verified {len(data.splitlines()) - 1} rows in {name}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path, help="Directory containing p16t.pdf and data3192.pdf")
    prepare(parser.parse_args().folder)
