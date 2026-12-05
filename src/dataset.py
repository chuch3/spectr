import argparse
import csv
import sys
from pathlib import Path

import numpy as np
import scipy.io as sio

"""
Dataset conversion to .csv based on from the ESP-Fi-HAR repository

Reference: [link](https://github.com/AutoSmartGroup/ESP-Fi-HAR/blob/main/Model%20Code/dataset.py)
"""

REPO_ROOT = Path(__file__).resolve().parents[1]
DEFAULT_SRC = REPO_ROOT / "dataset" / "ESP-Fi-HAR" / "Model Code" / "Data"
DEFAULT_DST = DEFAULT_SRC.parent / "Data_csv"
MANIFEST_FIELDS = [
    "relative_path",
    "split",
    "activity",
    "label",
    "scenario",
    "participant",
    "activity_id",
    "trial",
    "rows",
    "cols",
]


class ESP_Fi_HAR_Dataset:
    """
    ESP-Fi HAR Dataset

    Directory structure:
    root_dir/
        train_amp/
            arm_wave/
            fall/
            jump/
            run/
            squat/
            turn/
            walk/
        test_amp/
            arm_wave/
            fall/
            jump/
            run/
            squat/
            turn/
            walk/

    Each .mat file should contain:
        CSIamp: ndarray with shape (950, 52) or (52, 950)

    Output:
        x: Tensor of shape (1, 950, 52)
        y: LongTensor label
    """

    def __init__(
        self,
        src: Path,
        dst: Path,
    ):
        """
        Args:
            src (str): Root directory of ESP-Fi HAR dataset (.mat)
            dst (str): Destination directory of converted ESP-Fi HAR dataset (.csv)
        """
        self.shape = (950, 52)
        self.src = src
        self.dst = dst

        self.modal = "CSIamp"
        self.splits = ["train_amp", "test_amp"]
        self.activities = ["arm_wave", "fall", "jump", "run", "squat", "turn", "walk"]
        self.modal

        self.data = []
        self.labels = []

    def _load_sample(self, mat_path: Path) -> np.ndarray:
        """Load one .mat file and return a (950, 52) float64 array."""
        mat = sio.loadmat(mat_path)

        if self.modal not in mat:
            keys = sorted(k for k in mat if not k.startswith("__"))
            raise KeyError(f"'{self.modal}' not found (keys: {keys})")

        x = np.asarray(mat[self.modal], dtype=np.float64)

        if x.shape == self.shape:
            pass
        elif x.shape == self.shape[::-1]:  # Dimension (x, y)[::-1] is (y, x)
            x = x.T
        else:
            raise ValueError(f"Unexpected shape {x.shape} in {mat_path}")

        if not np.isfinite(x).all():
            raise ValueError("contains NaN or infinite values")

        return x

    def _parse_metadata(self, rel_path: Path) -> dict[str, object]:
        """Parse each .csv into manifest fields."""
        parts = rel_path.parts
        if len(parts) != 3:
            raise ValueError(f"unexpected path layout: {rel_path}")

        split, activity, filename = parts
        stem_fields = filename.rsplit(".", 1)[0].split("-")
        if len(stem_fields) != 4:
            raise ValueError(f"expected X-Y-Z-M filename, got {filename}")

        scenario, participant, activity_id, trial = (int(v) for v in stem_fields)

        # The Z field in this copy of the data does not match the README table
        # (e.g. walk files use Z=2), so both are recorded instead of being cross-validated.

        try:
            label = self.activities.index(activity)
        except ValueError:
            label = -1

        return {
            "relative_path": rel_path.with_suffix(".csv").as_posix(),
            "split": split,
            "activity": activity,
            "label": label,
            "scenario": scenario,
            "participant": participant,
            "activity_id": activity_id,
            "trial": trial,
        }

    def write_csv(self, x: np.ndarray, out_path: Path, precision: int) -> None:
        """Write the raw amplitude matrix as a headerless CSV."""
        out_path.parent.mkdir(parents=True, exist_ok=True)
        np.savetxt(out_path, x, delimiter=",", fmt=f"%.{precision}g")

    def write_manifest(self) -> int:
        """Write manifest.csv by scanning the converted CSV tree."""
        dst = self.dst

        csv_files = sorted(dst.glob("*/*/*.csv"))
        manifest_path = dst / "manifest.csv"

        with manifest_path.open("w", newline="", encoding="utf-8") as fh:
            writer = csv.DictWriter(fh, fieldnames=MANIFEST_FIELDS)
            writer.writeheader()
            for path in csv_files:
                writer.writerow(self._parse_metadata(path.relative_to(dst)))

        print(f"Manifest: {manifest_path} ({len(csv_files)} rows)")
        return len(csv_files)

    def convert_to_csv(
        self,
        precision: int = 6,
        overwrite: bool = False,
        manifest: bool = True,
    ) -> list[tuple[Path, str]]:
        src = self.src
        dst = self.dst
        """Convert every .mat file under src, mirroring the tree under dst."""
        if not src.is_dir():
            raise FileNotFoundError(f"source directory not found: {src}")

        mat_files = sorted(src.glob("*/*/*.mat"))
        if not mat_files:
            raise FileNotFoundError(f"no .mat files found under {src}")

        failures: list[tuple[Path, str]] = []
        counts: dict[tuple[str, str], int] = {}

        for index, mat_path in enumerate(mat_files, start=1):
            rel_path = mat_path.relative_to(src)
            out_path = dst / rel_path.with_suffix(".csv")
            split, activity = rel_path.parts[0], rel_path.parts[1]
            counts[(split, activity)] = counts.get((split, activity), 0) + 1

            try:
                x = self._load_sample(mat_path)
                self.write_csv(x, out_path, precision)
            except Exception as exc:
                failures.append((mat_path, str(exc)))
                print(f"FAILED {mat_path}: {exc}", file=sys.stderr)
                continue

            if index % 50 == 0 or index == len(mat_files):
                print(f"  [{index}/{len(mat_files)}] {rel_path}")

        written = self.write_manifest()
        print()
        print(f"Source: {src}")
        print(f"Output: {dst}")
        print(f"Failed: {len(failures)}")
        print(f"Manifest Total: {written}")

        for split in self.splits:
            detail = ", ".join(
                f"{activity}={counts.get((split, activity), 0)}"
                for activity in self.activities
            )
            print(f"- {split}: {detail}")

        return failures


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Convert ESP-Fi HAR .mat files to CSV, preserving the tree."
    )
    parser.add_argument(
        "--src",
        type=Path,
        default=DEFAULT_SRC,
        help=f"source Data directory (default: {DEFAULT_SRC})",
    )
    parser.add_argument(
        "--dst",
        type=Path,
        default=DEFAULT_DST,
        help=f"output directory (default: {DEFAULT_DST})",
    )
    parser.add_argument(
        "--precision",
        type=int,
        default=6,
        help="significant digits written per value (default: 6)",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="replace existing CSV files",
    )
    parser.add_argument(
        "--no-manifest",
        action="store_true",
        help="do not write manifest.csv",
    )
    args = parser.parse_args(argv)

    if args.precision < 1:
        parser.error("--precision must be >= 1")

    try:
        dataset = ESP_Fi_HAR_Dataset(args.src, args.dst)
        err = dataset.convert_to_csv(
            precision=args.precision,
            overwrite=args.overwrite,
            manifest=not args.no_manifest,
        )
    except (FileNotFoundError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1

    return 1 if err else 0


if __name__ == "__main__":
    raise SystemExit(main())
