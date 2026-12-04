"""
Build the zip to share with the lab: the template's code (../../first_above_berm_template/) plus the example data
(kept on D:, not in git).

    python HAT_first_above_berm_template_zip.py

Writes D:/research/UNC/lab_share/first_above_berm_template.zip, and refreshes the unzipped copy beside it. The
template folder in the repo holds the code; edit it there, then rebuild.

Author:  Hannah A. Henry, Coastal Environmental Change Lab,
         University of North Carolina at Chapel Hill
Contact: hahenry@unc.edu
Version: 2026-12-02
"""
import shutil
import tempfile
from pathlib import Path

HERE = Path(__file__).resolve().parents[2] / "first_above_berm_template"
SHARE = Path("D:/research/UNC/lab_share")
EXAMPLE = SHARE / "first_above_berm_template" / "example_data"  # 3 Hatteras domains (GIS 30, 45, 59 as 1-3)
NAME = "first_above_berm_template"
SKIP = {"__pycache__"}


def main():
    if not (EXAMPLE / "elevation").is_dir():
        raise SystemExit(f"Example data not found: {EXAMPLE}")
    with tempfile.TemporaryDirectory() as tmp:
        stage = Path(tmp) / NAME
        stage.mkdir()
        for path in HERE.iterdir():
            if path.name not in SKIP and path.is_file():
                shutil.copy2(path, stage / path.name)
        shutil.copytree(EXAMPLE, stage / "example_data",
                        ignore=shutil.ignore_patterns("first_above_berm_review", "no_road.npz"))
        archive = shutil.make_archive(str(SHARE / NAME), "zip", tmp, NAME)
        # the unzipped copy beside the zip: code replaced, example data kept
        for path in stage.iterdir():
            if path.is_file():
                shutil.copy2(path, SHARE / NAME / path.name)
    print(f"wrote {archive}")


if __name__ == "__main__":
    main()
