"""Open the same calibration from a source checkout or installed wheel."""
from importlib import resources
from pathlib import Path


def _open_default():
    packaged = resources.files("pulsefit").joinpath("data", "masterSpline.csv")
    if packaged.is_file():
        return packaged.open("r", encoding="ascii")
    # The source tree shares the portable calibration with the C++ project.
    source = Path(__file__).resolve().parents[1] / "data/templates/masterSpline.csv"
    return source.open("r", encoding="ascii")
