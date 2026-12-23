"""Open the default calibration from the source folder or installed wheel."""
from importlib import resources


def _open_default():
    return resources.files("pulsefit").joinpath("data/masterSpline.csv").open("r", encoding="ascii")
