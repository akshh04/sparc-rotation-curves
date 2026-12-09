"""sparcfit: fit dark-matter halo models to SPARC galaxy rotation curves."""

from .data import Galaxy, fetch, load_galaxy, select_sample
from .fit import FitResult, compare, fit_all_models, fit_galaxy
from .models import MODELS

__all__ = [
    "Galaxy",
    "FitResult",
    "MODELS",
    "compare",
    "fetch",
    "fit_all_models",
    "fit_galaxy",
    "load_galaxy",
    "select_sample",
]
__version__ = "0.1.0"
