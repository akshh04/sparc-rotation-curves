"""Download and read SPARC (Lelli, McGaugh & Schombert 2016) data files.

SPARC home: https://astroweb.case.edu/SPARC/
Each ``<Galaxy>_rotmod.dat`` file gives, per radius, the observed rotation
velocity and the velocity contributions of gas, stellar disk and bulge. The
disk and bulge contributions are tabulated for a mass-to-light ratio of
1 Msun/Lsun at 3.6 micron, so they scale as sqrt(Upsilon).
"""

from __future__ import annotations

import io
import re
import urllib.request
import zipfile
from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

SPARC_URL = "https://astroweb.case.edu/SPARC/"
ROTMOD_ZIP = "Rotmod_LTG.zip"
TABLE_FILE = "SPARC_Lelli2016c.mrt"

# Paths are relative to the folder you run from (the repo root in normal use),
# so an installed copy does not write into site-packages.
PROJECT_ROOT = Path.cwd()
DEFAULT_DATA_DIR = PROJECT_ROOT / "data"


@dataclass
class Galaxy:
    """One SPARC rotation curve with its baryonic mass model."""

    name: str
    distance: float  # Mpc
    r: np.ndarray  # kpc
    v_obs: np.ndarray  # km/s
    v_err: np.ndarray  # km/s
    v_gas: np.ndarray  # km/s (signed: negative means net outward pull)
    v_disk: np.ndarray  # km/s at Upsilon_disk = 1
    v_bul: np.ndarray  # km/s at Upsilon_bulge = 1
    meta: dict = field(default_factory=dict)

    @property
    def has_bulge(self) -> bool:
        return bool(np.any(self.v_bul != 0))

    def v_baryon_sq(self, ups_disk: float, ups_bul: float) -> np.ndarray:
        """Signed squared baryonic velocity: V|V| keeps the sign of each term."""
        return (
            self.v_gas * np.abs(self.v_gas)
            + ups_disk * self.v_disk * np.abs(self.v_disk)
            + ups_bul * self.v_bul * np.abs(self.v_bul)
        )


# --------------------------------------------------------------------------
# Download
# --------------------------------------------------------------------------

def fetch(data_dir: Path = DEFAULT_DATA_DIR, force: bool = False) -> Path:
    """Download the SPARC rotmod archive and galaxy table into ``data_dir``."""
    data_dir = Path(data_dir)
    rotmod_dir = data_dir / "rotmod"
    table_path = data_dir / TABLE_FILE
    data_dir.mkdir(parents=True, exist_ok=True)

    if force or not table_path.exists():
        print(f"Downloading {SPARC_URL}{TABLE_FILE}")
        table_path.write_bytes(_download(SPARC_URL + TABLE_FILE))

    if force or not rotmod_dir.exists() or not any(rotmod_dir.glob("*_rotmod.dat")):
        print(f"Downloading {SPARC_URL}{ROTMOD_ZIP}")
        blob = _download(SPARC_URL + ROTMOD_ZIP)
        rotmod_dir.mkdir(parents=True, exist_ok=True)
        with zipfile.ZipFile(io.BytesIO(blob)) as zf:
            for member in zf.namelist():
                # Only plain file names; refuse anything that could escape the folder.
                if not re.fullmatch(r"[\w.+-]+_rotmod\.dat", member):
                    continue
                (rotmod_dir / member).write_bytes(zf.read(member))
    n = len(list(rotmod_dir.glob("*_rotmod.dat")))
    print(f"SPARC data ready in {data_dir} ({n} rotation curves)")
    return data_dir


def _download(url: str) -> bytes:
    req = urllib.request.Request(url, headers={"User-Agent": "sparcfit"})
    with urllib.request.urlopen(req, timeout=60) as resp:
        return resp.read()


# --------------------------------------------------------------------------
# Readers
# --------------------------------------------------------------------------

# Column order of SPARC_Lelli2016c.mrt (byte ranges as documented in its header).
_TABLE_COLUMNS = [
    ("Galaxy", 1, 11, str),
    ("T", 12, 13, int),
    ("D", 14, 19, float),
    ("e_D", 20, 24, float),
    ("f_D", 25, 26, int),
    ("Inc", 27, 30, float),
    ("e_Inc", 31, 34, float),
    ("L36", 35, 41, float),
    ("e_L36", 42, 48, float),
    ("Reff", 49, 53, float),
    ("SBeff", 54, 61, float),
    ("Rdisk", 62, 66, float),
    ("SBdisk", 67, 74, float),
    ("MHI", 75, 81, float),
    ("RHI", 82, 86, float),
    ("Vflat", 87, 91, float),
    ("e_Vflat", 92, 96, float),
    ("Q", 97, 99, int),
    ("Ref", 100, 113, str),
]

HUBBLE_TYPES = ["S0", "Sa", "Sab", "Sb", "Sbc", "Sc", "Scd", "Sd", "Sdm", "Sm", "Im", "BCD"]


def read_table(data_dir: Path = DEFAULT_DATA_DIR) -> dict[str, dict]:
    """Parse the SPARC galaxy table (fixed-width MRT) into {name: row}."""
    path = Path(data_dir) / TABLE_FILE
    lines = path.read_text(encoding="latin-1").splitlines()
    # Data rows follow the last dashed separator line.
    last_sep = max(i for i, ln in enumerate(lines) if ln.startswith("-----"))
    rows: dict[str, dict] = {}
    for ln in lines[last_sep + 1 :]:
        if not ln.strip():
            continue
        # The byte ranges in the file header do not match the actual row layout
        # (rows are wider), but every field is space-free, so split on whitespace.
        tokens = ln.split()
        if len(tokens) != len(_TABLE_COLUMNS):
            raise ValueError(f"Unexpected SPARC table row ({len(tokens)} fields): {ln!r}")
        row = {key: typ(tok) for (key, _a, _b, typ), tok in zip(_TABLE_COLUMNS, tokens)}
        row["Type"] = HUBBLE_TYPES[row["T"]] if row["T"] is not None else "?"
        rows[row["Galaxy"]] = row
    return rows


def read_rotmod(path: Path) -> Galaxy:
    """Read one ``*_rotmod.dat`` file."""
    path = Path(path)
    text = path.read_text(encoding="latin-1")
    m = re.search(r"Distance\s*=\s*([\d.]+)", text)
    distance = float(m.group(1)) if m else float("nan")
    arr = np.loadtxt(io.StringIO(text), comments="#", ndmin=2)
    name = path.name.removesuffix("_rotmod.dat")
    return Galaxy(
        name=name,
        distance=distance,
        r=arr[:, 0],
        v_obs=arr[:, 1],
        v_err=arr[:, 2],
        v_gas=arr[:, 3],
        v_disk=arr[:, 4],
        v_bul=arr[:, 5],
    )


def load_galaxy(name: str, data_dir: Path = DEFAULT_DATA_DIR, table: dict | None = None) -> Galaxy:
    path = Path(data_dir) / "rotmod" / f"{name}_rotmod.dat"
    if not path.exists():
        raise FileNotFoundError(
            f"No rotation curve for '{name}' in {path.parent}. "
            "Run `python -m sparcfit fetch` first, or check the name with `python -m sparcfit list`."
        )
    gal = read_rotmod(path)
    table = table if table is not None else read_table(data_dir)
    gal.meta = table.get(name, {})
    return gal


def galaxy_names(data_dir: Path = DEFAULT_DATA_DIR) -> list[str]:
    files = sorted((Path(data_dir) / "rotmod").glob("*_rotmod.dat"))
    return [f.name.removesuffix("_rotmod.dat") for f in files]


def select_sample(
    data_dir: Path = DEFAULT_DATA_DIR,
    max_quality: int = 2,
    min_inclination: float = 30.0,
    min_points: int = 5,
) -> list[Galaxy]:
    """Load the galaxies passing the usual SPARC quality cuts."""
    table = read_table(data_dir)
    out = []
    for name in galaxy_names(data_dir):
        row = table.get(name)
        if row is None:
            continue
        if row["Q"] is not None and row["Q"] > max_quality:
            continue
        if row["Inc"] is not None and row["Inc"] < min_inclination:
            continue
        gal = load_galaxy(name, data_dir, table)
        if len(gal.r) < min_points:
            continue
        out.append(gal)
    return out
