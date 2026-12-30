# fa_networkflow

**fa_networkflow** is a Python package for spectroscopic fiber assignment on the Jiao Tong University Spectroscopic Telescope (JUST). It provides focal-plane geometry utilities, greedy assignment, a min-cost-flow (MCF) solver with fiber-collision constraints, and an optional single-tile calibration mode that reserves fibers for standard stars and blank skies. The design takes inspiration from the [DESI fiberassign](https://github.com/desihub/fiberassign) package and SDSS method (Blanton et al. 2003).

The repository and inner library directory are named `fa_networkflow`. `setup.py` still registers the pip distribution name `JUST_fiberassign`.

## Features

- **Focal-plane geometry**: fiber positions, plate scale, RA/Dec ↔ focal-plane (x, y) transforms, and tile coverage masks; instrument data in `parameters/`.
- **Greedy assignment**: fast per-tile assignment with priority, subpriority, patrol radius, and minimum target separation.
- **Network-flow assignment**: min-cost-flow optimization with in-graph collision gadgets, iterative forbidden-assignment repair for overlapping tile groups, and pairwise post-solve collision cleanup.
- **Single-tile MCF pipeline**: memory-friendly per-tile processing over multi-pass surveys, with HEALPix-split Merged Target Lists (MTL), resume from existing output, and per-tile timeout fallback (fast MCF without collision gadgets, then pairwise repair).
- **Calibration quotas**: optional single-tile MCF that assigns galaxies together with standard stars and blank skies. Default quotas are 2% of fibers for standards and 8% for skies. Galaxy `PRIORITY` / `SUBPRIORITY` set the science cost; calibration targets use zero weight.
- **Survey analysis tools**: completeness studies and galaxy-cluster aperture sky-coverage estimates.

## Package layout

```
fa_networkflow/
├── fa_networkflow/             # Core library
│   ├── __init__.py
│   ├── greedy_assign.py        # Greedy fiber assignment
│   ├── network_flow.py         # Min-cost-flow solver and collision handling
│   ├── calibration_flow.py     # Single-tile MCF with standard-star and sky quotas
│   ├── fba_single_tile.py      # Single-tile MCF helpers (`fba_onetile`, decollided and calibration variants)
│   ├── utils.py                # Geometry, tile masks, I/O helpers
│   └── parameters.py           # Tile radii, patrol radius, collision separation
├── scripts/                    # Command-line workflows
│   ├── assign_targets.py       # Greedy assignment + completeness
│   ├── mcf_singletiles.py      # Single-tile MCF over multiple passes (timeout fallback)
│   ├── mcf_singletiles_decollided.py  # MCF with decolliding pre-filter (uses `fba_single_tile`)
│   ├── group_sky_coverage/
│   │   └── cal_aperture_coverage.py   # Cluster aperture coverage analysis
│   └── run_assign.pbs          # Example PBS job script
├── parameters/                 # Instrument data (fiberpos.csv, platescale.txt, rzsn.txt)
├── input/                      # Example tile-layout inputs
│   └── set_tiles/
├── nb/                         # Jupyter notebooks (development / analysis)
│   └── mcf_singletiles_with_calibration.ipynb
├── requirements.txt
├── MANIFEST.in
└── setup.py
```

## Requirements

- **Python**: >= 3.7
- **Core dependencies** (installed by `pip install -e .` or `pip install -r requirements.txt`):
  - `numpy` >= 1.19.0
  - `scipy` >= 1.7.0
  - `astropy` >= 4.0
  - `pandas` >= 1.3.0 — reads `parameters/fiberpos.csv`
  - `networkx` >= 2.6 — min-cost-flow solver
  - `healpy` >= 1.14.0 — HEALPix pixelization for MTL workflows (`fba_single_tile.py`, `mcf_singletiles*.py`)
- **Optional**:
  - `matplotlib` >= 3.3.0 — visualization and completeness scripts (`pip install -e ".[visualization]"`)

`requirements.txt` lists core dependencies plus optional `matplotlib`.

```bash
pip install -e .
```

## Installation

### From a local clone

```bash
git clone git@github.com:zjdingastro/fa_networkflow.git
cd fa_networkflow

# Installs the distribution currently named JUST_fiberassign in setup.py
pip install -e .

# Include matplotlib for plotting scripts
pip install -e ".[visualization]"
```

Library modules import each other by bare names (`from utils import ...`, `from parameters import ...`). The reliable way to use the library is to put the inner directory on `PYTHONPATH`:

```bash
export PYTHONPATH="/path/to/fa_networkflow/fa_networkflow:${PYTHONPATH}"
```

`fa_networkflow/__init__.py` currently imports `from .assign import assign_targets_greedy`, while the greedy module file is `greedy_assign.py`. Importing the package as `import fa_networkflow` therefore fails until that import is updated. Direct imports from the inner directory (`from greedy_assign import assign_targets_greedy`) work.

### Using scripts without installing

Scripts under `scripts/` import modules from the inner library directory. Several scripts still append hardcoded paths from earlier package names:

| Script | Current `sys.path` entry |
|--------|--------------------------|
| `assign_targets.py` | `/home/zjding/fiberassignment/algorithm` and `from assign import assign_targets_greedy` |
| `mcf_singletiles.py` | `/home/zjding/installed_packages/JUST_fiberassign/JUST_fiberassign/` |
| `mcf_singletiles_decollided.py` | `/home/zjding/installed_packages/JUST_fiberassign/JUST_fiberassign/` |
| `group_sky_coverage/cal_aperture_coverage.py` | `/home/zjding/installed_packages/JUST_fiberassign/JUST_fiberassign/` |

Set `PYTHONPATH` to this clone's inner library before running a script, and edit the hardcoded path in the script if that location does not exist:

```bash
export PYTHONPATH="/path/to/fa_networkflow/fa_networkflow:${PYTHONPATH}"
python scripts/mcf_singletiles.py --help
python scripts/mcf_singletiles_decollided.py --help
```

## Core library (`fa_networkflow/`)

| Module | Description |
|--------|-------------|
| `greedy_assign.py` | `assign_targets_greedy()` — greedy assignment on the focal plane using patrol radius and minimum target separation. |
| `network_flow.py` | Builds the assignment graph, runs `networkx.min_cost_flow`, `solve_tile_group()` for overlapping tiles, forbidden-assignment repair, and `aggregate_group_assignments_with_pairwise_repair()`. `check_collision_constraints()` and `extract_assigned_targets_from_flow()` accept `source_nodes` so calibration graphs with extra sources can be read. |
| `calibration_flow.py` | Single-tile MCF with mandatory standard-star and sky quotas. `calibration_quotas()` converts fiber count and fractions into integer quotas (`ceil`). `solve_single_tile_with_calibration()` repairs collisions while preserving those quotas; `eval_workers > 1` uses a multiprocessing pool. |
| `fba_single_tile.py` | Per-tile MCF helpers: `fba_onetile()` (standard, or calibration when `standard_star_mtl` and `sky_mtl` are given), `fba_onetile_decollided()` (priority-weighted pre-filter), and `load_skies_from_healpix()`. |
| `utils.py` | Fiber positions and plate scale from `parameters/`, coordinate transforms (`radec2xy`, `xy2radec`), tile/target masks, neighboring-fiber pairs, overlapped-tile grouping, and FITS output (`write_fba_onetile`). |
| `parameters.py` | Instrument constants: tile inner/outer radius, patrol radius, collision separation (15.625 arcsec ≈ 2 mm on focal plane). |

### Quick example (greedy assignment)

```python
import numpy as np
from greedy_assign import assign_targets_greedy
from utils import get_fiberpos, radec2xy
from parameters import R_PATROL

fibers_xy = get_fiberpos()
tile_ra, tile_dec = 35.0, 15.0

# Project targets onto the focal plane
target_ra = np.array([...])
target_dec = np.array([...])
target_x, target_y = radec2xy(tile_ra, tile_dec, target_ra, target_dec)
targets_pos = np.column_stack([target_x, target_y])

priorities = np.ones(len(target_ra))
subpriorities = np.random.rand(len(target_ra))
target_ids = np.arange(len(target_ra))

assigned_ids = assign_targets_greedy(
    fibers_xy, targets_pos, target_ids, priorities, subpriorities,
    radius=R_PATROL, minimum_separation=2.0,
)
```

### Calibration assignment

Pass both a standard-star catalog and a blank-sky catalog to `fba_onetile()`. Both catalogs need the MTL columns `TARGETID`, `RA`, `DEC`, `PRIORITY`, and `SUBPRIORITY`. If only one of the two catalogs is given, `fba_onetile()` raises `ValueError`. When calibration catalogs are present and `max_iterations` is omitted, the solver uses 10 repair iterations.

```python
from utils import get_fiberpos, find_neighboring_fibers, write_fba_onetile
from fba_single_tile import fba_onetile, load_skies_from_healpix
from parameters import TILE_OUTER_RADIUS_DEG

fiberpos_xy = get_fiberpos()
neighboring_fiber_pairs = find_neighboring_fibers(
    fiberpos_xy, patrol_center_separation=12.0
)

sky_mtl = load_skies_from_healpix(
    tile_ra, tile_dec, sky_dir, 1.2 * TILE_OUTER_RADIUS_DEG,
    nside=16, nest=False,
)

fba_result, targets_id_list_alltiles = fba_onetile(
    tile_ra, tile_dec, tile_id, gal_mtl,
    neighboring_fiber_pairs, fiberpos_xy, eval_workers=1,
    max_iterations=10,
    standard_star_mtl=standard_mtl,
    sky_mtl=sky_mtl,
    standard_fraction=0.02,
    sky_fraction=0.08,
    max_eval_options=8,
)

assigned_targets_id = []
assigned_fiber_id = []
for target_id, node in fba_result["target_to_fiber"].items():
    assigned_targets_id.append(int(target_id))
    assigned_fiber_id.append(int(str(node).rsplit("_fiber_", 1)[1]))

write_fba_onetile(
    tile_id=f"tile_{tile_id}",
    assigned_targets_id=assigned_targets_id,
    assigned_fiber_id=assigned_fiber_id,
    targets_id_list_alltiles=targets_id_list_alltiles,
    out_fits_path=f"fba_tile_{tile_id}.fits",
    target_classes=fba_result["target_classes"],
    quota_metadata={
        "NSTDREQ": fba_result["required_standard_count"],
        "NSKYREQ": fba_result["required_sky_count"],
        "STDFRAC": 0.02,
        "SKYFRAC": 0.08,
        "GALPRI": fba_result["galaxy_priority_sum"],
    },
)
```

`load_skies_from_healpix()` reads files named `sky_healpix_<PIXID>.fits` with a 5-digit pixel ID. The calibration result dictionary includes `target_classes` (`SCIENCE` / `STANDARD` / `SKY`), `class_counts`, `required_standard_count`, `required_sky_count`, and `galaxy_priority_sum`.

See `nb/mcf_singletiles_with_calibration.ipynb` for a worked single-tile example. That notebook currently points `sys.path` at a local `fa-netflow` checkout; change it to this repository's `fa_networkflow/fa_networkflow/` directory.

## Scripts (`scripts/`)

The command-line MCF scripts assign science targets only. Calibration quotas are available through the library and the calibration notebook.

### `assign_targets.py` — greedy assignment and completeness

Runs greedy fiber assignment in parallel over a tile list, then estimates assignment completeness vs. magnitude limit. Requires **matplotlib** (`pip install -e ".[visualization]"`).

```bash
export PYTHONPATH="/path/to/fa_networkflow/fa_networkflow:${PYTHONPATH}"
python scripts/assign_targets.py --ncores 8
```

The script currently imports `from assign import assign_targets_greedy`. The library file is `greedy_assign.py`, so that import must be updated, or an `assign.py` module must be on `PYTHONPATH`.

Run from a working directory that contains:

- `./tiles.fits` — tile centers and IDs
- `./catalog/DESIDR9_galaxy_ngc_rmagcut*.fits` — galaxy catalogs for several `rmagcut` values

Writes `./output/assigned_gal_id_DESIDR9_ngc_rmagcut*.npz` and `./output/completeness_diffmagcut.txt`.

### `mcf_singletiles.py` — single-tile min-cost-flow assignment

Processes one tile at a time to limit memory use. Supports multi-pass surveys, HEALPix-split MTL catalogs, resume from existing output FITS, priority degradation for already-assigned targets, and per-tile timeout fallback (fast MCF without collision gadgets, then pairwise repair).

```bash
export PYTHONPATH="/path/to/fa_networkflow/fa_networkflow:${PYTHONPATH}"
python scripts/mcf_singletiles.py \
  --rmagcut 20.5 --Npasses 3 \
  --ra0 30 --ra1 40 --dec0 10 --dec1 20 \
  --n_workers 8 --eval_workers 1 \
  --max_iterations 3 --mcf_timeout_sec 240 \
  --rand_seed 3 --nside 32
```

The script currently hardcodes input/output paths under `dir_root` in `main()`; edit that variable for your mock data layout.

Key options:

| Option | Default | Description |
|--------|---------|-------------|
| `--Npasses` | 3 | Number of survey passes (tiles with `PASS < Npasses`) |
| `--eval_workers` | 1 | Workers inside collision-repair evaluation (use 1 on batch systems) |
| `--max_iterations` | 3 | Forbidden-assignment repair iterations inside `solve_tile_group` |
| `--mcf_timeout_sec` | 240 | Per-tile timeout; falls back to no-gadget solve + pairwise repair |
| `--no_resume` | off | Ignore existing `fba_tile_*.fits` and restart |
| `--nside` | 32 | HEALPix nside for on-disk MTL pixel files |

### `mcf_singletiles_decollided.py` — MCF with decolliding

Same multi-pass workflow as above, but uses `fba_onetile_decollided()` from `fba_single_tile.py` to pre-filter a priority-weighted collision-free target subset before MCF. Tile logic and timeouts are handled in the script:

- **`fba_onetile_decollided` timeout** (default 10 s): fall back to `fba_onetile()` (standard MCF + pairwise repair).
- **Fallback timeout** (default 180 s): if `fba_onetile` also fails, the tile is skipped and recorded in `fba_skipped_tiles.txt`.
- Decollided timeouts are logged in `fba_decollided_timeout_tiles.txt`.

```bash
export PYTHONPATH="/path/to/fa_networkflow/fa_networkflow:${PYTHONPATH}"
python scripts/mcf_singletiles_decollided.py \
  --input_mockpath "/path/to/lightcone.fits" \
  --input_tilepath "/path/to/tiles_4passes.fits" \
  --output_fba_path "/path/to/fba/output/" \
  --mock_version "v1" \
  --ra0 30 --ra1 40 --dec0 10 --dec1 20 \
  --Npasses 3 \
  --n_workers 8 --eval_workers 1 \
  --max_iterations 3 --rand_seed 100 --nside 32
```

Output is written under `{output_fba_path}{Npasses}passes/{N_tiles}tiles_{ra0}ra{ra1}_{dec0}dec{dec1}/seed{rand_seed}/`.

### `group_sky_coverage/cal_aperture_coverage.py` — cluster aperture coverage

Monte Carlo estimate of the sky fraction covered by galaxy-cluster apertures as a function of mass, redshift, and aperture radius. Requires **matplotlib**. The cluster catalog path is hardcoded in `main()`; edit `ifile` for your data.

```bash
export PYTHONPATH="/path/to/fa_networkflow/fa_networkflow:${PYTHONPATH}"
python scripts/group_sky_coverage/cal_aperture_coverage.py \
  --LOG_MASS_THRESHOLD 14.0 --R_AP_DEFAULT 8.0 --Z_MIN 0.0 --Z_MAX 1.25
```

| Option | Default | Description |
|--------|---------|-------------|
| `--LOG_MASS_THRESHOLD` | 14.0 | log10 cluster mass cut (Msun/h) |
| `--R_AP_DEFAULT` | 8.0 | Aperture radius (Mpc/h) |
| `--Z_MIN`, `--Z_MAX` | 0.0, 1.25 | Redshift range for analysis |

### `run_assign.pbs` — batch job example

Example PBS script that loads Anaconda, activates the `desi_fiberassign` conda environment, and runs `assign_targets.py --ncores $PBS_NP` from the submit directory. Expects `assign_targets.py` (or a symlink) in the job working directory alongside `./tiles.fits` and `./catalog/`.

## Output format

MCF scripts write one FITS file per tile: `fba_tile_<TILEID>.fits`, with a primary HDU plus two table extensions:

- **ASSIGNED** — columns `TARGETID`, `FIBERID` for fibers that received a target.
- **REACHABLE** — all target–fiber pairs within patrol radius for that tile.

When `write_fba_onetile()` is called with `target_classes`, both tables also include `TARGET_TYPE` (`SCIENCE`, `STANDARD`, or `SKY`). Optional `quota_metadata` is written to the primary header.

MTL pixel catalogs are stored under `mtl_nside<NSIDE>/mtl_healpix_<PIXID>.fits` inside the run output directory. Assigned targets have their `PRIORITY` degraded on disk between passes (`4.0 → 1.0` in `mcf_singletiles.py`; `100.0 → 2.0` in `mcf_singletiles_decollided.py`).

## Instrument parameters

Default values in `fa_networkflow/parameters.py`:

| Parameter | Value | Meaning |
|-----------|-------|---------|
| `TILE_INNER_RADIUS_DEG` | 0.1085° | Inner edge of tile annulus |
| `TILE_OUTER_RADIUS_DEG` | 0.5968° | Outer edge of tile annulus |
| `R_PATROL` | 6.0 mm | Fiber patrol radius on focal plane |
| `COLLISION_SEPARATION_ARCSEC` | 15.625 | Minimum angular separation for neighboring fibers |
| `N_FIBERS` | 2184 | Fibers per tile (`fba_single_tile.py`; matches `parameters/fiberpos.csv`) |

Instrument data files under `parameters/` are resolved relative to the repository root by `utils.py`:

| File | Purpose |
|------|---------|
| `fiberpos.csv` | Fiber (x, y) positions on the focal plane (2184 fibers) |
| `platescale.txt` | Radial plate scale vs. focal-plane radius |
| `rzsn.txt` | Arc-length lookup used when building the plate-scale table |

## Development

Jupyter notebooks under `nb/` cover tile layout, multi-tile MCF, completeness plots, and single-tile calibration assignment (`mcf_singletiles_with_calibration.ipynb`). They are intended for interactive development. Several notebooks still contain hardcoded `JUST_fiberassign` or `fa-netflow` paths.

## License

MIT License. See package metadata in `setup.py`.

## References

- DESI fiber assignment: [desihub/fiberassign](https://github.com/desihub/fiberassign)
- Network-flow fiber assignment methods follow ideas from the SDSS survey design [Blanton et al. 2003](https://iopscience.iop.org/article/10.1086/344761)
