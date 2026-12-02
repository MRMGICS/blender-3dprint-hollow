# blender-3dprint-hollow

Headless **Blender 4.5+/5.x** agent skill for hollowing a closed, watertight, manifold millimeter `.stl` at a specified wall thickness while preserving every exterior triangle and the original model dimensions.

## Core Capabilities

- **Exterior-Preserving Hollowing (`hollow_stl.py`)**: Samples inward wall distance via Blender's `BVHTree` and extracts an enclosed inward-facing cavity surface using `skimage.measure.marching_cubes`. Binary STL exterior facet records are preserved byte-for-byte (and float32-consistent for ASCII STL inputs).
- **Automated Geometry & Export Verification (`hollow_stl.py`)**: Checks single-component manifold topology, non-intersecting exterior, inward cavity winding, sampled wall thickness (`min / p05 / median / p95 / max`), volume reduction metrics (JSON), and re-imports both the exported `.stl` and editable millimeter-scale `.blend`.
- **Orthogonal Section Previews (`section_preview.py`)**: Optional `--preview` flag renders two perpendicular vertical cross-sections (`*-sections.png`) showing shell vs. cavity thickness and scale bar.

## Requirements

- **Blender 4.5+** (with bundled Python)
- Python packages installed for Blender's Python (or passed via `--packages-dir`):
  - `scikit-image`, `lazy-loader`, `packaging`
  - `Pillow>=10.1` (only required when using `--preview`)

## Quick CLI Usage

```powershell
# 1. Install dependencies into a dedicated target directory using Blender's Python
& $blenderPython -m pip install --only-binary=:all: --no-deps --target $hollowPackages `
  scikit-image lazy-loader packaging 'Pillow>=10.1'

# 2. Hollow a closed millimeter STL with a 20 mm nominal wall and section preview
& $blenderExe --background --factory-startup --python-exit-code 1 `
  --python scripts/hollow_stl.py -- `
  --input model.stl --thickness-mm 20 --packages-dir $hollowPackages --preview
```

Optional flags: `--output-dir`, `--name`, `--grid-mm` (override inner-wall sampling step).

## Directory Structure

```text
blender-3dprint-hollow/
├── SKILL.md                  # Agent skill instructions
├── README.md                 # Quick usage & overview
├── LICENSE                   # MIT License
├── agents/
│   └── openai.yaml           # Skill UI metadata
└── scripts/
    ├── hollow_stl.py         # Blender BVH hollowing, export & verification
    └── section_preview.py    # Orthogonal vertical cross-section preview renderer
```
