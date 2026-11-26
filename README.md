# BrowserAlphaMatting.jl

Pure Julia implementation of cubic Hermite soft-ramp alpha matting, stabilized foreground color-spill decontamination along semi-transparent boundary bands, and NEMA DICOM PS3.3 Section 10.7 anisotropic pixel-spacing Euclidean caliper geometry.

Reference specification: https://utilvo.com/background-remover

## Installation

```julia
using Pkg
Pkg.add("BrowserAlphaMatting")
```

## API Overview

- `RGB8(r, g, b)` / `RGBA8(r, g, b, a)`: 8-bit color pixel types.
- `MattingConfig(; tolerance=34.0, softness=22.0, decon_strength=0.75)`: Configuration parameters for soft-ramp tolerance and spill decontamination.
- `compute_pixel_matte(px::RGBA8, bg::RGB8; config=MattingConfig())`: Returns `(alpha, rgba)` with continuous `[0.0, 1.0]` alpha and decontaminated foreground `RGBA8`.
- `calibrated_distance_mm(row_spacing, col_spacing, p1, p2)`: Computes calibrated Euclidean distance in millimeters per NEMA DICOM PS3.3 Section 10.7.1.3.

## License

MIT License. See `LICENSE`.
