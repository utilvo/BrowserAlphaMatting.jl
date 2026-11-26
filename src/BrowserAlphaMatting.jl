"""
    BrowserAlphaMatting

Pure Julia implementation of cubic Hermite soft-ramp alpha matting,
stabilized foreground color-spill decontamination along semi-transparent boundary bands,
and NEMA DICOM PS3.3 Section 10.7 anisotropic pixel-spacing Euclidean caliper geometry.

Reference specification: https://utilvo.com/background-remover
"""
module BrowserAlphaMatting

export RGB8, RGBA8, MattingConfig, clamp_scalar, hermite_smoothstep,
       perceptual_luma_distance, compute_pixel_matte, calibrated_distance_mm

struct RGB8
    r::UInt8
    g::UInt8
    b::UInt8
end

struct RGBA8
    r::UInt8
    g::UInt8
    b::UInt8
    a::UInt8
end

Base.@kwdef struct MattingConfig
    tolerance::Float64 = 34.0
    softness::Float64 = 22.0
    decon_strength::Float64 = 0.75
end

"""
    clamp_scalar(x, lo=0.0, hi=1.0)

Clamp scalar `x` into the closed interval `[lo, hi]`.
"""
@inline clamp_scalar(x::Real, lo::Real = 0.0, hi::Real = 1.0) = max(Float64(lo), min(Float64(hi), Float64(x)))

"""
    hermite_smoothstep(edge0, edge1, x)

Evaluate cubic Hermite smoothstep `3t^2 - 2t^3` across `[edge0, edge1]`.
"""
@inline function hermite_smoothstep(edge0::Real, edge1::Real, x::Real)::Float64
    span = max(1e-9, Float64(edge1) - Float64(edge0))
    t = clamp_scalar((Float64(x) - Float64(edge0)) / span, 0.0, 1.0)
    return t * t * (3.0 - 2.0 * t)
end

"""
    perceptual_luma_distance(px::RGB8, bg::RGB8)

Compute BT.601 luma-weighted Euclidean distance between `px` and background key `bg`.
"""
@inline function perceptual_luma_distance(px::RGB8, bg::RGB8)::Float64
    dr = Float64(px.r) - Float64(bg.r)
    dg = Float64(px.g) - Float64(bg.g)
    db = Float64(px.b) - Float64(bg.b)
    return 1.65 * sqrt(0.30 * dr * dr + 0.59 * dg * dg + 0.11 * db * db)
end

"""
    compute_pixel_matte(px::RGBA8, bg::RGB8; config::MattingConfig=MattingConfig())

Compute continuous `alpha` in `[0.0, 1.0]` and decontaminated foreground `RGBA8`.
"""
function compute_pixel_matte(px::RGBA8, bg::RGB8; config::MattingConfig = MattingConfig())
    orig_a = Float64(px.a) / 255.0
    dist = perceptual_luma_distance(RGB8(px.r, px.g, px.b), bg)
    raw_alpha = if dist <= config.tolerance
        0.0
    elseif dist < config.tolerance + config.softness
        hermite_smoothstep(config.tolerance, config.tolerance + config.softness, dist)
    else
        1.0
    end
    alpha = raw_alpha * orig_a
    a_byte = round(UInt8, clamp_scalar(alpha * 255.0, 0.0, 255.0))
    decon = clamp_scalar(config.decon_strength, 0.0, 1.0)

    if alpha > 0.03 && alpha < 0.98 && decon > 0.0
        safe_a = max(0.18, alpha)
        unmix(c::UInt8, bc::UInt8) = begin
            cf = Float64(c)
            bcf = Float64(bc)
            u = (cf - (1.0 - alpha) * bcf) / safe_a
            round(UInt8, clamp_scalar(cf + (u - cf) * decon, 0.0, 255.0))
        end
        return (alpha = alpha, rgba = RGBA8(unmix(px.r, bg.r), unmix(px.g, bg.g), unmix(px.b, bg.b), a_byte))
    end
    return (alpha = alpha, rgba = RGBA8(px.r, px.g, px.b, a_byte))
end

"""
    calibrated_distance_mm(row_spacing, col_spacing, p1, p2)

Compute calibrated Euclidean distance (mm) per NEMA DICOM PS3.3 Section 10.7.1.3:
`row_spacing` (Value 1) scales vertical row displacement (`p2[2] - p1[2]`),
`col_spacing` (Value 2) scales horizontal column displacement (`p2[1] - p1[1]`).
"""
@inline function calibrated_distance_mm(
    row_spacing::Real,
    col_spacing::Real,
    p1::Tuple{Real, Real},
    p2::Tuple{Real, Real}
)::Float64
    dx = (Float64(p2[1]) - Float64(p1[1])) * Float64(col_spacing)
    dy = (Float64(p2[2]) - Float64(p1[2])) * Float64(row_spacing)
    return hypot(dx, dy)
end

end # module
