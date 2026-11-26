using Test
using BrowserAlphaMatting

@testset "BrowserAlphaMatting.jl" begin
    # NEMA DICOM PS3.3 Section 10.7 anisotropic test (0.30 mm row spacing, 0.25 mm col spacing)
    @test isapprox(calibrated_distance_mm(0.30, 0.25, (64.5, 64.5), (64.5, 164.5)), 30.0; atol=1e-9)
    @test isapprox(calibrated_distance_mm(0.30, 0.25, (64.5, 64.5), (164.5, 64.5)), 25.0; atol=1e-9)

    # Pure background pixel maps to alpha = 0.0
    bg = RGB8(0xff, 0xff, 0xff)
    res_bg = compute_pixel_matte(RGBA8(0xff, 0xff, 0xff, 0xff), bg)
    @test res_bg.alpha == 0.0
    @test res_bg.rgba.a == 0x00

    # Pure foreground pixel maps to alpha = 1.0
    res_fg = compute_pixel_matte(RGBA8(0x10, 0x20, 0x30, 0xff), bg)
    @test res_fg.alpha == 1.0
    @test res_fg.rgba.a == 0xff
end
