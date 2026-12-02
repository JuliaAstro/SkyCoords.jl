using AstroAngles
using SOFA
using Accessors
using Unitful
using DynamicQuantities: DynamicQuantities, @us_str, uconvert
using ConstructionBase: setproperties
using DelimitedFiles
using ForwardDiff
using LinearAlgebra: norm, normalize
using NearestNeighbors
using Random: randperm
using SkyCoords
using StableRNGs
using StaticArrays: SVector
using Statistics
using Test
import Makie

import SkyCoords: lat, lon
using SkyCoords: project, origin

const rng = StableRNG(2000)
rad2arcsec(r) = 3600 * rad2deg(r)

# tests against astropy.coordinates
include("astropy.jl")

@testset "projected coords" begin
    c0 = ICRSCoords(0.1, -0.2)
    c1 = ICRSCoords(0.1 + 1.0e-5, -0.2 + 3.0e-5)
    cp = project(c0, c1)::ProjectedCoords
    @test origin(cp) == c0
    @test cp.offset[1] ≈ 0.98 * 1.0e-5  rtol = 1.0e-4
    @test cp.offset[2] ≈ 3.0e-5  rtol = 1.0e-4
    @test convert(ICRSCoords, cp) ≈ c1
    @test convert(GalCoords, cp) ≈ convert(GalCoords, c1)
    @test cp == cp
    @test cp ≈ cp

    # Equality compares origin (frame included) and offset. The same raw
    # lon/lat numbers around an origin in a different frame are a different point on the sky
    @test cp == ProjectedCoords(c0, cp.offset)
    @test hash(cp) == hash(ProjectedCoords(c0, cp.offset))
    @test cp != ProjectedCoords(GalCoords(0.1, -0.2), cp.offset)
    @test cp != ProjectedCoords(c0, zero(cp.offset))
    @test cp != c1

    # Same-type separation works through the projected lon/lat directly
    @test separation(cp, project(c0, c0)) ≈ separation(c1, c0)

    # Projected lon/lat are those of the point, longitude in [0, 2π) as for the spherical types
    pλ = ProjectedCoords(ICRSCoords(3.5, 0.2), SVector(1.0e-3, -2.0e-3))
    @test SkyCoords.lonlat(pλ) == SkyCoords.lonlat(convert(ICRSCoords, pλ))

    # A projected left argument is compared in its origin's frame, since
    # `convert` cannot target a projected type
    sep = separation(c1, c0)
    @test @inferred(separation(cp, c0)) ≈ sep
    @test separation(c0, cp) ≈ sep
    @test separation(cp, convert(GalCoords, c0)) ≈ sep
    @test separation(cp, cartesian(c0)) ≈ sep
    @test separation(cp, project(convert(GalCoords, c0), c0)) ≈ sep
    @test separation(ProjectedCoords(cp, zero(cp.offset)), c0) ≈ sep
    # Offsets more precise than the origin are not rounded to its element type
    p32 = ProjectedCoords{ICRSCoords{Float32}, Float64}(ICRSCoords(0.1f0, -0.2f0), [1e-10, 2e-10])
    @test separation(p32, convert(ICRSCoords{Float64}, origin(p32))) ≈ hypot(1e-10, 2e-10) rtol = 1e-6

    # The same goes for position_angle, and for offset, which is built from both
    pa = position_angle(c1, c0)
    @test @inferred(position_angle(cp, c0)) ≈ pa
    @test position_angle(c0, cp) ≈ position_angle(c0, c1)
    @test position_angle(cp, convert(GalCoords, c0)) ≈ pa
    @test position_angle(cp, cartesian(c0)) ≈ pa
    @test position_angle(cp, project(convert(GalCoords, c0), c0)) ≈ pa
    @test position_angle(ProjectedCoords(cp, zero(cp.offset)), c0) ≈ pa
    @test all(offset(cp, c0) .≈ (sep, pa))

    # Applying an offset stays projected around the same origin
    moved = @inferred offset(cp, 1.0e-5, 0.5)
    @test moved isa typeof(cp)
    @test origin(moved) === c0
    @test convert(ICRSCoords, moved) ≈ offset(c1, 1.0e-5, 0.5)
    @test moved ≈ project(c0, offset(c1, 1.0e-5, 0.5))
    @test all(offset(cp, moved) .≈ (1.0e-5, 0.5))
    nested = ProjectedCoords(cp, zero(cp.offset))
    @test offset(nested, 1.0e-5, 0.5) isa typeof(nested)
    @test convert(ICRSCoords, offset(nested, 1.0e-5, 0.5)) ≈ offset(c1, 1.0e-5, 0.5)
    @test cartesian(nested) ≈ cartesian(c1)

    # Projected coords are first-class in the conversion lattice.
    # Cartesian targets work through `frame_transform` and tag with the origin's frame.
    cart = @inferred cartesian(cp)
    @test cart isa CartesianCoords{ICRSCoords, Float64}
    @test cart ≈ cartesian(convert(ICRSCoords, cp))
    @test convert(CartesianCoords, cp) == cart
    @test convert(CartesianCoords{GalCoords}, cp) ≈ cartesian(convert(GalCoords, c1))
    @test convert(CartesianCoords{GalCoords, Float32}, cp) isa CartesianCoords{GalCoords, Float32}
    @test spherical(cart) isa ICRSCoords

    # A non-rotational origin frame works too (E-terms via frame_transform)
    f0 = FK4Coords{1950}(0.3, 0.1)
    f1 = offset(f0, 1.0e-4, 0.5)
    fp = project(f0, f1)
    @test convert(FK4Coords{1950}, fp) ≈ f1
    @test convert(ICRSCoords, fp) ≈ convert(ICRSCoords, f1)
    @test convert(CartesianCoords{ICRSCoords}, fp) ≈ cartesian(convert(ICRSCoords, f1))

    # Nested projections chain through their origins
    @test convert(ICRSCoords, ProjectedCoords(cp, zero(cp.offset))) ≈ c1

    # So do Cartesian origins: a projected point lives in its origin's frame, whatever the origin's representation
    x0 = cartesian(c0)
    px = ProjectedCoords(x0, cp.offset)
    @test convert(ICRSCoords, px) ≈ c1
    @test convert(FK4Coords{1950}, px) ≈ convert(FK4Coords{1950}, c1)
    @test convert(CartesianCoords{GalCoords}, px) ≈ cartesian(convert(GalCoords, c1))
    @test cartesian(px) isa CartesianCoords{ICRSCoords, Float64}
    @test separation(px, c0) ≈ sep
    @test position_angle(px, c0) ≈ pa
    @test convert(ICRSCoords, offset(px, 1.0e-5, 0.5)) ≈ offset(c1, 1.0e-5, 0.5)
    # and `project` works in its origin's frame, so the origin may be projected too
    @test project(cp, c0).offset ≈ project(c1, c0).offset

    # Converting into a projected type needs an origin value, which a type
    # cannot carry. Instances already matching the target stay identity.
    @test_throws ArgumentError convert(typeof(cp), c1)
    @test_throws ArgumentError convert(typeof(cp), cartesian(cp))
    @test convert(typeof(cp), cp) === cp
    # `oftype` can, taking the origin from its first argument
    @test @inferred(oftype(cp, convert(GalCoords, c1)))::typeof(cp) ≈ cp
    @test oftype(cp, cartesian(c1)) ≈ cp
    @test oftype(cp, cp) === cp
    # `offset` goes through it, without rounding the point to the origin's element type
    @test offset(p32, 1.0e-9, 0.3).offset ≈ p32.offset + 1.0e-9 .* [sin(0.3), cos(0.3)] rtol = 1e-6

    @testset "azimuthal equidistant (ARC) geometry" begin
        as = deg2rad(1 / 3600)

        # reference positions were evaluated in exact arithmetic using textbook equations
        @testset for (o, Δ, expected) in [
                # 1″ East at dec 80°: the great circle leaves the parallel, 13.748 μas towards the equator
                (ICRSCoords(deg2rad(30.0), deg2rad(80.0)), SVector(as, 0.0), (0.5236266949054578, 1.3962634015288136)),
                # East at the pole is set by the origin's longitude: 1″ along the meridian at 30° + 90°
                (ICRSCoords(deg2rad(30.0), π / 2), SVector(as, 0.0), (2.0943951023805654, 1.5707914786580854)),
                (ICRSCoords(0.3, -1.2), SVector(0.2, 0.1), (0.7186353155725951, -1.061115896809935)),
                (ICRSCoords(5.0, -π / 2), SVector(-1.0e-8, 2.0e-8), (4.536352392223841, -1.5707963044342168)),
                (ICRSCoords(1.0, 0.5), SVector(2.0, -2.0), (3.851768056743134, -0.704010673798442)),
            ]
            @test @inferred(convert(ICRSCoords, ProjectedCoords(o, Δ))) ≈ ICRSCoords(expected...) atol = 2.0e-15 rtol = 0
        end

        # |Δ| is the separation from the origin and atan(E, N) the position angle, and `project` inverts the projection
        @testset for λ in [0, 3],
                φ in [-π / 2, 0, 0.7, π / 2 - 1.0e-7, π / 2],
                Δ in [SVector(1.0e-6, 0), SVector(0, -2.0e-6), SVector(-1.0e-8, 2.0e-8), SVector(0.3, -0.2), SVector(-1.5, 2.0)]
            o = ICRSCoords(λ, φ)
            p = ProjectedCoords(o, Δ)
            @test separation(o, p) ≈ norm(Δ) atol = 2.0e-15
            # the position angle of a point at distance ρ is known to the absolute coordinates' resolution over ρ
            @test rem2pi(position_angle(o, p) - atan(Δ...), RoundNearest) ≈ 0 atol = 4.0e-15 / norm(Δ)
            @test project(o, convert(ICRSCoords, p)).offset ≈ Δ atol = 2.0e-15 rtol = 0
        end

        # An offset longer than π continues along the great circle past the antipode: the same point as the
        # shorter offset the other way, which is what `project` returns
        o = ICRSCoords(1.0, 0.3)
        @test project(o, convert(ICRSCoords, ProjectedCoords(o, SVector(4.0, 0.0)))).offset ≈ [4.0 - 2π, 0.0] atol = 2.0e-15 rtol = 0

        # Towards the antipode: the whole distance π along the direction the rounding of π leaves
        @test project(ICRSCoords(0.0, 0.0), ICRSCoords(π, 0.0)).offset ≈ [π, 0.0] atol = 2.0e-15 rtol = 0
        @test project(ICRSCoords(0.0, π / 2), ICRSCoords(0.0, -π / 2)).offset ≈ [0.0, -π] atol = 2.0e-15 rtol = 0
    end

    # offsets may be angle quantities, kept as given
    o = ICRSCoords(1.0, 0.5)
    @test @inferred(convert(ICRSCoords, ProjectedCoords(o, SVector(1.0, -2.0)u"μrad"))) ≈
          convert(ICRSCoords, ProjectedCoords(o, SVector(1.0e-6, -2.0e-6))) atol = 1.0e-16 rtol = 0
    pμ = @inferred ProjectedCoords(o, SVector(1.0, -2.0)u"μrad")
    @test pμ.offset === SVector(1.0, -2.0)u"μrad"
    @test offset(pμ, 1.0e-6, 0.3).offset isa SVector{2, typeof(1.0u"μrad")}
    @test_throws Unitful.DimensionError ProjectedCoords(o, SVector(1.0, 0.0)u"m")

    # Integer and rational offsets are floated
    @test ProjectedCoords(o, SVector(0, 0)) isa ProjectedCoords{typeof(o), Float64}
    @test ProjectedCoords(o, SVector(1 // 1000, 0 // 1)) isa ProjectedCoords{typeof(o), Float64}
    @test ProjectedCoords(o, SVector(1, 2)u"μrad") isa ProjectedCoords{typeof(o), typeof(1.0u"μrad")}
    @test offset(ProjectedCoords(o, SVector(0, 0)), 1.0e-5, 0.3) ≈ project(o, offset(o, 1.0e-5, 0.3))

    # An explicit integer offset type still works
    @test convert(ICRSCoords, ProjectedCoords{typeof(o), Int}(o, SVector(0, 0))) ≈ o
    @test convert(ICRSCoords, ProjectedCoords{typeof(o), Int}(o, SVector(0, 1))) ≈ convert(ICRSCoords, ProjectedCoords(o, SVector(0.0, 1.0)))

    # Derivatives stay finite at zero offset
    J = ForwardDiff.jacobian(Δ -> collect(SkyCoords.lonlat(ProjectedCoords(o, SVector(Δ...)))), [0.0, 0.0])
    @test J ≈ [1 / cos(0.5) 0; 0 1]
    H = ForwardDiff.hessian(Δ -> lat(ProjectedCoords(o, SVector(Δ...))), [0.0, 0.0])
    @test H ≈ [-tan(0.5) 0; 0 0] atol = 1.0e-12
    # and for a coordinate projected around itself
    J = ForwardDiff.jacobian(θ -> collect(project(ICRSCoords(θ...), o).offset), [1.0, 0.5])
    @test J ≈ [-cos(0.5) 0; 0 -1]

    # Tiny North offsets keep full relative precision
    @testset for d in (1.0e-12, 1.0e-14)
        φ = 0.5 + d
        @test project(o, ICRSCoords(1.0, φ)).offset[2] ≈ φ - 0.5 rtol = 4 * eps()
        @test separation(o, ICRSCoords(1.0, φ)) ≈ φ - 0.5 rtol = 4 * eps()
    end

    # offset is accurate near the poles
    c = ICRSCoords(1.0, π / 2 - 1.0e-9)
    @test separation(c, offset(c, 1.0e-7, 0.3)) ≈ 1.0e-7 atol = 1.0e-15
    @test offset(ProjectedCoords(c, SVector(0.0, 0.0)), 1.0e-7, 0.3).offset ≈ 1.0e-7 .* [sin(0.3), cos(0.3)] atol = 1.0e-15 rtol = 0

    # Longitude in [0, 2π)
    p = ProjectedCoords(ICRSCoords(3.5, 0.2), SVector(0.0, 0.0))
    @test lon(p) ≈ 3.5
    @test lon(p) == convert(ICRSCoords, p).ra

    # Projecting around a Cartesian origin
    @test project(cartesian(c0), c1).offset ≈ cp.offset
    @test project(cartesian(c0), convert(GalCoords, c1)).offset ≈ cp.offset
end

@testset "domain validation" begin
    for C in (ICRSCoords, GalCoords, SuperGalCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK5Coords{2000}, EclipticCoords{2000})
        @test C(0, π / 2) isa C # Poles are valid (closed interval)
        @test C(0, -π / 2) isa C
        @test_throws ArgumentError C(0, nextfloat(π / 2))
        @test_throws ArgumentError C(0, prevfloat(-π / 2))
        @test_throws ArgumentError C(0, 2)
        @test_throws ArgumentError C(0, NaN)
    end

    # AltAzCoords takes (alt, az), so the latitude-like check applies to its first argument
    @test AltAzCoords(π / 2, 0) isa AltAzCoords
    @test AltAzCoords(-π / 2, 0) isa AltAzCoords
    @test_throws ArgumentError AltAzCoords(nextfloat(π / 2), 0)
    @test_throws ArgumentError AltAzCoords(prevfloat(-π / 2), 0)
    @test_throws ArgumentError AltAzCoords(2, 0)
    @test_throws ArgumentError AltAzCoords(NaN, 0)
end

# Test separation between coordinates and conversion with mixed floating types.
@testset "Separation" begin
    c1 = ICRSCoords(ℯ, pi / 2)
    # 1 radian past the pole from c1, expressed in-range (dec must be in [-π/2, π/2]).
    # Going past the pole flips lon by π and reflects dec through π/2.
    c5 = ICRSCoords(ℯ + pi, pi / 2 - 1)
    @test separation(c1, c5) ≈ separation(c5, c1) ≈ separation(c1, convert(GalCoords, c5)) ≈
        separation(convert(FK5Coords{1980}, c5), c1) ≈ 1
    for T in (GalCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK5Coords{2000}, EclipticCoords{2000})
        c2 = convert(T{Float32}, c1)
        c3 = convert(T{Float64}, c1)
        c4 = convert(T{BigFloat}, c1)
        @test typeof(c2) === T{Float32}
        @test typeof(c3) === T{Float64}
        @test typeof(c4) === T{BigFloat}
        @test isapprox(c2, c3, rtol = sqrt(eps(Float32)))
        @test isapprox(c3, c4, rtol = sqrt(eps(Float64)))
        c6 = convert(T, c5)
        # FK4Coords's E-terms of aberration are a position-dependent (non-isometric)
        # correction, so unlike the other, purely-rotational systems, angular
        # separations computed directly in FK4Coords are not exactly preserved
        # relative to ICRS. This is expected (astropy's FK4 shows the same
        # ~1e-6 discrepancy for these near-pole points), so it needs a looser tolerance here.
        if T <: FK4Coords
            @test isapprox(separation(c3, c6), separation(c6, c3); rtol = 1.0e-6)
            @test isapprox(separation(c3, c6), 1; rtol = 1.0e-6)
        else
            @test separation(c3, c6) ≈ separation(c6, c3) ≈ 1
        end
    end
end

@testset "string construction" for C in [
        ICRSCoords,
        GalCoords,
        FK4Coords{1950},
        FK4Coords{1975},
        FK4NoETerms{1950},
        FK4NoETerms{1975},
        FK5Coords{2000},
        FK5Coords{1970},
        EclipticCoords{2000},
        EclipticCoords{1970},
    ]
    @test C(hms"0h0m0", dms"0d0m0") == C(0.0, 0.0)
    @test C(hms"12h0.0m0.0s", dms"90:0:0") == C(π, π / 2)
    @test C(hms"18h0:0", dms"90:0:0") == C(3π / 2, π / 2)
    @test C(hms"12:0:0", dms"90:0:0") == C(π, π / 2)
end

# Test separation between coordinates and conversion with mixed floating types.
@testset "Position Angles" begin
    c1 = ICRSCoords(0, 0)
    c2 = ICRSCoords(deg2rad(1), 0)

    # interface
    @test @inferred position_angle(c1, c2) ≈ @inferred position_angle(c1, c2 |> GalCoords)
    @test position_angle(c1, c2) ≈ position_angle(c1, c2 |> GalCoords)

    # accuracy
    @test position_angle(c1, c2) ≈ π / 2

    c3 = ICRSCoords(deg2rad(1), deg2rad(0.1))
    @test position_angle(c1, c3) < π / 2

    c4 = ICRSCoords(0, deg2rad(1))
    @test position_angle(c1, c4) ≈ 0

    # types
    for T in [ICRSCoords, GalCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK5Coords{2000}, EclipticCoords{2000}]
        c1 = T(0, 0)
        c2 = T(deg2rad(1), 0)
        @test position_angle(c1, c2) ≈ π / 2
    end
end


@testset "Offset ($T1, $T2)" for T1 in [ICRSCoords, GalCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK5Coords{2000}, EclipticCoords{2000}], T2 in [ICRSCoords, GalCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK5Coords{2000}, EclipticCoords{2000}]
    # simple integration tests, depend that separation and position_angle are accurate
    c1s = [
        T1(0, -π / 2), # south pole
        T1(0, π / 2), # north pole
        T1(deg2rad(1), deg2rad(2)),
    ]
    c2 = T2(deg2rad(5), deg2rad(10))

    for c1 in c1s
        sep, pa = @inferred offset(c1, c2)
        test_c2 = @inferred offset(c1, sep, pa)
        @test test_c2 isa T1
        test_c2 = T2(test_c2)
        @test test_c2 ≈ c2
    end

    # specific cases to cover special cases.
    c1 = T1(0, deg2rad(89))
    for (pa, sep) in [(0, 2), (180, 358)]
        sep = deg2rad(sep)
        pa = deg2rad(pa)
        c2 = offset(c1, sep, pa)
        @test lon(c2) |> rad2deg ≈ 180
        @test lat(c2) |> rad2deg ≈ 89

        c2 = offset(c1, 2sep, pa)
        @test lon(c2) |> rad2deg ≈ 180
        @test lat(c2) |> rad2deg ≈ 87
    end

    # verify antipode
    c1 = T1(deg2rad(10), deg2rad(47))
    for pa in range(0, stop = 377, length = 10)
        c2 = offset(c1, deg2rad(180), deg2rad(pa))
        @test lon(c2) |> rad2deg ≈ 190
        @test lat(c2) |> rad2deg ≈ -47

        c2 = offset(c1, deg2rad(360), deg2rad(pa))
        @test lon(c2) |> rad2deg ≈ 10
        @test lat(c2) |> rad2deg ≈ 47
    end

    c1 = T1(deg2rad(10), deg2rad(60))
    c2 = offset(c1, deg2rad(1), deg2rad(90))
    @test 11.9 < lon(c2) |> rad2deg < 12.0
    @test 59.9 < lat(c2) |> rad2deg < 60.0

    # accurate next to a pole, across it, and when landing on it
    c1 = T1(1.0, π / 2 - 1.0e-9)
    @test lat(offset(c1, 1.0e-7, π)) ≈ π / 2 - 1.0e-9 - 1.0e-7 atol = 1.0e-15 rtol = 0
    @test lat(offset(c1, 1.0e-7, 0)) ≈ π / 2 - (1.0e-7 - 1.0e-9) atol = 1.0e-15 rtol = 0
    @test lon(offset(c1, 1.0e-7, 0)) ≈ 1.0 + π
    @test lat(offset(T1(0, 0.33), π / 2 - 0.33, 0)) ≈ π / 2
end

@testset "cartesian" begin
    # FK4Coords participates like every other system: its E-terms correction is
    # not a rotation, but `frame_transform` doesn't require one.
    for CT in [ICRSCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK4NoETerms{1975}, FK5Coords{2000}, FK5Coords{1975}, EclipticCoords{2000}, EclipticCoords{1975}, GalCoords]
        @test cartesian(CT(0, 0)) |> vec ≈ [1, 0, 0]
        @test cartesian(CT(0, π / 2)) |> vec ≈ [0, 0, 1]
        @test cartesian(CT(π / 2, 0)) |> vec ≈ [0, 1, 0]
        @test spherical(CartesianCoords{CT}(1, 0, 0)) ≈ CT(0, 0)
        @test spherical(CartesianCoords{CT}(normalize([1, 2, 3]))) ≈ CT(atan(2, 1), atan(3, sqrt(5)))

        c = CT(2, 1)
        c3 = cartesian(c)
        @test c === spherical(c)
        @test c3 === cartesian(c3)
        # the angles of a Cartesian coordinate are those of the point it represents
        @test SkyCoords.lonlat(c3) == (lon(c3), lat(c3)) == SkyCoords.lonlat(spherical(c3))
        # including the longitude range, [0, 2π)
        c4 = cartesian(CT(4, -1))
        @test SkyCoords.lonlat(c4) == SkyCoords.lonlat(spherical(c4))
        c_conv = convert(ICRSCoords, c)
        c3_conv = convert(CartesianCoords{ICRSCoords}, c3)
        @test c3_conv == CartesianCoords{ICRSCoords}(c3)
        @test cartesian(c_conv) ≈ c3_conv
        @test c_conv ≈ spherical(c3_conv)

        c_conv3 = convert(CartesianCoords{GalCoords}, c_conv)
        c3_conv = convert(CartesianCoords{GalCoords}, c3_conv)
        @test c_conv3 == CartesianCoords{GalCoords}(c_conv)
        @test c3_conv == CartesianCoords{GalCoords}(c3_conv)
        @test c_conv3 ≈ c3_conv
    end

    a = ICRSCoords(1, 1.2)
    b = GalCoords(1, 1.2)
    a3 = cartesian(a)
    b3 = cartesian(b)
    @test separation(a, b) ≈ separation(a3, b3) ≈ separation(a, b3) ≈ separation(a3, b)
    # so do the operations built on those angles
    @test position_angle(a, b) ≈ position_angle(a3, b3) ≈ position_angle(a, b3) ≈ position_angle(a3, b)
    @test project(a3, b).offset ≈ project(a, b).offset
    # AltAzCoords angles too, though its constructor takes (alt, az)
    h3 = cartesian(AltAzCoords(0.5, 1.0))
    @test SkyCoords.lonlat(h3) == SkyCoords.lonlat(spherical(h3))
    # offset returns a coordinate of the same type as its input, as for the spherical types
    for x in (a3, cartesian(ICRSCoords{Float32}(1, 1.2)), CartesianCoords{ICRSCoords{Float32}}(a), h3)
        @test @inferred(offset(x, 0.1, 0.2)) isa typeof(x)
        @test offset(x, 0.1, 0.2) ≈ cartesian(offset(spherical(x), 0.1, 0.2))
    end
    # opposite points, where the chord rounds above 2
    v = normalize(SVector(0.0, 0.6, 1.0))
    @test separation(CartesianCoords{ICRSCoords}(v), CartesianCoords{ICRSCoords}(-v)) ≈ π
    @test separation(a3, cartesian(ICRSCoords(1 + π, -1.2))) ≈ π

    # FK4Coords's E-terms correction is not a rotation, but `frame_transform`
    # doesn't require one: all four Cartesian/spherical directions must agree
    # with converting spherically and wrapping/unwrapping around that, not
    # just avoid throwing.
    fk4 = FK4Coords{1950}(0.4, -0.1)
    other = ICRSCoords(0.2, 0.3)
    @test convert(FK4Coords{1975}, cartesian(other)) ≈ convert(FK4Coords{1975}, other)
    @test convert(CartesianCoords{ICRSCoords}, fk4) ≈ cartesian(convert(ICRSCoords, fk4))
    @test convert(CartesianCoords{ICRSCoords}, cartesian(fk4)) ≈ cartesian(convert(ICRSCoords, fk4))
    @test convert(CartesianCoords{FK4Coords{1950}}, cartesian(other)) ≈ cartesian(convert(FK4Coords{1950}, other))
    @test convert(CartesianCoords{FK4Coords{1975}}, cartesian(fk4)) ≈ cartesian(convert(FK4Coords{1975}, fk4))

    # a target that doesn't fully specify a frame (a required equinox is
    # missing) raises a clear error instead of a confusing `rotmat`
    # MethodError, regardless of source and pathway
    @test_throws ArgumentError convert(FK4Coords, other)
    @test_throws ArgumentError convert(FK4NoETerms, other)
    @test_throws ArgumentError convert(FK5Coords, other)
    @test_throws ArgumentError convert(EclipticCoords, other)
    @test_throws ArgumentError convert(FK4NoETerms, fk4)
    @test_throws ArgumentError convert(FK4Coords, cartesian(other))
    @test_throws ArgumentError convert(FK4NoETerms, cartesian(other))
    @test_throws ArgumentError convert(CartesianCoords{FK4Coords}, cartesian(other))
    @test_throws ArgumentError convert(CartesianCoords{FK4NoETerms}, cartesian(other))
    @test_throws ArgumentError convert(CartesianCoords{FK5Coords}, other)
    @test_throws ArgumentError CartesianCoords{FK4Coords}(1, 0, 0)
    # a frame tag names a spherical frame, never another representation
    @test_throws ArgumentError CartesianCoords{CartesianCoords{ICRSCoords}}(1, 0, 0)
    @test_throws ArgumentError convert(CartesianCoords{CartesianCoords{ICRSCoords}}, other)
    @test_throws ArgumentError CartesianCoords{ProjectedCoords{ICRSCoords{Float64}, Float64}}(1, 0, 0)

    # an instance that already matches a bare/partial target converts by
    # identity, following the usual Base convention (like `convert(Integer, 3)`)
    @test convert(FK4Coords, fk4) === fk4
    @test convert(FK5Coords, FK5Coords{2000}(1, 1.2)) === FK5Coords{2000}(1, 1.2)
end

@testset "CartesianCoords type parameters ($CT, $TF)" for TF in (Float32, Float64), CT in (ICRSCoords, GalCoords, FK5Coords{2000}, FK4Coords{1950}, FK4NoETerms{1950})
    c = CT{TF}(0.1, 0.2)

    # canonical form: element-type-free frame tag, element type carried by TF only
    cart = @inferred cartesian(c)
    @test cart isa CartesianCoords{CT, TF}

    # round trip preserves the type exactly
    rt = @inferred spherical(cart)
    @test typeof(rt) === typeof(c)
    @test rt ≈ c

    # every spelling of "convert to Cartesian" agrees; unspecified parameters
    # are inferred from the input
    @test @inferred(CartesianCoords(c)) === cart
    @test @inferred(CartesianCoords{CT}(c)) === cart
    @test @inferred(CartesianCoords{CT, TF}(c)) === cart
    @test convert(CartesianCoords, c) === cart
    @test convert(CartesianCoords{CT}, c) === cart
    @test convert(CartesianCoords{CT, TF}, c) === cart
    @test (c |> CartesianCoords) === cart

    # identity conversions short-circuit
    @test cartesian(cart) === cart
    @test CartesianCoords(cart) === cart
    @test convert(CartesianCoords, cart) === cart
    @test convert(CartesianCoords{CT}, cart) === cart
    @test convert(CartesianCoords{CT, TF}, cart) === cart

    # an explicitly requested element type is honored exactly (convert contract)
    for TF2 in (Float32, Float64, BigFloat)
        @test convert(CartesianCoords{GalCoords, TF2}, c) isa CartesianCoords{GalCoords, TF2}
        @test CartesianCoords{GalCoords, TF2}(c) isa CartesianCoords{GalCoords, TF2}
        @test convert(CartesianCoords{CT, TF2}, cart) isa CartesianCoords{CT, TF2}
    end

    # fully parameterized frame tags remain valid and are honored literally
    cc = CartesianCoords{CT{TF}}(c)
    @test cc isa CartesianCoords{CT{TF}, TF}
    @test vec(cc) == vec(cart)
    @test spherical(cc) isa CT{TF}
    @test cc ≈ cart

    # a parameterized tag determines the element type of the data, so the tag
    # and the stored vector can never disagree
    TF2 = TF === Float32 ? Float64 : Float32
    cc2 = @inferred CartesianCoords{CT{TF2}}(c)
    @test cc2 isa CartesianCoords{CT{TF2}, TF2}
    @test convert(CartesianCoords{CT{TF2}}, c) isa CartesianCoords{CT{TF2}, TF2}
    @test convert(CartesianCoords{CT{TF2}}, cart) isa CartesianCoords{CT{TF2}, TF2}
    @test spherical(cc2) isa CT{TF2}
    @test cc2 ≈ cart

    # a conflicting explicit element type is an incoherent state and throws
    @test_throws ArgumentError CartesianCoords{CT{TF2}, TF}(1, 0, 0)
    @test_throws ArgumentError convert(CartesianCoords{CT{TF2}, TF}, c)

    # conversion from Cartesian back to spherical honors requested parameters
    @test convert(GalCoords{Float32}, cart) isa GalCoords{Float32}
    @test convert(GalCoords, cart) isa GalCoords
    @test GalCoords(cart) ≈ convert(GalCoords, c)
end

@testset "constructionbase" begin
    @test setproperties(ICRSCoords(1, 1.2), ra = 3) == ICRSCoords(3, 1.2)
    @test setproperties(GalCoords(1, 1.2), l = 3) == GalCoords(3, 1.2)
    @test setproperties(FK4Coords{1950}(1, 1.2), ra = 3) == FK4Coords{1950}(3, 1.2)
    @test setproperties(FK4NoETerms{1950}(1, 1.2), ra = 3) == FK4NoETerms{1950}(3, 1.2)
    @test setproperties(FK5Coords{2000}(1, 1.2), ra = 3) == FK5Coords{2000}(3, 1.2)
    @test setproperties(EclipticCoords{2000}(1, 1.2), lon = 3) == EclipticCoords{2000}(3, 1.2)
    @test setproperties(AltAzCoords(1, 2), alt = 1.2) == AltAzCoords(1.2, 2)
    @test setproperties(cartesian(ICRSCoords(1, 1.2)), vec = [1.0, 0, 0]) == cartesian(ICRSCoords(0, 0))
end

VERSION > v"1.9-DEV" && @testset "Accessors" begin
    @testset for c in (ICRSCoords(1, 0.5), FK4Coords{1950}(1, 0.5), FK4NoETerms{1950}(1, 0.5), FK5Coords{2000}(1, 0.5), GalCoords(1, 0.5), EclipticCoords{2000}(1, 0.5), AltAzCoords(0.5, 1))
        Accessors.test_getset_laws(lon, c, 1.5, 0.123)
        Accessors.test_getset_laws(lat, c, 1.5, 0.123)

        cart = cartesian(c)
        cart1 = @set lat(spherical(cart)) = 0.123
        @test typeof(cart1) == typeof(cart)
        @test lat(spherical(cart1)) ≈ 0.123

        c1 = @set vec(cartesian(c)) = [1.0, 0, 0]
        @test typeof(c1) == typeof(c)
        @test lat(c1) == 0
        @test lon(c1) == 0

        Accessors.test_getset_laws(spherical, c, c1, c; cmp = ≈)
        Accessors.test_getset_laws(cartesian, c, cart1, cart; cmp = ≈)
        Accessors.test_getset_laws(spherical, cart, c1, c; cmp = ≈)
        Accessors.test_getset_laws(cartesian, cart, cart1, cart; cmp = ≈)
    end
end

VERSION > v"1.9-DEV" && @testset "Unitful" begin
    @test ICRSCoords(1u"rad", 0.5) === ICRSCoords(1, 0.5)
    @test GalCoords(1u"rad", 0.5u"rad") === GalCoords(1, 0.5)
    @test SuperGalCoords(1u"rad", 0.5u"rad") === SuperGalCoords(1, 0.5)
    @test FK4Coords{1950}(1u"°", 0.5) === FK4Coords{1950}(deg2rad(1), 0.5)
    @test FK4NoETerms{1950}(1u"°", 0.5) === FK4NoETerms{1950}(deg2rad(1), 0.5)
    @test FK5Coords{2000}(1u"°", 0.5) === FK5Coords{2000}(deg2rad(1), 0.5)
    @test EclipticCoords{2000}(1u"°", 0.5u"°") === EclipticCoords{2000}(deg2rad(1), deg2rad(0.5))
    @test AltAzCoords(0.5u"rad", 1u"°") === AltAzCoords(0.5, deg2rad(1))

    @test SkyCoords.lat(u"rad", ICRSCoords(1, 0.5)) === 0.5u"rad"
    @test SkyCoords.lon(u"°", ICRSCoords(1, 0.5)) === rad2deg(1)u"°"

    @test separation(u"rad", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) === 0.7u"rad"
    @test separation(u"°", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) === rad2deg(0.7)u"°"

    @test position_angle(u"rad", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) === Float64(π) * u"rad"
    @test position_angle(u"°", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) === 180.0u"°"

    # offset() works without special Unitful support
    @test offset(ICRSCoords(1, 0.5), 0.1u"rad", 2) === offset(ICRSCoords(1, 0.5), 0.1, 2)
    @test offset(ICRSCoords(1, 0.5), 0.1u"rad", 2u"rad") === offset(ICRSCoords(1, 0.5), 0.1, 2)
    @test offset(ICRSCoords(1, 0.5), 0.1, 100u"°") === offset(ICRSCoords(1, 0.5), 0.1, deg2rad(100))
    @test offset(ICRSCoords(1, 0.5), 0.1u"°", 100u"°") === offset(ICRSCoords(1, 0.5), deg2rad(0.1), deg2rad(100))

    # Element-type-parameterized construction with quantities; these calls used
    # to be ambiguous against the untyped inner constructors
    @test ICRSCoords{Float64}(1u"rad", 0.5) === ICRSCoords(1, 0.5)
    @test GalCoords{Float32}(1u"rad", 0.5u"rad") === GalCoords{Float32}(1, 0.5)
    @test FK4Coords{1950, Float64}(1u"°", 0.5) === FK4Coords{1950}(deg2rad(1), 0.5)
    @test FK4NoETerms{1950, Float64}(1u"°", 0.5) === FK4NoETerms{1950}(deg2rad(1), 0.5)
    @test SuperGalCoords{Float64}(1u"rad", 0.5) === SuperGalCoords(1, 0.5)
    @test FK5Coords{2000, Float64}(1u"°", 0.5) === FK5Coords{2000}(deg2rad(1), 0.5)
    @test EclipticCoords{2000, Float64}(1u"°", 0.5u"°") === EclipticCoords{2000}(deg2rad(1), deg2rad(0.5))
    @test AltAzCoords{Float64}(0.5u"rad", 1u"°") === AltAzCoords(0.5, deg2rad(1))

    # Observer from quantities: angles in any angular unit, altitude in any
    # length unit, mixing with plain radians/meters allowed
    @test Observer(34.2247u"°", -118.0572u"°", 2u"km") === Observer(deg2rad(34.2247), deg2rad(-118.0572), 2000)
    @test Observer(0.5u"rad", -2.06) === Observer(0.5, -2.06)
    @test Observer(0.5, -2.06u"rad", 1742u"m") === Observer(0.5, -2.06, 1742)
    @test_throws Unitful.DimensionError Observer(1742u"m", -2.06)
end

VERSION > v"1.9-DEV" && @testset "DynamicQuantities" begin
    # Construction from quantities strips to plain radians (=== holds for the underlying Float64 fields).
    @test ICRSCoords(1us"rad", 0.5) === ICRSCoords(1, 0.5)
    @test GalCoords(1us"rad", 0.5us"rad") === GalCoords(1, 0.5)
    @test SuperGalCoords(1us"rad", 0.5us"rad") === SuperGalCoords(1, 0.5)
    @test FK4Coords{1950}(1us"deg", 0.5) === FK4Coords{1950}(deg2rad(1), 0.5)
    @test FK4NoETerms{1950}(1us"deg", 0.5) === FK4NoETerms{1950}(deg2rad(1), 0.5)
    @test FK5Coords{2000}(1us"deg", 0.5) === FK5Coords{2000}(deg2rad(1), 0.5)
    @test EclipticCoords{2000}(1us"deg", 0.5us"deg") === EclipticCoords{2000}(deg2rad(1), deg2rad(0.5))
    @test AltAzCoords(0.5us"rad", 1us"deg") === AltAzCoords(0.5, deg2rad(1))

    # Accessors return symbolic quantities in the requested units.
    # Symbolic `Quantity`s compare equal with `==` (not `===`, which is struct identity).
    @test SkyCoords.lat(us"rad", ICRSCoords(1, 0.5)) == 0.5us"rad"
    @test SkyCoords.lon(us"deg", ICRSCoords(1, 0.5)) == rad2deg(1)us"deg"
    @test SkyCoords.lonlat(us"rad", ICRSCoords(1, 0.5)) == (1us"rad", 0.5us"rad")

    @test SkyCoords.separation(us"rad", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) == 0.7us"rad"
    @test SkyCoords.separation(us"deg", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) == rad2deg(0.7)us"deg"

    @test SkyCoords.position_angle(us"rad", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) == Float64(π) * us"rad"
    @test SkyCoords.position_angle(us"deg", ICRSCoords(1, 0.5), ICRSCoords(1, -0.2)) == 180.0us"deg"

    # offset() accepts angular quantities for the separation and position angle
    @test offset(ICRSCoords(1, 0.5), 0.1us"rad", 2) === offset(ICRSCoords(1, 0.5), 0.1, 2)
    @test offset(ICRSCoords(1, 0.5), 0.1us"rad", 2us"rad") === offset(ICRSCoords(1, 0.5), 0.1, 2)
    @test offset(ICRSCoords(1, 0.5), 0.1, 100us"deg") === offset(ICRSCoords(1, 0.5), 0.1, deg2rad(100))
    @test offset(ICRSCoords(1, 0.5), 0.1us"deg", 100us"deg") === offset(ICRSCoords(1, 0.5), deg2rad(0.1), deg2rad(100))

    # ProjectedCoords offsets are stored in radians
    o = ICRSCoords(1, 0.5)
    @test ProjectedCoords(o, SVector(1.0, -2.0) .* us"μrad") ≈ ProjectedCoords(o, SVector(1.0e-6, -2.0e-6))
    @test convert(ICRSCoords, ProjectedCoords(o, SVector(1.0, -2.0) .* us"μrad")) ≈
          convert(ICRSCoords, ProjectedCoords(o, SVector(1.0e-6, -2.0e-6)))
    @test_throws DynamicQuantities.DimensionError ProjectedCoords(o, SVector(1.0, 0.0) .* us"m")

    # Element-type-parameterized construction with quantities; these calls used
    # to be ambiguous against the untyped inner constructors
    @test ICRSCoords{Float64}(1us"rad", 0.5) === ICRSCoords(1, 0.5)
    @test GalCoords{Float32}(1us"rad", 0.5us"rad") === GalCoords{Float32}(1, 0.5)
    @test FK4Coords{1950, Float64}(1us"deg", 0.5) === FK4Coords{1950}(deg2rad(1), 0.5)
    @test FK4NoETerms{1950, Float64}(1us"deg", 0.5) === FK4NoETerms{1950}(deg2rad(1), 0.5)
    @test SuperGalCoords{Float64}(1us"rad", 0.5) === SuperGalCoords(1, 0.5)
    @test FK5Coords{2000, Float64}(1us"deg", 0.5) === FK5Coords{2000}(deg2rad(1), 0.5)
    @test EclipticCoords{2000, Float64}(1us"deg", 0.5us"deg") === EclipticCoords{2000}(deg2rad(1), deg2rad(0.5))
    @test AltAzCoords{Float64}(0.5us"rad", 1us"deg") === AltAzCoords(0.5, deg2rad(1))

    # Observer from quantities: angles in any angular unit, altitude in any
    # length unit, mixing with plain radians/meters allowed
    @test Observer(34.2247us"deg", -118.0572us"deg", 2us"km") === Observer(deg2rad(34.2247), deg2rad(-118.0572), 2000)
    @test Observer(0.5us"rad", -2.06) === Observer(0.5, -2.06)
    @test Observer(0.5, -2.06us"rad", 1742us"m") === Observer(0.5, -2.06, 1742)
    @test_throws DynamicQuantities.DimensionError Observer(1742us"m", -2.06)
end

# Constructor methods across base and the units extensions are kept mutually
# disjoint or covered; a regression here means a new method pair needs the same
# treatment (see the typed slots in ext/UnitfulExt.jl and ext/DynamicQuantitiesExt.jl)
VERSION > v"1.9-DEV" && @testset "method ambiguities" begin
    exts = [
        Base.get_extension(SkyCoords, ext) for ext in
            (:AccessorsExt, :DynamicQuantitiesExt, :MakieExt, :NearestNeighborsExt, :SOFAExt, :UnitfulExt)
    ]
    @test isempty(detect_ambiguities(SkyCoords, filter(!isnothing, exts)...))
end

@testset "equality" begin
    @testset for T in [ICRSCoords, GalCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK5Coords{2000}, EclipticCoords{2000}, AltAzCoords]
        # 1.25 is exactly representable in Float32, so c1 and c3 hold the same value
        c1 = T(1.0, 1.25)
        c2 = T(1.0, 1.251)
        c3 = T{Float32}(1.0, 1.25)
        c4 = T{Float32}(1.0, 1.251)
        @test c1 == c1
        @test c1 == c3
        @test c1 != c2
        @test c1 != c4
        @test c1 ≈ c1
        @test c1 ≈ c3
        @test !(c1 ≈ c2)
        @test !(c1 ≈ c4)
        @test c1 ≈ c2  rtol = 1.0e-3
        @test c1 ≈ c4  rtol = 1.0e-3

         # longitude comparison is periodic: points on either side of the
         # lon = 0 wrap are still ≈. Built through `fromlonlat` so the wrap
         # value lands in the longitude slot for every frame (AltAzCoords
         # takes (alt, az), i.e. (lat, lon))
         @test SkyCoords.fromlonlat(T, eps(), 1) ≈ SkyCoords.fromlonlat(T, 0, 1)
         @test SkyCoords.fromlonlat(T, eps(), 1) ≈ SkyCoords.fromlonlat(T, -eps(), 1)
         @test !(SkyCoords.fromlonlat(T, π, 1) ≈ SkyCoords.fromlonlat(T, -π + 1.0e-3, 1))
         @test SkyCoords.fromlonlat(T, π, 1) ≈ SkyCoords.fromlonlat(T, -π + 1.0e-3, 1)  atol = 1.0e-2

        # `==` implies equal hashes, so value-equal coordinates of different
        # element types collapse in a Set; c2 and c4 stay distinct because
        # 1.251 rounds to different values in Float32 and Float64
        @test hash(c1) == hash(c3)
        @test length(Set([c1, c2, c3, c4])) == 3
    end

    # different frames never compare equal, even with equal angles
    @test ICRSCoords(1, 1.2) != GalCoords(1, 1.2)
    @test FK5Coords{2000}(1, 1.2) != FK5Coords{1950}(1, 1.2)
    @test ICRSCoords(0, 0) != cartesian(ICRSCoords(0, 0))

    # CartesianCoords: same frame tag and equal vectors, any element type
    @test CartesianCoords{ICRSCoords}(1, 0, 0) == CartesianCoords{ICRSCoords, Float32}(1, 0, 0)
    @test hash(CartesianCoords{ICRSCoords}(1, 0, 0)) == hash(CartesianCoords{ICRSCoords, Float32}(1, 0, 0))
    @test CartesianCoords{ICRSCoords}(1, 0, 0) != CartesianCoords{GalCoords}(1, 0, 0)

    @test_broken (!(ICRSCoords(1, 1.2) ≈ FK5Coords{2000}(1, 1.2)); true)
    @test_broken (!(FK5Coords{2000}(1, 1.2) ≈ FK5Coords{1950}(1, 1.2)); true)
end

@testset "conversion" begin
    systems = (ICRSCoords, FK4Coords{1950}, FK4Coords{1975}, FK4NoETerms{1950}, FK4NoETerms{1975}, FK5Coords{2000}, FK5Coords{1975}, EclipticCoords{2000}, EclipticCoords{1975}, GalCoords)
    for IN_SYS in systems, OUT_SYS in systems
        coord_in = IN_SYS(rand(rng), rand(rng))
        coord_out = convert(OUT_SYS, coord_in)
        # Test pipe and constructor conversion
        @test coord_out == OUT_SYS(coord_in)
        @test coord_out == coord_in |> OUT_SYS
    end
end

@testset "AltAz" begin
    # construction, promotion, and azimuth normalization
    @test AltAzCoords(0.5, 1) === AltAzCoords{Float64}(0.5, 1.0)
    @test AltAzCoords(0.5f0, 1.0f0) === AltAzCoords{Float32}(0.5, 1.0)
    @test AltAzCoords(0.3, 2π + 0.1).az ≈ 0.1
    @test SkyCoords.lon(AltAzCoords(0.3, 1.2)) == 1.2
    @test SkyCoords.lat(AltAzCoords(0.3, 1.2)) == 0.3

    @test Observer(1, 2) === Observer{Float64}(1.0, 2.0, 0.0)
    @test Observer(1.0f0, 2.0f0, 3.0f0) === Observer{Float32}(1.0, 2.0, 3.0)

    # element-type-only conversion stays within the frame
    @test convert(AltAzCoords, AltAzCoords(0.3, 0.4)) === AltAzCoords(0.3, 0.4)
    @test @inferred(convert(AltAzCoords{Float32}, AltAzCoords(0.3, 0.4))) isa AltAzCoords{Float32}
    @test convert(AltAzCoords{Float32}, AltAzCoords(0.3, 0.4)) ≈ AltAzCoords{Float32}(0.3, 0.4)

    # changing the frame without an observer location and time is undefined,
    # whichever way the conversion is spelled
    @test_throws ArgumentError convert(AltAzCoords, ICRSCoords(1, 1.2))
    @test_throws ArgumentError convert(ICRSCoords, AltAzCoords(1, 2))
    @test_throws ArgumentError AltAzCoords(ICRSCoords(1, 1.2))
    @test_throws ArgumentError GalCoords(AltAzCoords(1, 2))
    @test_throws ArgumentError convert(EclipticCoords{2000}, AltAzCoords(1, 2))
    @test_throws ArgumentError convert(AltAzCoords, EclipticCoords{2000}(1, 1.2))
    # ProjectedCoords lives in its origin's frame, so a projection around a
    # celestial origin still requires an observer, while one around an AltAz
    # origin converts through freely
    @test_throws ArgumentError convert(AltAzCoords, project(ICRSCoords(1.1, 0.2), ICRSCoords(1.15, 0.25)))
    paz = project(AltAzCoords(0.3, 1.2), AltAzCoords(0.35, 1.25))
    @test convert(AltAzCoords, paz) ≈ AltAzCoords(0.35, 1.25)
    @test_throws ArgumentError convert(ICRSCoords, paz)

    # azimuth comparison is periodic: nearly-north headings are ≈
    @test AltAzCoords(0.3, eps()) ≈ AltAzCoords(0.3, -eps())
    @test !(AltAzCoords(0.3, eps()) ≈ AltAzCoords(0.3, π))

    # FK4 pairs exercise the `frame_transform` disambiguation methods
    @test_throws ArgumentError convert(FK4Coords{1950}, AltAzCoords(1, 2))
    @test_throws ArgumentError convert(AltAzCoords, FK4Coords{1950}(1, 1.2))
    @test_throws ArgumentError convert(FK4NoETerms{1950}, AltAzCoords(1, 2))
    @test_throws ArgumentError convert(AltAzCoords, FK4NoETerms{1950}(1, 1.2))

    # Cartesian representations work within the horizontal frame, but changing
    # the frame still requires an observer location and time
    cc = @inferred convert(CartesianCoords{AltAzCoords}, AltAzCoords(0.3, 1.2))
    @test cc isa CartesianCoords{AltAzCoords, Float64}
    @test vec(cc) == vec(cartesian(AltAzCoords(0.3, 1.2)))
    @test convert(AltAzCoords{Float64}, cc) ≈ AltAzCoords(0.3, 1.2)
    @test CartesianCoords{AltAzCoords{Float32}}(AltAzCoords(0.3, 1.2)) isa CartesianCoords{AltAzCoords{Float32}, Float32}
    @test_throws ArgumentError convert(CartesianCoords{ICRSCoords}, AltAzCoords(0.3, 1.2))
    @test_throws ArgumentError convert(CartesianCoords{ICRSCoords}, cc)
    @test_throws ArgumentError convert(AltAzCoords{Float64}, cartesian(ICRSCoords(1, 1.2)))

    # spherical/cartesian round trips and offset preserve the (alt, az)
    # argument order through the `fromlonlat` hook
    altaz = AltAzCoords(0.3, 1.2)
    @test @inferred(spherical(cartesian(altaz))) isa AltAzCoords{Float64}
    @test spherical(cartesian(altaz)) ≈ altaz
    altaz2 = AltAzCoords(0.25, 1.15)
    sep, pa = offset(altaz, altaz2)
    @test @inferred(offset(altaz, sep, pa)) isa AltAzCoords{Float64}
    @test offset(altaz, sep, pa) ≈ altaz2

    # M13 observed from Mount Wilson at 2021-11-08T04:00 UTC.
    # Reference values are cross-checked against astropy (see astropy.jl for a
    # comparison with identical Earth orientation parameters).
    mt_wilson = Observer(deg2rad(34.2247), deg2rad(-118.0572), 1742)
    jd = 2459526.5 + 4 / 24
    m13 = ICRSCoords(deg2rad(250.423475), deg2rad(36.4613194))
    obs = AltAzCoords(m13, mt_wilson, jd)
    @test rad2deg(obs.alt) ≈ 13.357744229945306  rtol = 1.0e-9
    @test rad2deg(obs.az) ≈ 305.2066098441702  rtol = 1.0e-9

    # round trips through every celestial frame, including the non-rotational
    # FK4Coords (the extension converts through ICRS with `frame_transform`)
    @test ICRSCoords(obs, mt_wilson, jd) ≈ m13  atol = 1.0e-9
    for T in (ICRSCoords, GalCoords, SuperGalCoords, FK4Coords{1950}, FK4NoETerms{1950}, FK5Coords{2000}, EclipticCoords{2000})
        back = T(obs, mt_wilson, jd)
        @test back isa T
        @test AltAzCoords(back, mt_wilson, jd) ≈ obs  atol = 1.0e-9
    end
    # Cartesian input converts through ICRS inside the extension as well
    @test AltAzCoords(cartesian(m13), mt_wilson, jd) ≈ obs  atol = 1.0e-12

    # refraction lifts the apparent altitude and leaves the azimuth unchanged
    refr = AltAzCoords(m13, mt_wilson, jd; pressure = 820, temperature = 10, relative_humidity = 0.4)
    @test refr.alt > obs.alt
    @test refr.az ≈ obs.az
    @test ICRSCoords(refr, mt_wilson, jd; pressure = 820, temperature = 10, relative_humidity = 0.4) ≈ m13  atol = 1.0e-7

    # Earth orientation parameters shift the result
    @test separation(AltAzCoords(m13, mt_wilson, jd; dut1 = 0.5), obs) > 0

    # converting between two horizontal frames is ambiguous
    @test_throws ArgumentError AltAzCoords(obs, mt_wilson, jd)
    @test_throws ArgumentError AltAzCoords{Float64}(obs, mt_wilson, jd)

    # angles between simultaneous observations match the celestial frame
    # (up to differential aberration)
    c2 = ICRSCoords(deg2rad(250.0), deg2rad(36.0))
    obs2 = AltAzCoords(c2, mt_wilson, jd)
    @test separation(obs, obs2) ≈ separation(m13, c2)  atol = 1.0e-6

    # AltAzFrame bundles the same observing context as the (observer, jd; kwargs)
    # shorthands, which construct one in place
    frame = AltAzFrame(mt_wilson, jd)
    @test AltAzCoords(m13, frame) == obs
    @test ICRSCoords(obs, frame) == ICRSCoords(obs, mt_wilson, jd)
    frame_refr = AltAzFrame(mt_wilson, jd; pressure = 820, temperature = 10, relative_humidity = 0.4)
    @test AltAzCoords(m13, frame_refr) == refr
    @test ICRSCoords(refr, frame_refr) ≈ m13  atol = 1.0e-7

    # repeated conversions reuse the astrometry context cached on first use
    @test frame.cache[] !== nothing
    @test AltAzCoords(m13, frame) == obs

    # frames compare by their observing circumstances; the internal cache
    # (filled for `frame` above, still empty for a fresh frame) does not count
    @test frame == AltAzFrame(mt_wilson, jd)
    @test hash(frame) == hash(AltAzFrame(mt_wilson, jd))
    @test AltAzFrame(mt_wilson, jd).cache[] === nothing
    @test frame != frame_refr
    @test frame != AltAzFrame(mt_wilson, jd; dut1 = 0.5)
    @test frame != AltAzFrame(mt_wilson, jd + 1)

    # printing shows the constructor form with only the non-default keywords
    @test repr(frame) == "AltAzFrame($(repr(mt_wilson)), $jd)"
    @test occursin("pressure = 820.0", repr(frame_refr))
    @test !occursin("wavelength", repr(frame_refr))
    @test !occursin("cache", repr(frame_refr))

    # frames and observers broadcast as scalars
    @test AltAzFrame.(mt_wilson, [jd, jd + 1]) == [frame, AltAzFrame(mt_wilson, jd + 1)]
    @test AltAzCoords.([m13, c2], frame) == [obs, obs2]

    # converting between two horizontal frames names both contexts explicitly
    frame2 = AltAzFrame(mt_wilson, jd + 1 / 24)
    obs_later = AltAzCoords(m13, frame2)
    @test AltAzCoords(obs, frame, frame2) ≈ obs_later  atol = 1.0e-8
    @test AltAzCoords(cartesian(obs), frame, frame2) ≈ obs_later  atol = 1.0e-8
    # a single frame is ambiguous, whichever way it is spelled
    @test_throws ArgumentError AltAzCoords(obs, frame)
    @test_throws ArgumentError AltAzCoords{Float64}(obs, frame)
    @test_throws ArgumentError AltAzCoords(cartesian(obs), frame)

    # Cartesian horizontal input converts out through its spherical form
    @test ICRSCoords(cartesian(obs), frame) ≈ ICRSCoords(obs, frame)

    # eltype-parameterized celestial targets work (regression: these were
    # ambiguous against the untyped two-argument inner constructors)
    @test ICRSCoords{Float32}(obs, frame) isa ICRSCoords{Float32}
    @test FK5Coords{2000, Float64}(obs, frame) == FK5Coords{2000}(obs, frame)
end

VERSION >= v"1.9" && @testset "plotting with Makie" begin
    coo = ICRSCoords(1, 1.2)

    @test Makie.convert_arguments(Makie.Scatter, coo) == ([Makie.Point(1, 1.2)],)
    @test Makie.convert_arguments(Makie.Scatter, [coo]) == ([Makie.Point(1, 1.2)],)
    @test Makie.convert_arguments(Makie.Lines, [coo, coo]) == ([Makie.Point(1, 1.2), Makie.Point(1, 1.2)],)
    @test Makie.convert_arguments(Makie.Lines, [coo][1:0]) == ([],)
end

# FK4Coords is included here even though matching goes through
# CartesianCoords{ICRSCoords} internally: `frame_transform` handles its
# non-rotational E-terms correction on the Cartesian pathway too.
VERSION >= v"1.9" && @testset "Matching ($T1, $T2)" for T1 in [ICRSCoords, GalCoords, FK5Coords{2000}, EclipticCoords{2000}, FK4Coords{1950}, FK4NoETerms{1950}], T2 in [ICRSCoords, GalCoords, FK5Coords{2000}, EclipticCoords{2000}, FK4Coords{1950}, FK4NoETerms{1950}]
    ## data generation
    N = 1000
    lons = 2pi .* rand(rng, N) # (0, 2π)
    lats = pi .* (rand(rng, N) .- 0.5) # (-π, π)
    refcat = T1.(lons, lats)
    tree = KDTree(refcat)
    # Test mixed coordinate input to KDTree
    @test KDTree([refcat[1], refcat[2]]).data ≈ KDTree([refcat[1], convert(T2, refcat[2])]).data
    @test_throws ArgumentError KDTree(T1[]) # empty data throws
    @test_throws ArgumentError nn(tree, T1[]) # empty coords throws
    @test_throws ArgumentError knn(tree, T1[], 2) # empty coords throws
    for n in (1, 10, N)
        # Test single coord
        @test nn(tree, convert(T2, refcat[n]))[1] == n
        # Test multiple coords
        @test nn(tree, convert.(Ref(T2), [refcat[n], refcat[2]]))[1] == [n, 2]
        # Test knn, single coord
        id, sep = knn(tree, convert(T2, refcat[n]), 2)
        @test length(id) == length(sep) == 2
        @test n in id
        # Test knn with multiple coords which returns a vector of vectors
        # First dimension is number of points=3, second is arg k=2
        id, sep = knn(tree, convert.(Ref(T2), [refcat[n], refcat[2], refcat[3]]), 2)
        @test length(id) == length(sep) == 3
        @test all(length(id[i]) .== length(sep[i]) .== 2 for i in eachindex(id, sep))
        @test all((n in id[1], 2 in id[2], 3 in id[3]))
        id, sep = knn(tree, convert.(Ref(T2), [refcat[n], refcat[2], refcat[3]]), 2, true)
        @test (id[1][1] == n) & (id[2][1] == 2) & (id[3][1] == 3) # Order guaranteed by sortres = true
        # Test match
        rr = randperm(rng, n)
        matchcat = convert.(Ref(T2), refcat)[rr]
        id, sep = SkyCoords.match(refcat, matchcat)
        @test id == rr
        @test all(isapprox.(sep, 0; atol = 1.0e-12))
        id2, sep2 = SkyCoords.match(tree, matchcat)
        @test id2 == id
        @test sep == sep2
        # Test with nthneighbor != 1
        id3, sep3 = SkyCoords.match(refcat, matchcat; nthneighbor = 2)
        @test all(id3 .!= id2)
        @test all(sep3 .> sep2)
        kid, ksep = knn(tree, matchcat[n], 2, false)
        # sortres = false does not guarantee order;
        # the second neighbor is whichever one has greater separation
        a = argmax(ksep)
        @test id3[n] == kid[a]
        @test sep3[n] ≈ ksep[a]
        kid, ksep = knn(tree, matchcat[n], 2, true)
        @test id3[n] == kid[2]
        @test sep3[n] ≈ ksep[2]
        # Test with CartesianCoords
        @test SkyCoords.match(refcat, convert.(Ref(CartesianCoords{T2}), refcat)[rr])[1] == rr
        @test SkyCoords.match(convert.(Ref(CartesianCoords{T1}), refcat), convert.(Ref(T2), refcat)[rr])[1] == rr
    end
    ir = inrange(tree, convert(T2, refcat[1]), 0.1)
    @test sort(ir) == sort(knn(tree, convert(T2, refcat[1]), length(ir))[1])
    @test reduce(==, inrange(tree, convert.(Ref(T2), [refcat[1], refcat[1]]), 0.1))
    @test_nowarn KDTree(reshape(refcat, (100, 10)))
    # Test non-vector input, nn
    id1, sep1 = nn(tree, reshape(refcat[1:4], (2, 2)))
    @test size(id1) == size(sep1) == (2, 2)
    id2, sep2 = nn(tree, refcat[1:4])
    @test (vec(id1) == id2) & (vec(sep1) == sep2)
    # Test non-vector input, knn
    id1, sep1 = knn(tree, reshape(refcat[1:4], (2, 2)), 3)
    @test size(id1) == size(sep1) == (2, 2)
    id2, sep2 = knn(tree, refcat[1:4], 3)
    @test (vec(id1) == id2) & (vec(sep1) == sep2)
    # Test non-vector input, match
    rr = randperm(rng, 1000)
    matchcat = refcat[rr]
    @test_throws ArgumentError SkyCoords.match(refcat, ICRSCoords[])
    @test_throws ArgumentError SkyCoords.match(ICRSCoords[], matchcat)
    id1, sep1 = SkyCoords.match(reshape(refcat, (10, 100)), reshape(matchcat, (100, 10)))
    id2, sep2 = SkyCoords.match(refcat, matchcat)
    @test size(id1) == size(sep1) == (100, 10)
    @test size(id2) == size(sep2) == (1000,)
    @test (vec(id1) == id2 == rr) & (vec(sep1) == sep2)
    id1, sep1 = SkyCoords.match(reshape(refcat, (10, 100)), reshape(matchcat, (100, 10)); nthneighbor = 2)
    id2, sep2 = SkyCoords.match(refcat, matchcat)
end
