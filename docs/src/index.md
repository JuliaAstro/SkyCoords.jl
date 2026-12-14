# SkyCoords.jl

[![GitHub](https://img.shields.io/badge/Code-GitHub-black.svg)](https://github.com/JuliaAstro/SkyCoords.jl)
[![Test](https://github.com/JuliaAstro/SkyCoords.jl/actions/workflows/Test.yml/badge.svg)](https://github.com/JuliaAstro/SkyCoords.jl/actions/workflows/Test.yml)
[![PkgEval](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/S/SkyCoords.svg)](https://juliaci.github.io/NanosoldierReports/pkgeval_badges/report.html)
[![codecov](https://codecov.io/gh/JuliaAstro/SkyCoords.jl/graph/badge.svg?token=0WIe7bWYFj)](https://codecov.io/gh/JuliaAstro/SkyCoords.jl)

SkyCoords.jl provides a type system for astronomical coordinate systems with appropriate conversions between them.

## Installation
From the Julia REPL

```julia-repl
pkg> add SkyCoords

julia> using SkyCoords
```

```@meta
DocTestSetup = :(using SkyCoords)
```

## Usage


There are currently eight supported coordinate systems. The following
immutable types are used to represent coordinates in each system:

- [`ICRSCoords`](@ref): ICRS coordinates system
- [`GalCoords`](@ref): Galactic coordinates system
- [`SuperGalCoords`](@ref): Supergalactic coordinates system
- [`FK4Coords`](@ref): FK4 coordinates system (with arbitrary Besselian equinox)
- [`FK4NoETerms`](@ref): FK4 coordinates system without the E-terms of aberration (with arbitrary Besselian equinox)
- [`FK5Coords`](@ref): FK5 coordinates system (with arbitrary equinox)
- [`EclipticCoords`](@ref): Ecliptic coordinates system
- [`AltAzCoords`](@ref): Horizontal (altitude/azimuth) coordinates system, tied to an [`Observer`](@ref) location and time via an [`AltAzFrame`](@ref)

Each type holds a longitude and latitude, and each is a subtype of
[`AbstractSkyCoords`](@ref).

```jldoctest
julia> c1 = ICRSCoords(0.0, 0.0)  # inputs are ra, dec in radians
ICRSCoords{Float64}(0.0, 0.0)

julia> c1.ra # access ra, dec individually
0.0

julia> c2 = convert(GalCoords, c1) # convert to a different system
GalCoords{Float64}(1.6814027872278692, -1.0504884034813007)

julia> c2.l # Note that galactic coordinate fields are l, b
1.6814027872278692

julia> c1 |> FK5Coords{2000} # Can use piping syntax for conversion
FK5Coords{2000, Float64}(1.1102233723050067e-7, 4.411803426976326e-8)
```
### Units

There is built-in support for units via [Unitful.jl](https://github.com/PainterQubits/Unitful.jl)

```jldoctest unitangles
julia> using Unitful

julia> c = ICRSCoords(0.11255u"°", 0.00091u"rad")
ICRSCoords{Float64}(0.0019643680731196178, 0.00091)

julia> c2 = FK5Coords{2000}(0.1u"rad", 0.5)
FK5Coords{2000, Float64}(0.1, 0.5)

julia> SkyCoords.lat(u"μrad", c)
910.0 μrad
```

Units are equally supported via [DynamicQuantities.jl](https://github.com/SymbolicML/DynamicQuantities.jl). Because DynamicQuantities represents angles as dimensionless SI quantities, use its *symbolic* units (`us"..."`) when you want a result expressed in a specific angular unit:

```jldoctest dynamicquantities
julia> using DynamicQuantities

julia> c = ICRSCoords(0.11255us"deg", 0.00091us"rad")
ICRSCoords{Float64}(0.0019643680731196178, 0.00091)

julia> c2 = FK5Coords{2000}(0.1us"rad", 0.5)
FK5Coords{2000, Float64}(0.1, 0.5)

julia> SkyCoords.lat(us"μrad", c)
910.0 μrad
```

Angles must be `Number`s, so use `Quantity` or `RealQuantity` rather than `GenericQuantity`, which DynamicQuantities provides for non-numeric values such as arrays.

### Parsing from strings

The [AstroAngles.jl](https://github.com/JuliaAstro/AstroAngles.jl) package provides convenient string parsing utilities

```jldoctest astroangles
julia> using AstroAngles

julia> c3 = ICRSCoords(hms"05:34:31.94", dms"+22:00:52.2")
ICRSCoords{Float64}(1.4596726677614607, 0.3842255081802917)
```

for example, to load coordinates from a target list

```julia-repl
julia> using CSV, DataFrames

julia> table = CSV.File("target_list.csv") |> DataFrame;

julia> [table.ra table.dec]
203×2 Matrix{String}:
 "00 05 01.42"  "40 03 35.82"
 "00 05 07.52"  "73 13 11.34"
 "00 36 01.40"  "-11 12 13.00"
[...]

julia> coords = @. ICRSCoords(hms2rad(table.ra), dms2rad(table.dec))
203-element Vector{ICRSCoords{Float64}}:
 ICRSCoords{Float64}(0.021919880964005448, 0.6991780256843024)
 ICRSCoords{Float64}(0.022363485482220672, 1.277926878539953)
 ICRSCoords{Float64}(0.15718144355252264, -0.19553990200190915)
[...]
```

### Angular Separation between Coordinates

The [`separation`](@ref) function allows you to compute the angular (great-circle)
distance between two coordinates, in radians, using
the [Vincenty formula](http://en.wikipedia.org/wiki/Great-circle_distance).  The
coordinates can be also given in different systems.  For example, according to
SIMBAD the `FK5Coords{2000}` coordinates
of [Mizar](http://simbad.u-strasbg.fr/simbad/sim-id?Ident=MIZAR) are

```jldoctest sep
julia> mizar = FK5Coords{2000}(3.507787, 0.958628)
FK5Coords{2000, Float64}(3.507787, 0.958628)
```

while the `GalCoords` coordinates of Alcor are

```jldoctest sep
julia> alcor = GalCoords(1.968189, 1.072829)
GalCoords{Float64}(1.968189, 1.072829)
```

Their angular separation is given by

```jldoctest sep
julia> separation(mizar, alcor) # Radians
0.0034353091694529665

julia> rad2deg(separation(mizar, alcor)) * 60 # Arcminutes
11.809723003934828
```

We can then find the position angle from Mizar to Alcor with [`position_angle`](@ref):

```jldoctest sep
julia> position_angle(mizar, alcor) # radians
1.244602401241787

julia> position_angle(mizar, alcor) |> rad2deg # degrees
71.31046476300224
```

### Offsets between Coordinates

By applying a separation and position angle to a coordinate with the [`offset`](@ref) function, we can produce a new coordinate that is offset by that amount:

```jldoctest offs
julia> c1 = ICRSCoords(deg2rad(1), deg2rad(1))
ICRSCoords{Float64}(0.017453292519943295, 0.017453292519943295)

julia> c2 = ICRSCoords(deg2rad(2), deg2rad(2))
ICRSCoords{Float64}(0.03490658503988659, 0.03490658503988659)

julia> sep = separation(c1, c2)
0.024678297290546686

julia> pa = position_angle(c1, c2)
0.785017383892913

julia> offset(c1, sep, pa) ≈ c2
true
```

The inverse operation, computing the separation and position angle from coordinate `c1` to coordinate `c2`, is also supported:

```jldoctest offs
julia> offset(c1, c2) .≈ (sep, pa)
(true, true)
```

### Comparing Coordinates

`==` compares what two coordinates store: their frame, their representation, and their exact values. Element types do not need to match, although values that round differently, like `0.2` and `0.2f0`, are not equal. No conversion is performed, so two descriptions of one point on the sky in different frames or representations are not equal:

```jldoctest compare
julia> c = ICRSCoords(1.0, 0.2);

julia> c == convert(GalCoords, c)
false

julia> c == cartesian(c)
false
```

Converting back to the original frame does not make `==` reliable either, because each conversion rounds, so a round trip often does not return exactly the same values. `≈` applies a tolerance to the stored values and is not defined between spherical coordinates in different frames.

To test whether two coordinates are the same point on the sky, compare their [`separation`](@ref) to a tolerance suited to your application. It accepts coordinates in different frames and representations, except for [`AltAzCoords`](@ref), which need an [`AltAzFrame`](@ref) to convert to or from another frame:

```jldoctest compare
julia> separation(c, convert(GalCoords, c)) < 1e-9 # Radians
true

julia> separation(c, cartesian(c)) < 1e-9
true
```

## Catalog Matching

SkyCoords.jl offers coordinate catalog matching functionality through an extension that depends on [NearestNeighbors.jl](https://github.com/KristofferC/NearestNeighbors.jl). This functionality requires Julia ≥ v1.9 and `NearestNeighbors.jl` to be loaded (e.g., `using NearestNeighbors.jl`).

The [`SkyCoords.match`](@ref) function can match two catalogs of coordinates with an interface similar to Astropy's `match_coordinates_sky`. This function operates on two arrays of coordinates, the first being the "reference" catalog that will be searched to find the closest coordinates to those in the second catalog. This function returns the indices into the reference catalog of the matches and the angular separation (in radians) between each coordinate and its match in the reference catalog.

```jldoctest matching
using NearestNeighbors # Required to use `match` method
using SkyCoords
# Generate random coordinates
N = 1000
lons = 2pi .* rand(N) # (0, 2π)
lats = pi .* (rand(N) .- 0.5) # (-π, π)
# The catalog to match against
refcat = ICRSCoords.(lons, lats)
# The catalog of coordinates for which you want to find neighbors in "refcat"
matchcat = refcat[[1,5,10]]

ids, sep = SkyCoords.match(refcat, matchcat)
ids == [1,5,10] # Indices for which `refcat[ids]` match to `matchcat`
# output
true
```

Note that [`SkyCoords.match`](@ref) is not exported (to avoid clashing with `Base.match`) and should be used via the qualified signature `SkyCoords.match` (as above) or explicitly imported (e.g., `using SkyCoords: match`).

This extension additionally supports construction of [`NearestNeighbors.KDTree`](@ref KDTree)s from `AbstractArray{<:AbstractSkyCoords}` and extends methods for general nearest neighbors queries ([`nn`](@ref), [`knn`](@ref)) and queries for all neighbors within a given separation ([`inrange`](@ref), similar to Astropy's `search_around_sky`).

More complicated catalog joins are supported by the [FlexiJoins.jl](https://github.com/JuliaAPlavin/FlexiJoins.jl) package. For example, if `L` and `R` are two catalogs with coordinate keys `:coordsL` and `:coordsR` respectively, the two catalogs can be joined based on angular separation with `FlexiJoins.innerjoin((L, R), FlexiJoins.by_distance(:coordsL, :coordsR, SkyCoords.separation, <=(0.1)))` where the final condition indicates you only want to keep matches that have separations less than or equal to 0.1 rad. See their documentation on astronomy-specific applications [here](https://aplavin.github.io/FlexiJoins.jl/notebooks/skycoords.html).

## Accuracy

All the supported conversions have been compared to the results of
[astropy.coordinates](https://docs.astropy.org/en/stable/coordinates/) (to better than 0.0001 arcsec agreement for `Float64`).
In turn, [astropy.coordinates](https://docs.astropy.org/en/stable/coordinates/) has been tested against many other tools.

## Performance

For small and moderate numbers of coordinates, conversions are much
faster than [astropy.coordinates](https://docs.astropy.org/en/stable/coordinates/) in Python. The following plot shows the
performance for converting ICRS coordinates to various other systems
(Galactic, FK5J2000 and FK5J1975), using [astropy.coordinates](https://docs.astropy.org/en/stable/coordinates/) (`py_*`
labels) and SkyCoords.jl (`jl_*` labels). The x axis denotes the
number of coordinates being simultaneously converted, with 1
corresponding to scalar coordinates.

![times](assets/bench.png)

| Specs           |                                        |
|:----------------|:---------------------------------------|
| CPU             | Intel core i5-8259U @ 2.3GHz (4 cores) |
| RAM             | 16GB                                   |
| Julia Version   | 1.2                                    |
| Python Version  | 3.7                                    |
| Astropy Version | 3.1.2                                  |

For scalar coordinates, SkyCoords.jl is up to 100,000 times
faster. For very large vectors of one million coordinates or more,
SkyCoords.jl is 2-4 times faster.  The source code for these
benchmarks can be found in `bench/`.

## Contributing

If you would like to contribute to SkyCoords please head over to the [GitHub page](https://github.com/juliaastro/skycoords.jl) and file an issue or open a pull request!
