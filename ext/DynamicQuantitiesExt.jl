module DynamicQuantitiesExt

using DynamicQuantities
using SkyCoords
using StaticArrays: SVector

# The units `SkyCoords._ustrip` converts quantities to (DynamicQuantities has
# no hPa). Constant propagation folds the lookup, keeping callers type-stable.
const _UNITS = (rad = u"rad", m = u"m", s = u"s", hPa = 100u"Pa", °C = ua"degC", μm = u"μm")
Base.@constprop :aggressive SkyCoords._ustrip(unit::Symbol, x::UnionAbstractQuantity) = ustrip(_UNITS[unit], x)

# A DynamicQuantities type does not carry its unit, so the radians `offset` and
# `oftype` compute could not be stored back in it: store radians instead
SkyCoords.ProjectedCoords(origin::AbstractSkyCoords, offset::SVector{2, <:AbstractQuantity}) =
    ProjectedCoords(origin, map(SkyCoords._radians, offset))

SkyCoords.lon(u::UnionAbstractQuantity, c) = SkyCoords.lon(c) * u"rad" |> u
SkyCoords.lat(u::UnionAbstractQuantity, c) = SkyCoords.lat(c) * u"rad" |> u
SkyCoords.lonlat(u::UnionAbstractQuantity, c) = SkyCoords.lonlat(c) .* u"rad" .|> u

SkyCoords.separation(u::UnionAbstractQuantity, c1, c2) = SkyCoords.separation(c1, c2) * u"rad" |> u
SkyCoords.position_angle(u::UnionAbstractQuantity, c1, c2) = SkyCoords.position_angle(c1, c2) * u"rad" |> u

end
