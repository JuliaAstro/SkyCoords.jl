module UnitfulExt

using Unitful
using SkyCoords

# The units `SkyCoords._ustrip` converts quantities to. Constant propagation
# folds the lookup, keeping callers type-stable.
const _UNITS = (rad = u"rad", m = u"m", s = u"s", hPa = u"hPa", °C = u"°C", μm = u"μm")
Base.@constprop :aggressive SkyCoords._ustrip(unit::Symbol, x::Quantity) = ustrip(_UNITS[unit], x)

SkyCoords.lon(u::Unitful.Units, c) = SkyCoords.lon(c) * u"rad" |> u
SkyCoords.lat(u::Unitful.Units, c) = SkyCoords.lat(c) * u"rad" |> u
SkyCoords.lonlat(u::Unitful.Units, c) = SkyCoords.lonlat(c) .* u"rad" .|> u

SkyCoords.separation(u::Unitful.Units, c1, c2) = SkyCoords.separation(c1, c2) * u"rad" |> u
SkyCoords.position_angle(u::Unitful.Units, c1, c2) = SkyCoords.position_angle(c1, c2) * u"rad" |> u

end
