# Manual flood-typing benchmark (Upper Colorado)

`hamshaw2026_upper_colorado_manual_flood_typing.csv` is
`UpperColorado_Manual_Flood_Typing.csv` from:

> Hamshaw, S.D., Murphy, S.Y., Baker, K.K., Taylor, N.J., Bartles, M., Breverman, A., Mika, M.,
> Morrison, A., and Karlovits, G., 2026, Historical Flood Typing Classifications for Select River
> Basins across the Conterminous United States: U.S. Geological Survey data release,
> https://doi.org/10.5066/P13G2ZJW.
> ScienceBase child item 687a985cd4be020457c7b253; parent 687a847ed4be020457c7b19c.
> License: CC0 (public domain).

`hamshaw2026_data_dictionary.csv` is the release's data dictionary.

The file holds expert manual flood types (Rainfall, Snowmelt, Mixed, ...) for annual-maximum peaks
at 09047500, 09149500 and 09166500, all in our network. It is described in Hamshaw et al. (2026),
J. Hydrol. Eng. 31(4):04026030.

Used by `benchmark_agreement()` in `functions.R`: our POT peaks are matched to benchmark peaks within
±1 day, for WY ≥ 1986. See `_planning/m2_literature_notes.md` §2.
