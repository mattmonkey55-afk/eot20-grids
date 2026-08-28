# eot20-grids

Redistributed, trimmed copy of the **EOT20** global ocean-tide constituent grids
(Hart-Davis et al. 2021, SEANOE, https://doi.org/10.17882/79489, **CC BY 4.0**),
packaged for [pyTMD](https://github.com/pyTMD/pyTMD) / [eo-tides](https://github.com/GeoscienceAustralia/eo-tides).

Release asset `eot20-ocean-tides-f4.tar.gz` contains the 17 `ocean_tides`
constituents (`<C>_ocean_eot20.nc`) with only `lat`, `lon`, `amplitude`, `phase`
(float32; `real`/`imag` dropped, `load_tides` omitted). Extract into
`<root>/EOT20/ocean_tides/` and point `directory=<root>` at it. Predictions are
identical to the cent vs. the original archive. See `NOTICE-EOT20.txt` for
attribution and the list of changes; `trim_eot20.py` reproduces the trim.
