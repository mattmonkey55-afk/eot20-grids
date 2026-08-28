"""Trim EOT20 ocean-tide constituent grids to the two variables pyTMD actually reads.

WHY
---
`pyTMD/io/FES.py::read_netcdf_file` reads exactly four variables from an EOT20
constituent file:

    lon = fileID.variables['lon'][:].data
    lat = fileID.variables['lat'][:].data
    amp = fileID.variables['amplitude'][:]     # amp_key for type='z'
    ph  = fileID.variables['phase'][:]         # phase_key for type='z'

and then rebuilds the land mask itself:

    mask = (amp.data == amp.fill_value) | (ph.data == ph.fill_value) \
         | ((amp.data == 0) & (ph.data == 0)) | isnan(amp.data) | isnan(ph.data)

`amp.fill_value` is the masked-array fill value netCDF4 derives from the
variable's `_FillValue` attribute (0.0 in the shipped EOT20 files), so
`_FillValue` MUST be preserved byte-for-byte or every land cell stops being
masked and pyTMD interpolates garbage into the coast.

`imag` and `real` are never read for type='z' — they are 2/3 of the payload and
are dropped. Nothing else in the file is consulted (no global attributes, no
scale_factor / add_offset), but global + variable attributes are copied anyway
so the trimmed grids stay self-describing and CF-ish.

USAGE
    python trim_eot20.py --src <full root>/EOT20/ocean_tides --dst <out root>
                         [--dtype f4|f8] [--complevel 0..9] [--no-shuffle]
                         [--chunk-lat N]
"""
from __future__ import annotations

import argparse
import json
import time
from datetime import datetime, timezone
from pathlib import Path

import netCDF4
import numpy as np

CONSTITUENTS = (
    "2N2", "J1", "K1", "K2", "M2", "M4", "MF", "MM",
    "N2", "O1", "P1", "Q1", "S1", "S2", "SA", "SSA", "T2",
)
KEEP = ("lat", "lon", "amplitude", "phase")
SENTINEL_NAME = ".eot20_ready.json"


def trim_one(src: Path, dst: Path, *, dtype: str, complevel: int,
             shuffle: bool, chunk_lat: int | None) -> tuple[int, int, dict]:
    stats: dict = {}
    with netCDF4.Dataset(src, "r") as fin:
        # Raw reads: keep the literal _FillValue cells (0.0) in the array so the
        # mask pyTMD reconstructs is bit-identical to the full-set one.
        fin.set_auto_mask(False)
        fin.set_auto_scale(False)

        with netCDF4.Dataset(dst, "w", format="NETCDF4") as fout:
            for attr in fin.ncattrs():
                fout.setncattr(attr, fin.getncattr(attr))
            fout.setncattr(
                "trimmed_note",
                "amplitude/phase only (imag/real dropped); pyTMD FES reader uses "
                "lon/lat/amplitude/phase for type='z'",
            )
            for name, dim in fin.dimensions.items():
                fout.createDimension(name, len(dim))

            for name in KEEP:
                vin = fin.variables[name]
                is2d = vin.ndim == 2
                # Coordinates stay float64: 34 KB total, and the interpolation
                # grid should not inherit any rounding.
                out_dtype = np.dtype(dtype) if is2d else vin.dtype
                fill = vin.getncattr("_FillValue") if "_FillValue" in vin.ncattrs() else None
                kw = {}
                if is2d and complevel > 0:
                    kw.update(zlib=True, complevel=complevel, shuffle=shuffle)
                if is2d and chunk_lat:
                    kw.update(contiguous=False,
                              chunksizes=(min(chunk_lat, vin.shape[0]), vin.shape[1]))
                vout = fout.createVariable(
                    name, out_dtype, vin.dimensions,
                    fill_value=(None if fill is None else out_dtype.type(fill)),
                    **kw,
                )
                for attr in vin.ncattrs():
                    if attr == "_FillValue":
                        continue  # set at creation; cannot be assigned after
                    vout.setncattr(attr, vin.getncattr(attr))

                data = vin[:]
                if is2d:
                    cast = data.astype(out_dtype)
                    if name in ("amplitude", "phase") and fill is not None:
                        # A tiny non-zero value that underflows to the 0.0 fill
                        # would silently become "land". Count it.
                        newly = int(np.count_nonzero((data != fill) & (cast == out_dtype.type(fill))))
                        stats[f"{name}_newly_masked"] = newly
                    vout[:] = cast
                else:
                    vout[:] = data
    return src.stat().st_size, dst.stat().st_size, stats


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--src", required=True, help="<full root>/EOT20/ocean_tides")
    ap.add_argument("--dst", required=True, help="output model ROOT (EOT20/... created under it)")
    ap.add_argument("--dtype", default="f4", choices=("f4", "f8"))
    ap.add_argument("--complevel", type=int, default=4)
    ap.add_argument("--no-shuffle", action="store_true")
    ap.add_argument("--chunk-lat", type=int, default=361)
    ap.add_argument("--no-sentinel", action="store_true")
    args = ap.parse_args()

    src_dir = Path(args.src)
    model_dir = Path(args.dst) / "EOT20"
    out_dir = model_dir / "ocean_tides"
    out_dir.mkdir(parents=True, exist_ok=True)

    total_in = total_out = 0
    all_stats: dict = {}
    t0 = time.perf_counter()
    for c in CONSTITUENTS:
        name = f"{c}_ocean_eot20.nc"
        t1 = time.perf_counter()
        sin, sout, stats = trim_one(
            src_dir / name, out_dir / name,
            dtype=args.dtype, complevel=args.complevel,
            shuffle=not args.no_shuffle, chunk_lat=args.chunk_lat,
        )
        dt = time.perf_counter() - t1
        total_in += sin
        total_out += sout
        all_stats[name] = stats
        print(f"{name:22s} {sin/1e6:8.2f} MB -> {sout/1e6:7.2f} MB "
              f"({100*sout/sin:5.1f}%)  {dt:5.2f}s  {stats}")
    elapsed = time.perf_counter() - t0

    if not args.no_sentinel:
        (model_dir / SENTINEL_NAME).write_text(json.dumps({
            "schema": 1, "model": "EOT20",
            "source_url": "local-trim:" + str(src_dir),
            "archive_sha256": "", "files": len(CONSTITUENTS), "bytes": total_out,
            "completed_at": datetime.now(timezone.utc).isoformat(),
        }, indent=2), encoding="utf-8")

    print(f"\nTOTAL  in {total_in/1e6:.1f} MB ({total_in/1024**3:.2f} GiB)"
          f"  ->  out {total_out/1e6:.1f} MB ({total_out/1024**3:.3f} GiB)"
          f"   ratio {100*total_out/total_in:.2f}%")
    print(f"TRIM TIME {elapsed:.1f}s  (dtype={args.dtype} complevel={args.complevel} "
          f"shuffle={not args.no_shuffle} chunk_lat={args.chunk_lat})")
    print("newly-masked cells from dtype cast:",
          sum(v.get("amplitude_newly_masked", 0) + v.get("phase_newly_masked", 0)
              for v in all_stats.values()))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
