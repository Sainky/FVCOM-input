#!/usr/bin/env python3
"""Interpolate FES2022 spectral sea level to FVCOM open-boundary nodes.

Requires numpy and netCDF4. Source phase is a Greenwich lag; IDW is applied
to complex harmonics to avoid phase-wrap artefacts. The optional local-clock
shift follows the supplied MATLAB expression 120*24/Period for UTC+8.
"""

import argparse
import base64
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
from netCDF4 import Dataset, chartostring


COMPONENTS = ("M2", "S2", "N2", "K2", "K1", "P1", "O1", "Q1")
PERIOD_SECONDS = np.asarray([44712, 43200, 45570, 43082, 86164, 86637, 92950, 96726], dtype=np.float32)
EQUILIBRIUM_AMPLITUDE_M = np.asarray([.242334, .112743, .046397, .030684,
                                      .141565, .046848, .100661, .019273], dtype=np.float32)
BETA_LOVE = np.asarray([.693, .693, .693, .693, .736, .706, .695, .695], dtype=np.float32)
# FVCOM spectral forcing character matrix, 8 constituents x 26 characters.
EQUILIBRIUM_TYPE_BYTES = base64.b64decode(
    "U0lMAAAAAABTSUwAAAAAAFNSTEwAAAAAU1JMTAAAAABEUlJMAAAAAERSUkwAAAAARERSAAAAAABERFIAAAAAAEVEAAAAAAAARUQAAAAAAABFTgAAAAAAAEVOAAAAAAAASU5OAAAAAABJTk4AAAAAAElJTgAAAAAASUlOAAAAAABNSQAAAAAAAE1JAAAAAAAATUEAAAAAAABNQQAAAAAAAFVBQQAAAAAAVUFBAAAAAABVVUEAAAAAAFVVQQAAAAAASVUAAAAAAABJVQAAAAAAAA==")


class TideError(ValueError):
    pass


def read_obc(path):
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or not lines[0].startswith("OBC Node Number"):
        raise TideError("invalid OBC text header")
    count = int(lines[0].split("=")[-1])
    if count <= 0 or len(lines) != count + 1:
        raise TideError("OBC row count differs from header")
    ids = []
    for index, line in enumerate(lines[1:], 1):
        row = [int(value) for value in line.split()]
        if len(row) != 3 or row[0] != index or row[1] <= 0:
            raise TideError(f"invalid OBC row {index}")
        ids.append(row[1])
    if len(set(ids)) != len(ids):
        raise TideError("OBC node IDs must be unique")
    return np.asarray(ids, dtype=np.int32)


def read_mesh_nodes(path, ids):
    targets = set(int(value) for value in ids)
    nodes = {}
    for line in path.read_text(encoding="utf-8-sig").splitlines():
        parts = line.split()
        if parts and parts[0] == "ND" and int(parts[1]) in targets:
            node_id = int(parts[1])
            if node_id in nodes:
                raise TideError(f"duplicate node {node_id}")
            nodes[node_id] = (float(parts[2]), float(parts[3]))
    if set(nodes) != targets:
        raise TideError(f"mesh lacks {len(targets - set(nodes))} OBC nodes")
    coords = np.asarray([nodes[int(value)] for value in ids], dtype=np.float64)
    if not np.isfinite(coords).all() or not ((coords[:, 1] >= -90) & (coords[:, 1] <= 90)).all():
        raise TideError("boundary coordinates are not finite lon/lat values")
    return coords


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def angular_distance_km(nodes, candidates):
    """Great-circle distance for target and candidate lon/lat arrays."""
    lon1, lat1 = np.deg2rad(nodes[:, 0])[:, None], np.deg2rad(nodes[:, 1])[:, None]
    lon2, lat2 = np.deg2rad(candidates[:, 0])[None, :], np.deg2rad(candidates[:, 1])[None, :]
    dlon = (lon2 - lon1 + np.pi) % (2 * np.pi) - np.pi
    dlat = lat2 - lat1
    a = np.sin(dlat / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2) ** 2
    return 6371.0088 * 2 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))


def idw_complex(nodes, candidates, harmonic, k=4, power=2, max_distance_km=15):
    if k < 1 or power <= 0 or max_distance_km <= 0:
        raise TideError("IDW k, power and maximum distance must be positive")
    if len(candidates) < k:
        raise TideError("fewer valid FES grid cells than requested neighbors")
    distances = angular_distance_km(nodes, candidates)
    order = np.argsort(distances, axis=1, kind="stable")[:, :k]
    nearest = np.take_along_axis(distances, order, axis=1)
    if np.any(nearest[:, -1] > max_distance_km):
        rows = np.flatnonzero(nearest[:, -1] > max_distance_km)
        raise TideError(f"{len(rows)} nodes lack {k} wet neighbors within {max_distance_km:g} km; first OBC row {rows[0]+1}")
    values = harmonic[order]
    result = np.empty(len(nodes), dtype=np.complex128)
    exact = nearest[:, 0] < 1e-9
    result[exact] = values[exact, 0]
    weights = nearest[~exact] ** (-power)
    result[~exact] = np.sum(weights * values[~exact], axis=1) / weights.sum(axis=1)
    if not np.isfinite(result).all():
        raise TideError("interpolation produced nonfinite harmonic values")
    return result, nearest


def read_fes_tile(path, targets, margin_deg):
    with Dataset(path) as ds:
        if ds.file_format not in {"NETCDF4", "NETCDF4_CLASSIC"}:
            raise TideError(f"unexpected FES format in {path.name}")
        lon = np.asarray(ds.variables["lon"][:], dtype=np.float64)
        lat = np.asarray(ds.variables["lat"][:], dtype=np.float64)
        if len(lon) < 2 or len(lat) < 2 or np.any(np.diff(lon) <= 0) or np.any(np.diff(lat) <= 0):
            raise TideError(f"nonmonotonic FES grid in {path.name}")
        if ds.variables["amplitude"].units != "cm" or ds.variables["phase"].units != "degrees":
            raise TideError(f"unexpected units in {path.name}")
        wrapped_lon = np.mod(targets[:, 0], 360)
        xidx = np.flatnonzero((lon >= wrapped_lon.min() - margin_deg) &
                              (lon <= wrapped_lon.max() + margin_deg))
        yidx = np.flatnonzero((lat >= targets[:, 1].min() - margin_deg) &
                              (lat <= targets[:, 1].max() + margin_deg))
        if not len(xidx) or not len(yidx):
            raise TideError(f"boundary lies outside FES grid in {path.name}")
        x0, x1 = int(xidx[0]), int(xidx[-1]) + 1
        y0, y1 = int(yidx[0]), int(yidx[-1]) + 1
        amp = ds.variables["amplitude"][y0:y1, x0:x1]
        phase = ds.variables["phase"][y0:y1, x0:x1]
        valid = (~np.ma.getmaskarray(amp)) & (~np.ma.getmaskarray(phase))
        valid &= np.isfinite(np.asarray(amp)) & np.isfinite(np.asarray(phase))
        valid &= np.asarray(amp) >= 0
        if not valid.any():
            raise TideError(f"no valid FES sea cells near boundary in {path.name}")
        grid_lon, grid_lat = np.meshgrid(lon[x0:x1], lat[y0:y1])
        candidate_xy = np.column_stack((grid_lon[valid], grid_lat[valid]))
        amplitude_m = np.asarray(amp[valid], dtype=np.float64) / 100.0
        lag_rad = np.deg2rad(np.asarray(phase[valid], dtype=np.float64))
        harmonics = amplitude_m * np.exp(-1j * lag_rad)
        version = getattr(ds, "product_version", None)
        title = getattr(ds, "title", None)
    return candidate_xy, harmonics, {"tile_shape": [y1-y0, x1-x0],
                                     "valid_cells": int(valid.sum()),
                                     "product_version": version, "title": title}


def reference_metadata(path):
    with Dataset(path) as ds:
        if ds.file_format != "NETCDF3_CLASSIC":
            raise TideError("reference must use NetCDF3 Classic")
        if len(ds.dimensions["tidal_components"]) != len(COMPONENTS):
            raise TideError("reference file has a different constituent count")
        names = tuple(value.strip() for value in ds.getncattr("components").split(","))
        if names != COMPONENTS:
            raise TideError(f"reference constituent order differs: {names}")
        period = np.asarray(ds.variables["tide_period"][:], dtype=np.float32)
        eq_amp = np.asarray(ds.variables["equilibrium_tide_Eamp"][:], dtype=np.float32)
        beta = np.asarray(ds.variables["equilibrium_beta_love"][:], dtype=np.float32)
        origin_var = ds.variables["time_origin"]
        if (origin_var.dimensions != ("DateStrLen",) or origin_var.dtype != np.dtype("S1")
                or getattr(origin_var, "time_zone", None) != "UTC"):
            raise TideError("reference time_origin must be a DateStrLen character array with time_zone=UTC")
        origin_value = chartostring(origin_var[:]).item()
        origin = origin_value.decode("ascii") if isinstance(origin_value, bytes) else str(origin_value)
    if len(origin) != 26 or not np.isfinite(period).all() or np.any(period <= 0):
        raise TideError("invalid reference periods or time_origin")
    return period, eq_amp, beta, origin


def write_nc(path, reference_path, ids, amplitudes, phases):
    """Clone the working reference schema and metadata, replacing only case arrays."""
    replacements = {
        "obc_nodes": np.asarray(ids, dtype=np.int32),
        "tide_Eref": np.zeros(len(ids), dtype=np.float32),
        "tide_Eamp": np.asarray(amplitudes, dtype=np.float32),
        "tide_Ephase": np.asarray(phases, dtype=np.float32),
    }
    with Dataset(reference_path) as reference, Dataset(path, "w", format=reference.file_format) as output:
        for name, dimension in reference.dimensions.items():
            output.createDimension(name, len(ids) if name == "nobc" else len(dimension))
        output.setncatts({name: reference.getncattr(name) for name in reference.ncattrs()})
        for name, original in reference.variables.items():
            fill_value = original.getncattr("_FillValue") if "_FillValue" in original.ncattrs() else None
            variable = output.createVariable(name, original.datatype, original.dimensions,
                                             fill_value=fill_value)
            variable.setncatts({key: original.getncattr(key) for key in original.ncattrs()
                                if key != "_FillValue"})
            variable[:] = replacements[name] if name in replacements else original[:]


def write_nc_portable(path, ids, amplitudes, phases, origin):
    """Write the FVCOM 4 spectral layout from built-in constants."""
    if len(EQUILIBRIUM_TYPE_BYTES) != len(COMPONENTS) * 26:
        raise TideError("invalid built-in equilibrium type matrix")
    with Dataset(path, "w", format="NETCDF3_CLASSIC") as output:
        output.createDimension("nobc", len(ids))
        output.createDimension("tidal_components", len(COMPONENTS))
        output.createDimension("DateStrLen", 26)
        output.type = "FVCOM SPECTRAL ELEVATION FORCING FILE"
        output.title = "FES spectral elevation open boundary"
        output.components = ",".join(COMPONENTS)
        output.history = "FILE CREATED: " + datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        specs = (
            ("obc_nodes", "i4", ("nobc",), {"long_name": "Open Boundary Node Number", "grid": "obc_grid"}, ids),
            ("tide_period", "f4", ("tidal_components",), {"long_name": "tide angular period", "units": "seconds"}, PERIOD_SECONDS),
            ("tide_Eref", "f4", ("nobc",), {"long_name": "tidal elevation reference level", "units": "meters"}, np.zeros(len(ids), dtype=np.float32)),
            ("tide_Ephase", "f4", ("tidal_components", "nobc"), {"long_name": "tidal elevation phase angle", "units": "degrees, time of maximum elevation with respect to chosen time origin"}, phases),
            ("tide_Eamp", "f4", ("tidal_components", "nobc"), {"long_name": "tidal elevation amplitude", "units": "meters"}, amplitudes),
            ("equilibrium_tide_Eamp", "f4", ("tidal_components",), {"long_name": "equilibrium tidal elevation amplitude", "units": "meters"}, EQUILIBRIUM_AMPLITUDE_M),
            ("equilibrium_beta_love", "f4", ("tidal_components",), {"formula": "beta=1+klove-hlove"}, BETA_LOVE),
            ("equilibrium_tide_type", "S1", ("tidal_components", "DateStrLen"), {"long_name": "formula", "units": "beta=1+klove-hlove"}, np.frombuffer(EQUILIBRIUM_TYPE_BYTES, dtype="S1").reshape(len(COMPONENTS), 26)),
            ("time_origin", "S1", ("DateStrLen",), {"time_zone": "UTC"}, np.asarray(list(origin), dtype="S1")),
        )
        for name, dtype, dimensions, attributes, values in specs:
            variable = output.createVariable(name, dtype, dimensions)
            variable.setncatts(attributes)
            variable[:] = values


def check_nc_portable(path, ids, amplitudes, phases, origin):
    with Dataset(path) as output:
        if output.file_format != "NETCDF3_CLASSIC":
            raise TideError("portable spectral file is not NetCDF3 Classic")
        if list(output.dimensions) != ["nobc", "tidal_components", "DateStrLen"]:
            raise TideError("portable spectral dimensions differ")
        if list(output.variables) != ["obc_nodes", "tide_period", "tide_Eref", "tide_Ephase", "tide_Eamp",
                                      "equilibrium_tide_Eamp", "equilibrium_beta_love", "equilibrium_tide_type", "time_origin"]:
            raise TideError("portable spectral variables differ")
        if not np.array_equal(output.variables["obc_nodes"][:], ids):
            raise TideError("portable spectral node order differs")
        if not np.allclose(output.variables["tide_Eamp"][:], amplitudes, atol=1e-7, rtol=2e-7):
            raise TideError("portable spectral amplitude readback differs")
        if not np.allclose(output.variables["tide_Ephase"][:], phases, atol=2e-5, rtol=2e-7):
            raise TideError("portable spectral phase readback differs")
        if output.variables["time_origin"].time_zone != "UTC":
            raise TideError("portable spectral time_zone must be UTC")
        if "".join(value.decode("ascii") for value in output.variables["time_origin"][:]) != origin:
            raise TideError("portable spectral time_origin readback differs")


def check_nc(path, reference_path, ids, amplitudes, phases):
    """Compare all reference metadata and every unchanged variable after disk write."""
    with Dataset(reference_path) as reference, Dataset(path) as output:
        if output.file_format != reference.file_format:
            raise TideError("NetCDF format differs from reference")
        if list(output.dimensions) != list(reference.dimensions):
            raise TideError("dimension names or order differ from reference")
        for name, dimension in reference.dimensions.items():
            expected = len(ids) if name == "nobc" else len(dimension)
            if len(output.dimensions[name]) != expected:
                raise TideError(f"dimension {name} differs from reference")
        if list(output.variables) != list(reference.variables):
            raise TideError("variable names or order differ from reference")
        if output.ncattrs() != reference.ncattrs():
            raise TideError("global attributes differ from reference")
        for key in reference.ncattrs():
            if output.getncattr(key) != reference.getncattr(key):
                raise TideError(f"global attribute {key} differs from reference")
        for name, original in reference.variables.items():
            result = output.variables[name]
            if result.dimensions != original.dimensions or result.dtype != original.dtype:
                raise TideError(f"variable {name} type or dimensions differ from reference")
            if result.ncattrs() != original.ncattrs():
                raise TideError(f"variable {name} attributes differ from reference")
            for key in original.ncattrs():
                if result.getncattr(key) != original.getncattr(key):
                    raise TideError(f"variable {name} attribute {key} differs from reference")
            if name not in {"obc_nodes", "tide_Eref", "tide_Eamp", "tide_Ephase"}:
                if not np.array_equal(result[:], original[:]):
                    raise TideError(f"variable {name} values differ from reference")
        if not np.array_equal(output.variables["obc_nodes"][:], ids):
            raise TideError("written OBC nodes differ from text file")
        if not np.array_equal(output.variables["tide_Eref"][:], np.zeros(len(ids), dtype=np.float32)):
            raise TideError("written tide_Eref is not zero")
        if not np.allclose(output.variables["tide_Eamp"][:], amplitudes, rtol=2e-7, atol=1e-7):
            raise TideError("written amplitudes differ from interpolation")
        if not np.allclose(output.variables["tide_Ephase"][:], phases, rtol=2e-7, atol=2e-5):
            raise TideError("written phases differ from interpolation")


def run(args):
    if args.neighbors < 1 or args.idw_power <= 0 or args.max_distance_km <= 0 or args.margin_deg <= 0:
        raise TideError("invalid IDW settings")
    if not math.isfinite(args.timezone_offset_hours) or abs(args.timezone_offset_hours) > 14:
        raise TideError("timezone offset must be between -14 and 14 hours")
    if args.output.exists() and not args.force:
        raise TideError(f"output exists: {args.output}; use --force to replace it")
    report_path = args.report or args.output.with_suffix(".json")
    if report_path.resolve() == args.output.resolve():
        raise TideError("report cannot overwrite NetCDF")
    if report_path.exists() and not args.force:
        raise TideError(f"report exists: {report_path}; use --force to replace it")
    ids = read_obc(args.obc)
    target = read_mesh_nodes(args.mesh, ids)
    if args.reference is None:
        if args.time_origin is None or len(args.time_origin) != 26 or not args.time_origin.endswith(".000000"):
            raise TideError("--time-origin must be a 26-character UTC timestamp when --reference is omitted")
        try:
            datetime.strptime(args.time_origin, "%Y-%m-%dT%H:%M:%S.%f")
        except ValueError as exc:
            raise TideError("invalid --time-origin") from exc
        period, origin = PERIOD_SECONDS, args.time_origin
    else:
        period, _, _, origin = reference_metadata(args.reference)
    amplitudes = np.empty((len(COMPONENTS), len(ids)), dtype=np.float64)
    phases = np.empty_like(amplitudes)
    diagnostics, sources = {}, {}
    for index, constituent in enumerate(COMPONENTS):
        path = args.fes_dir / f"{constituent.lower()}_fes2022.nc"
        if not path.is_file():
            raise TideError(f"missing FES file: {path}")
        candidate, harmonic, info = read_fes_tile(path, target, args.margin_deg)
        interpolated, distances = idw_complex(
            target, candidate, harmonic, args.neighbors, args.idw_power, args.max_distance_km
        )
        amp = np.abs(interpolated)
        lag = np.mod(-np.rad2deg(np.angle(interpolated)), 360)
        shift = args.timezone_offset_hours * 3600 * 360 / float(period[index])
        amplitudes[index] = amp
        phases[index] = np.mod(lag + shift, 360)
        diagnostics[constituent] = {
            **info, "nearest_wet_km_max": float(distances[:, 0].max()),
            "kth_wet_km_max": float(distances[:, -1].max()),
            "amplitude_m_range": [float(amp.min()), float(amp.max())],
            "phase_deg_range": [float(phases[index].min()), float(phases[index].max())],
            "timezone_phase_shift_deg": float(shift % 360),
        }
        sources[constituent] = {"path": str(path.resolve()), "sha256": sha256(path)}
    if not np.isfinite(amplitudes).all() or not np.isfinite(phases).all():
        raise TideError("nonfinite output data")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name(args.output.name + ".part")
    if temporary.exists():
        raise TideError(f"temporary file exists: {temporary}")
    try:
        if args.reference is None:
            write_nc_portable(temporary, ids, amplitudes, phases, origin)
            check_nc_portable(temporary, ids, amplitudes, phases, origin)
        else:
            write_nc(temporary, args.reference, ids, amplitudes, phases)
            check_nc(temporary, args.reference, ids, amplitudes, phases)
        os.replace(temporary, args.output)
    finally:
        if temporary.exists():
            temporary.unlink()
    report = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "output": str(args.output.resolve()), "output_sha256": sha256(args.output),
        "mesh": str(args.mesh.resolve()), "mesh_sha256": sha256(args.mesh),
        "obc": str(args.obc.resolve()), "obc_sha256": sha256(args.obc),
        "spectral_schema": "built_in_fvcom4" if args.reference is None else "reference_file",
        "source_files": sources, "components": COMPONENTS, "nobc": len(ids),
        "interpolation": {"method": "inverse_distance_complex_harmonics", "neighbors": args.neighbors,
                          "power": args.idw_power, "max_distance_km": args.max_distance_km,
                          "tile_margin_deg": args.margin_deg},
        "phase": {"source": "FES Greenwich phase lag", "timezone_offset_hours": args.timezone_offset_hours,
                  "formula": "phase_out=(phase_fes+timezone_hours*3600*360/tide_period_seconds)%360",
                  "time_origin": origin,
                  "netcdf_time_zone_attribute": "UTC"},
        "diagnostics": diagnostics,
        "netcdf_schema_readback_passed": True,
        "netcdf_readback_passed": True, "fvcom_model_read_verified": False,
        "limitations": ["The spectral phase/time convention still needs validation against the target FVCOM run.",
                        "No FES native-vs-extrapolated mask was available in this source directory.",
                        "FVCOM 4.0 phase/time convention and tidal prediction remain to be validated in a model run."],
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with report_path.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", type=Path, required=True)
    parser.add_argument("--obc", type=Path, required=True)
    parser.add_argument("--fes-dir", type=Path, required=True)
    parser.add_argument("--reference", type=Path, help="legacy compatibility path; not needed for portable mode")
    parser.add_argument("--time-origin", help="UTC timestamp, e.g. 2001-01-01T00:00:00.000000")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--neighbors", type=int, default=4)
    parser.add_argument("--idw-power", type=float, default=2.0)
    parser.add_argument("--max-distance-km", type=float, default=15.0)
    parser.add_argument("--margin-deg", type=float, default=0.3)
    parser.add_argument("--timezone-offset-hours", type=float, default=0.0)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)
    try:
        report = run(args)
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        print(f"FES conversion failed: {exc}", file=sys.stderr)
        return 1
    print(f"Wrote {report['output']}: {report['nobc']} nodes, {len(COMPONENTS)} constituents")
    print("NetCDF readback passed; FVCOM model read remains unverified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
