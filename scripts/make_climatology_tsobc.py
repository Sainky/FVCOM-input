#!/usr/bin/env python3
"""Make FVCOM open-boundary T/S from 12 monthly CMEMS climatology fields."""

import argparse
from datetime import datetime, timezone
import json
import math
import os
from pathlib import Path
import re
import sys

import numpy as np
from netCDF4 import Dataset, num2date

from convert_2dm import read_2dm
from make_etopo_dep import great_circle_km, sha256


class TsObcError(ValueError):
    pass


MJD_EPOCH = datetime(1858, 11, 17)


def read_obc(path, node_count):
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or "=" not in lines[0]:
        raise TsObcError("invalid OBC header")
    count = int(lines[0].split("=")[-1])
    ids = []
    for sequence, line in enumerate(lines[1:], 1):
        fields = line.split()
        if len(fields) != 3 or int(fields[0]) != sequence:
            raise TsObcError(f"OBC row {sequence} has an invalid layout or sequence")
        node_id = int(fields[1])
        if not 1 <= node_id <= node_count:
            raise TsObcError(f"OBC node {node_id} is outside the mesh")
        ids.append(node_id)
    if len(ids) != count or len(set(ids)) != count:
        raise TsObcError("OBC count differs or nodes repeat")
    return np.asarray(ids, dtype=np.int32)


def read_dep(path, nodes):
    lines = path.read_text(encoding="utf-8").splitlines()
    if not lines or int(lines[0].split("=")[-1]) != len(nodes) or len(lines) != len(nodes) + 1:
        raise TsObcError("DEP node count differs from mesh")
    data = np.asarray([[float(value) for value in line.split()] for line in lines[1:]])
    if data.shape != (len(nodes), 3):
        raise TsObcError("DEP requires x, y and depth in mesh node order")
    mesh_xy = np.asarray([node[:2] for node in nodes])
    if np.max(np.abs(data[:, :2] - mesh_xy)) > 1e-5:
        raise TsObcError("DEP coordinates or node order differ from mesh")
    if not np.all(np.isfinite(data)) or np.any(data[:, 2] <= 0):
        raise TsObcError("DEP has nonfinite or nonpositive depth")
    return data[:, 2]


def read_sigma(path):
    """Parse the active FVCOM geometric or uniform sigma settings."""
    settings = {}
    for raw in path.read_text(encoding="utf-8").splitlines():
        line = raw.strip()
        if not line or line.startswith("!") or "=" not in line:
            continue
        key, value = (part.strip() for part in line.split("=", 1))
        settings[key.upper()] = value
    count = int(settings.get("NUMBER OF SIGMA LEVELS", "0"))
    if count < 2:
        raise TsObcError("sigma file must declare at least two levels")
    kind = settings.get("SIGMA COORDINATE TYPE", "").upper()
    fraction = np.linspace(0.0, 1.0, count)
    if kind == "GEOMETRIC":
        power = float(settings.get("SIGMA POWER", "nan"))
        if not math.isfinite(power) or power <= 0:
            raise TsObcError("geometric sigma power must be positive")
        level = np.where(fraction <= .5, -.5 * (2 * fraction) ** power,
                         -1 + .5 * (2 * (1 - fraction)) ** power)
    elif kind == "UNIFORM":
        level = -fraction
        power = None
    else:
        raise TsObcError(f"unsupported sigma type: {kind}")
    layer = (level[:-1] + level[1:]) / 2
    if not np.all(np.diff(level) < 0) or not math.isclose(level[0], 0) or not math.isclose(level[-1], -1):
        raise TsObcError("computed sigma levels are invalid")
    return layer, level, kind, power


def month_sequence(start, end):
    def parse(value):
        if re.fullmatch(r"\d{4}-(0[1-9]|1[0-2])", value) is None:
            raise TsObcError("months must use YYYY-MM")
        return int(value[:4]), int(value[5:])
    sy, sm = parse(start)
    ey, em = parse(end)
    if (ey, em) < (sy, sm):
        raise TsObcError("end month precedes start month")
    return [(year, month) for year in range(sy, ey + 1) for month in range(1, 13)
            if (year, month) >= (sy, sm) and (year, month) <= (ey, em)]


def read_source(path, targets, radius_km, max_target_depth):
    """Check the full footprint, then load only the local water column."""
    with Dataset(path) as ds:
        required = {"time", "depth", "longitude", "latitude", "thetao", "so"}
        if not required.issubset(ds.variables):
            raise TsObcError(f"source is missing {sorted(required - set(ds.variables))}")
        lon_var, lat_var = ds.variables["longitude"], ds.variables["latitude"]
        if lon_var.units != "degrees_east" or lat_var.units != "degrees_north":
            raise TsObcError("source horizontal coordinates must be geographic")
        lon = np.asarray(lon_var[:], dtype=float)
        lat = np.asarray(lat_var[:], dtype=float)
        depth_var = ds.variables["depth"]
        depth = np.asarray(depth_var[:], dtype=float)
        if depth_var.units != "m" or depth_var.positive != "down" or not np.all(np.diff(depth) > 0):
            raise TsObcError("source depth must be increasing, positive down, in metres")
        if not np.all(np.diff(lon) > 0) or not np.all(np.diff(lat) > 0):
            raise TsObcError("source longitude and latitude must increase")
        if np.any(targets[:, 0] < lon[0]) or np.any(targets[:, 0] > lon[-1]) or np.any(targets[:, 1] < lat[0]) or np.any(targets[:, 1] > lat[-1]):
            raise TsObcError("source footprint does not cover all OBC nodes")
        for name in ("thetao", "so"):
            if ds.variables[name].dimensions != ("time", "depth", "latitude", "longitude"):
                raise TsObcError(f"{name} has unexpected dimensions")
        if ds.variables["thetao"].units != "degrees_C" or ds.variables["so"].units != "1e-3":
            raise TsObcError("unexpected source temperature or salinity units")
        tvar = ds.variables["time"]
        dates = num2date(tvar[:], tvar.units, getattr(tvar, "calendar", "standard"))
        months = [date.month for date in dates]
        if len(months) != 12 or sorted(months) != list(range(1, 13)):
            raise TsObcError("source must contain exactly one field per calendar month")
        if radius_km is None:
            ix, iy = np.arange(len(lon)), np.arange(len(lat))
        else:
            lat_radius = radius_km / 111.2 + .12
            lon_radius = radius_km / (111.2 * math.cos(math.radians(float(np.max(np.abs(targets[:, 1])))))) + .12
            ix = np.flatnonzero((lon >= targets[:, 0].min() - lon_radius) & (lon <= targets[:, 0].max() + lon_radius))
            iy = np.flatnonzero((lat >= targets[:, 1].min() - lat_radius) & (lat <= targets[:, 1].max() + lat_radius))
        if len(ix) < 2 or len(iy) < 2:
            raise TsObcError("too few source grid cells near OBC")
        kmax = int(np.argmin(np.abs(depth - max_target_depth)))
        xs, ys = slice(int(ix[0]), int(ix[-1]) + 1), slice(int(iy[0]), int(iy[-1]) + 1)
        temp = np.ma.filled(ds.variables["thetao"][:, :kmax + 1, ys, xs], np.nan).astype(float)
        salt = np.ma.filled(ds.variables["so"][:, :kmax + 1, ys, xs], np.nan).astype(float)
        metadata = {"source_month_dates": [str(date)[:10] for date in dates],
                    "source_product_id": getattr(ds, "subset:productId", None),
                    "source_dataset_id": getattr(ds, "subset:datasetId", None),
                    "longitude_range": [float(lon[0]), float(lon[-1])],
                    "latitude_range": [float(lat[0]), float(lat[-1])],
                    "depth_range_m": [float(depth[0]), float(depth[-1])],
                    "thetao_units": ds.variables["thetao"].units,
                    "so_units": ds.variables["so"].units}
    month_index = {month: index for index, month in enumerate(months)}
    return lon[xs], lat[ys], depth[:kmax + 1], temp, salt, month_index, metadata


def interpolate_monthly(targets, h, sigma_layer, lon, lat, source_depth, temp, salt,
                        month_index, neighbors, power, radius_km, distant_policy, node_ids):
    if neighbors < 1 or power <= 0 or radius_km <= 0:
        raise TsObcError("neighbors, power and distance must be positive")
    n_nodes, n_layers = len(targets), len(sigma_layer)
    out_temp = np.empty((12, n_layers, n_nodes), dtype=np.float32)
    out_salt = np.empty_like(out_temp)
    xgrid, ygrid = np.meshgrid(lon, lat)
    repeated = []
    far_used = []
    used_fourth = []
    depth_mismatch = []
    for j, (x, y) in enumerate(targets):
        distances = great_circle_km(x, y, xgrid, ygrid).ravel()
        order = np.argsort(distances, kind="stable")
        for layer, fraction in enumerate(sigma_layer):
            target_depth = -float(fraction) * float(h[j])
            source_layer = int(np.argmin(np.abs(source_depth - target_depth)))
            for month in range(1, 13):
                source_month = month_index[month]
                t = temp[source_month, source_layer].ravel()
                s = salt[source_month, source_layer].ravel()
                valid = np.isfinite(t) & np.isfinite(s) & (s >= 0)
                candidates = order[valid[order]][:neighbors]
                # Check the farthest selected cell using the unsorted spatial distances.
                too_far = len(candidates) < neighbors or float(distances[candidates[-1]]) > radius_km
                if too_far and distant_policy == "repeat-previous-layer":
                    if layer == 0:
                        raise TsObcError(f"node {node_ids[j]} month {month}: surface layer has no {neighbors} valid cells within {radius_km:g} km")
                    out_temp[month - 1, layer, j] = out_temp[month - 1, layer - 1, j]
                    out_salt[month - 1, layer, j] = out_salt[month - 1, layer - 1, j]
                    repeated.append({"node": int(node_ids[j]), "layer": layer + 1, "month": month,
                                     "target_depth_m": target_depth,
                                     "nearest_source_depth_m": float(source_depth[source_layer]),
                                     "fourth_distance_km": float(distances[candidates[-1]]) if len(candidates) == neighbors else None})
                    continue
                if len(candidates) < neighbors or (too_far and distant_policy == "error"):
                    raise TsObcError(f"node {node_ids[j]} layer {layer + 1} month {month}: insufficient nearby ocean data")
                ds = distances[candidates]
                if too_far:
                    far_used.append({"node": int(node_ids[j]), "layer": layer + 1,
                                     "month": month, "fourth_distance_km": float(ds[-1])})
                if ds[0] < 1e-9:
                    tv, sv = t[candidates[0]], s[candidates[0]]
                else:
                    weights = ds ** (-power)
                    weights /= weights.sum()
                    tv, sv = np.dot(weights, t[candidates]), np.dot(weights, s[candidates])
                out_temp[month - 1, layer, j] = tv
                out_salt[month - 1, layer, j] = sv
                used_fourth.append(float(ds[-1]))
                depth_mismatch.append(abs(float(source_depth[source_layer]) - target_depth))
    if not np.all(np.isfinite(out_temp)) or not np.all(np.isfinite(out_salt)):
        raise TsObcError("interpolation produced missing values")
    diagnostics = {"repeated_previous_layer_count": len(repeated),
                   "repeated_previous_layer": repeated,
                   "distant_cells_used_count": len(far_used), "distant_cells_used": far_used,
                   "maximum_fourth_cell_distance_used_km": max(used_fourth),
                   "maximum_source_target_depth_difference_m": max(depth_mismatch),
                   "temperature_range_degC": [float(out_temp.min()), float(out_temp.max())],
                   "salinity_range_psu": [float(out_salt.min()), float(out_salt.max())]}
    return out_temp, out_salt, diagnostics


def write_netcdf(path, node_ids, h, sigma_layer, sigma_level, months, temp, salt, source_name):
    n = len(node_ids)
    with Dataset(path, "w", format="NETCDF4") as ds:
        ds.createDimension("nobc", n)
        ds.createDimension("siglay", len(sigma_layer))
        ds.createDimension("siglev", len(sigma_level))
        ds.createDimension("DateStrLen", 26)
        ds.createDimension("time", None)
        ds.type = "FVCOM TIME SERIES OBC TS FILE"
        ds.title = "Monthly climatology open-boundary temperature and salinity"
        ds.Source = source_name
        ids = ds.createVariable("obc_nodes", "i4", ("nobc",))
        ids.long_name, ids.grid = "Open Boundary Node Number", "obc_grid"
        ids[:] = node_ids
        water_depth = ds.createVariable("obc_h", "f4", ("nobc",))
        water_depth.long_name, water_depth.grid = "open boundary depth", "obc_grid"
        water_depth[:] = h
        layers = ds.createVariable("obc_siglay", "f4", ("siglay", "nobc"))
        layers.long_name, layers.grid = "ocean_sigma/general_coordinate", "obc_grid"
        layers[:] = np.broadcast_to(sigma_layer[:, None], (len(sigma_layer), n))
        levels = ds.createVariable("obc_siglev", "f4", ("siglev", "nobc"))
        levels.long_name, levels.grid = "ocean_sigma/general_coordinate", "obc_grid"
        levels[:] = np.broadcast_to(sigma_level[:, None], (len(sigma_level), n))
        dates = [datetime(year, month, 15) for year, month in months]
        time = ds.createVariable("time", "f4", ("time",))
        time.long_name = "time"
        time.units = "days since 1858-11-17 00:00:00"
        time.format = "modified julian day (MJD)"
        time.time_zone = "UTC"
        time[:] = [(day - MJD_EPOCH).days for day in dates]
        times = ds.createVariable("Times", "S1", ("time", "DateStrLen"))
        times.time_zone = "UTC"
        times[:, :] = np.asarray([list(day.strftime("%Y-%m-%dT%H:%M:%S.000000")) for day in dates], dtype="S1")
        tvar = ds.createVariable("obc_temp", "f4", ("time", "siglay", "nobc"))
        tvar.long_name, tvar.units, tvar.grid = "sea_water_temperature", "degrees_C", "obc_grid"
        svar = ds.createVariable("obc_salinity", "f4", ("time", "siglay", "nobc"))
        svar.long_name, svar.units, svar.grid = "sea_water_salinity", "PSU", "obc_grid"
        for index, (_, month) in enumerate(months):
            tvar[index] = temp[month - 1]
            svar[index] = salt[month - 1]


def verify_netcdf(path, node_ids, h, sigma_layer, months, temp, salt):
    with Dataset(path) as ds:
        expected_layout = {
            "obc_nodes": (("nobc",), "int32"),
            "obc_h": (("nobc",), "float32"),
            "obc_siglay": (("siglay", "nobc"), "float32"),
            "obc_siglev": (("siglev", "nobc"), "float32"),
            "time": (("time",), "float32"),
            "Times": (("time", "DateStrLen"), "|S1"),
            "obc_temp": (("time", "siglay", "nobc"), "float32"),
            "obc_salinity": (("time", "siglay", "nobc"), "float32"),
        }
        if ds.data_model != "NETCDF4" or set(ds.variables) != set(expected_layout):
            raise TsObcError("NetCDF model or variables differ on readback")
        for name, (dimensions, dtype) in expected_layout.items():
            variable = ds.variables[name]
            if variable.dimensions != dimensions or str(variable.dtype) != dtype:
                raise TsObcError(f"NetCDF variable {name} layout differs")
        if (len(ds.dimensions["time"]) != len(months) or
                len(ds.dimensions["siglay"]) != len(sigma_layer) or
                len(ds.dimensions["nobc"]) != len(node_ids) or
                len(ds.dimensions["DateStrLen"]) != 26 or
                ds.variables["obc_temp"].shape != (len(months), len(sigma_layer), len(node_ids))):
            raise TsObcError("NetCDF dimensions differ on readback")
        if not np.array_equal(ds.variables["obc_nodes"][:], node_ids):
            raise TsObcError("NetCDF boundary nodes differ on readback")
        if not np.allclose(ds.variables["obc_h"][:], h, atol=1e-5):
            raise TsObcError("NetCDF boundary depths differ on readback")
        if not np.allclose(ds.variables["obc_siglay"][:], sigma_layer[:, None], atol=1e-7):
            raise TsObcError("NetCDF sigma layers differ on readback")
        expected_temp = np.asarray([temp[month - 1] for _, month in months])
        expected_salt = np.asarray([salt[month - 1] for _, month in months])
        if not np.allclose(ds.variables["obc_temp"][:], expected_temp, atol=1e-6) or not np.allclose(ds.variables["obc_salinity"][:], expected_salt, atol=1e-6):
            raise TsObcError("NetCDF monthly fields differ on readback")
        if not np.allclose(ds.variables["obc_temp"][-1], temp[months[-1][1] - 1], atol=1e-6):
            raise TsObcError("NetCDF final month differs on readback")
        dates = [datetime(year, month, 15) for year, month in months]
        expected_days = [(day - MJD_EPOCH).days for day in dates]
        expected_times = [day.strftime("%Y-%m-%dT%H:%M:%S.000000") for day in dates]
        days = ds.variables["time"][:]
        strings = [b"".join(row).decode("ascii") for row in ds.variables["Times"][:]]
        if not np.array_equal(days, expected_days) or strings != expected_times:
            raise TsObcError("NetCDF MJD or Times axis differs on readback")


def run(args):
    if args.output.exists() and not args.force:
        raise TsObcError(f"output exists: {args.output}; add --force to replace")
    if args.report.exists() and not args.force:
        raise TsObcError(f"report exists: {args.report}; add --force to replace")
    if args.output.resolve() == args.report.resolve():
        raise TsObcError("output and report must differ")
    months = month_sequence(args.start_month, args.end_month)
    nodes, _, _ = read_2dm(args.mesh)
    node_ids = read_obc(args.obc, len(nodes))
    depths = read_dep(args.dep, nodes)
    h = depths[node_ids - 1]
    targets = np.asarray([nodes[node_id - 1][:2] for node_id in node_ids], dtype=float)
    sigma_layer, sigma_level, sigma_kind, sigma_power = read_sigma(args.sigma)
    max_target_depth = float(np.max(-sigma_layer[-1] * h))
    lon, lat, source_depth, source_temp, source_salt, month_index, metadata = read_source(
        args.source, targets, None if args.distant_policy == "use" else args.max_distance_km,
        max_target_depth)
    temp, salt, diagnostics = interpolate_monthly(
        targets, h, sigma_layer, lon, lat, source_depth, source_temp, source_salt,
        month_index, args.neighbors, args.idw_power, args.max_distance_km,
        args.distant_policy, node_ids)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name(args.output.name + ".part")
    if temporary.exists():
        raise TsObcError(f"temporary file exists: {temporary}")
    try:
        write_netcdf(temporary, node_ids, h, sigma_layer, sigma_level, months, temp, salt,
                     "CMEMS GLOBAL_MULTIYEAR_PHY_001_030 monthly climatology")
        verify_netcdf(temporary, node_ids, h, sigma_layer, months, temp, salt)
        os.replace(temporary, args.output)
    finally:
        if temporary.exists():
            temporary.unlink()
    report = {"generated_at_utc": datetime.now(timezone.utc).isoformat(),
              "source": str(args.source.resolve()), "source_sha256": sha256(args.source),
              "source_metadata": metadata,
              "mesh": str(args.mesh.resolve()), "mesh_sha256": sha256(args.mesh),
              "obc": str(args.obc.resolve()), "obc_sha256": sha256(args.obc),
              "dep": str(args.dep.resolve()), "dep_sha256": sha256(args.dep),
              "sigma": str(args.sigma.resolve()), "sigma_sha256": sha256(args.sigma),
              "sigma_type": sigma_kind, "sigma_power": sigma_power,
              "sigma_layers": sigma_layer.tolist(), "sigma_levels": sigma_level.tolist(),
              "node_count": len(node_ids), "node_ids": node_ids.tolist(),
              "time": {"start_month": args.start_month, "end_month": args.end_month,
                       "record_count": len(months), "representative_day": 15,
                       "repeated_monthly_cycle": True, "timezone": "UTC"},
              "interpolation": {"vertical_method": "nearest_source_depth_level",
                                "horizontal_method": "inverse_distance_ocean_cells_with_joint_TS_mask",
                                "neighbors": args.neighbors, "power": args.idw_power,
                                "max_distance_km": args.max_distance_km,
                                "distant_policy": args.distant_policy},
              "diagnostics": diagnostics,
              "output": str(args.output.resolve()), "output_sha256": sha256(args.output),
              "static_readback_passed": True, "fvcom_model_read_verified": False,
              "notes": ["CMEMS source time labels are one climatological January-December cycle; they are repeated for the requested years.",
                        "No arbitrary salinity clipping or scaling is applied.",
                        "The first and last records are monthly midpoints; a model starting before the first midpoint needs an earlier guard record or adjusted run dates."]}
    args.report.parent.mkdir(parents=True, exist_ok=True)
    args.report.write_text(json.dumps(report, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("mesh", "obc", "dep", "sigma", "source", "output", "report"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--start-month", required=True)
    parser.add_argument("--end-month", required=True)
    parser.add_argument("--neighbors", type=int, default=4)
    parser.add_argument("--idw-power", type=float, default=2.0)
    parser.add_argument("--max-distance-km", type=float, default=30.0)
    parser.add_argument("--distant-policy", choices=("repeat-previous-layer", "use", "error"),
                        required=True)
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)
    try:
        report = run(args)
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        print(f"TS OBC generation failed: {exc}", file=sys.stderr)
        return 1
    print(f"Wrote {report['output']}: {report['time']['record_count']} months, "
          f"{report['node_count']} nodes, {len(report['sigma_layers'])} sigma layers")
    print(f"Repeated previous layer for {report['diagnostics']['repeated_previous_layer_count']} "
          "node-month-layer values; FVCOM model read remains unverified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
