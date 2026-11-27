#!/usr/bin/env python3
"""Build an FVCOM dep.dat from ETOPO2022 ocean cells using spatial IDW.

Requires numpy and netCDF4. The mesh coordinates must be geographic lon/lat.
Input coverage and source metadata are checked before any output is written.
"""

import argparse
from datetime import datetime, timezone
import hashlib
import json
import math
import os
from pathlib import Path
import sys

import numpy as np
from netCDF4 import Dataset

from convert_2dm import read_2dm


class DepthError(ValueError):
    pass


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(4 * 1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def source_inventory(paths, targets, radius_km):
    """Validate each source grid, select local tiles, and check point footprint coverage."""
    if not paths:
        raise DepthError("no external bathymetry files supplied")
    raw_bounds = []
    tiles = []
    max_lat = float(np.max(np.abs(targets[:, 1])))
    lat_margin = radius_km / 111.2 + 0.025
    lon_margin = radius_km / (111.2 * math.cos(math.radians(max_lat))) + 0.025
    for path in paths:
        with Dataset(path) as ds:
            if not {"lon", "lat", "z"}.issubset(ds.variables):
                raise DepthError(f"{path}: expected lon, lat and z variables")
            lon = np.asarray(ds.variables["lon"][:], dtype=np.float64)
            lat = np.asarray(ds.variables["lat"][:], dtype=np.float64)
            zvar = ds.variables["z"]
            if zvar.dimensions != ("lat", "lon") or zvar.units != "meters" or zvar.positive != "up":
                raise DepthError(f"{path}: z must be (lat,lon), meters, positive up")
            if ds.variables["lon"].units != "degrees_east" or ds.variables["lat"].units != "degrees_north":
                raise DepthError(f"{path}: expected geographic longitude and latitude")
            if len(lon) < 2 or len(lat) < 2 or not np.all(np.diff(lon) > 0) or not np.all(np.diff(lat) > 0):
                raise DepthError(f"{path}: lon/lat must be increasing regular coordinates")
            dx = float(np.median(np.diff(lon)))
            dy = float(np.median(np.diff(lat)))
            if not np.allclose(np.diff(lon), dx, atol=1e-8) or not np.allclose(np.diff(lat), dy, atol=1e-8):
                raise DepthError(f"{path}: lon/lat spacing must be regular")
            datum = getattr(zvar, "vert_crs_name", None)
            if not datum:
                raise DepthError(f"{path}: vertical datum is missing")
            footprint = [float(lon[0]-dx/2), float(lon[-1]+dx/2),
                         float(lat[0]-dy/2), float(lat[-1]+dy/2)]
            raw_bounds.append((path, footprint, dx, dy, datum))
            ix = np.flatnonzero((lon >= targets[:, 0].min()-lon_margin) &
                                   (lon <= targets[:, 0].max()+lon_margin))
            iy = np.flatnonzero((lat >= targets[:, 1].min()-lat_margin) &
                                   (lat <= targets[:, 1].max()+lat_margin))
            if len(ix) and len(iy):
                x0, x1, y0, y1 = int(ix[0]), int(ix[-1])+1, int(iy[0]), int(iy[-1])+1
                values = zvar[y0:y1, x0:x1]
                tiles.append((path, lon[x0:x1], lat[y0:y1], values, footprint, dx, dy, datum))
    covered = np.zeros(len(targets), dtype=bool)
    for _, footprint, _, _, _ in raw_bounds:
        west, east, south, north = footprint
        covered |= ((targets[:, 0] >= west) & (targets[:, 0] <= east) &
                    (targets[:, 1] >= south) & (targets[:, 1] <= north))
    if not np.all(covered):
        missing = np.flatnonzero(~covered)
        raise DepthError(f"source tile footprints do not cover {len(missing)} mesh nodes; first ID {missing[0]+1}")
    if not tiles:
        raise DepthError("source files cover no mesh region")
    datums = {item[7] for item in tiles}
    if len(datums) != 1:
        raise DepthError(f"mixed source vertical datums: {sorted(datums)}")
    tiles.sort(key=lambda item: item[1][0])
    reference_lat = tiles[0][2]
    step = tiles[0][5]
    for tile in tiles:
        if not np.array_equal(tile[2], reference_lat) or not math.isclose(tile[5], step, abs_tol=1e-8):
            raise DepthError("ETOPO tiles have incompatible latitude or longitude spacing")
    for left, right in zip(tiles, tiles[1:]):
        seam = float(right[1][0]-left[1][-1])
        if seam <= 0 or not math.isclose(seam, step, abs_tol=1e-7):
            raise DepthError(f"ETOPO tiles overlap or have a gap at longitude {left[1][-1]}")
    x = np.concatenate([tile[1] for tile in tiles])
    y = reference_lat
    z = np.ma.concatenate([tile[3] for tile in tiles], axis=1)
    valid = (~np.ma.getmaskarray(z)) & np.isfinite(np.asarray(z)) & (np.asarray(z) < 0)
    if not np.any(valid):
        raise DepthError("no valid ocean cells in source tiles")
    descriptors = []
    for path, _, _, _, footprint, dx, dy, datum in tiles:
        descriptors.append({"path": str(path.resolve()), "sha256": sha256(path),
                            "footprint_lonlat": footprint, "grid_spacing_deg": [dx, dy],
                            "vertical_datum": datum})
    return x, y, np.asarray(z, dtype=np.float64), valid, descriptors


def great_circle_km(x, y, lon, lat):
    a = np.deg2rad(y)
    b = np.deg2rad(lat)
    da = b-a
    db = (np.deg2rad(lon-x)+np.pi) % (2*np.pi)-np.pi
    h = np.sin(da/2)**2 + np.cos(a)*np.cos(b)*np.sin(db/2)**2
    return 6371.0088 * 2*np.arcsin(np.sqrt(np.clip(h, 0, 1)))


def interpolate_depth(targets, lon, lat, z, valid, neighbors, power, max_distance_km):
    if neighbors < 1 or power <= 0 or max_distance_km <= 0:
        raise DepthError("neighbors, power and max distance must be positive")
    depth = np.empty(len(targets), dtype=np.float64)
    nearest = np.empty(len(targets), dtype=np.float64)
    kth = np.empty(len(targets), dtype=np.float64)
    land_center = np.zeros(len(targets), dtype=bool)
    failed = []
    # The grid is regular, so a bounded local window is sufficient for each node.
    for index, (x, y) in enumerate(targets):
        xi = min(max(int(np.searchsorted(lon, x)), 1), len(lon)-1)
        yi = min(max(int(np.searchsorted(lat, y)), 1), len(lat)-1)
        cx = xi if abs(lon[xi]-x) < abs(lon[xi-1]-x) else xi-1
        cy = yi if abs(lat[yi]-y) < abs(lat[yi-1]-y) else yi-1
        land_center[index] = not valid[cy, cx]
        lat_radius = max_distance_km / 111.2 + 0.02
        lon_radius = max_distance_km / (111.2*math.cos(math.radians(y))) + 0.02
        x0 = max(0, int(np.searchsorted(lon, x-lon_radius)))
        x1 = min(len(lon), int(np.searchsorted(lon, x+lon_radius))+1)
        y0 = max(0, int(np.searchsorted(lat, y-lat_radius)))
        y1 = min(len(lat), int(np.searchsorted(lat, y+lat_radius))+1)
        row, col = np.nonzero(valid[y0:y1, x0:x1])
        if len(row) < neighbors:
            failed.append(index+1)
            continue
        distances = great_circle_km(x, y, lon[x0+col], lat[y0+row])
        closest = np.argsort(distances, kind="stable")[:neighbors]
        selected = distances[closest]
        if selected[-1] > max_distance_km:
            failed.append(index+1)
            continue
        values = -z[y0+row[closest], x0+col[closest]]
        depth[index] = values[0] if selected[0] < 1e-9 else np.dot(
            selected**(-power), values)/np.sum(selected**(-power))
        nearest[index], kth[index] = selected[0], selected[-1]
    if failed:
        raise DepthError(f"{len(failed)} mesh nodes lack {neighbors} ocean cells within {max_distance_km:g} km; first IDs {failed[:12]}")
    if not np.all(np.isfinite(depth)) or np.any(depth <= 0):
        raise DepthError("interpolation produced invalid or nonpositive depths")
    return depth, nearest, kth, land_center


def render_dep(nodes, depth):
    if len(nodes) != len(depth):
        raise DepthError("node and depth counts differ")
    return "Node Number=" + f"{len(nodes):8d}\n" + "".join(
        f"  {x:20.6f}  {y:20.6f}  {value:20.6f}\n"
        for (x, y, _), value in zip(nodes, depth)
    )


def verify_dep(path, nodes, depth):
    with path.open(encoding="utf-8") as stream:
        if int(next(stream).split("=")[-1]) != len(nodes):
            raise DepthError("DEP header node count differs")
        for index, ((x, y, _), value) in enumerate(zip(nodes, depth), 1):
            row = next(stream).split()
            if len(row) != 3 or [float(v) for v in row] != [round(x, 6), round(y, 6), round(value, 6)]:
                raise DepthError(f"DEP row {index} differs")
        if next(stream, None) is not None:
            raise DepthError("DEP contains extra rows")


def run(args):
    if args.coordinates != "lonlat":
        raise DepthError("ETOPO adapter requires geographic mesh coordinates")
    if args.minimum_depth_m is not None and args.minimum_depth_m <= 0:
        raise DepthError("minimum depth must be positive")
    if args.output.exists() and not args.force:
        raise DepthError(f"output exists: {args.output}; use --force to replace it")
    report_path = args.report or args.output.with_suffix(".json")
    if report_path.resolve() == args.output.resolve():
        raise DepthError("report cannot overwrite DEP")
    if report_path.exists() and not args.force:
        raise DepthError(f"report exists: {report_path}; use --force to replace it")
    nodes, _, _ = read_2dm(args.mesh)
    targets = np.asarray([(x, y) for x, y, _ in nodes], dtype=np.float64)
    lon, lat, z, valid, sources = source_inventory(args.source, targets, args.max_distance_km)
    raw_depth, nearest, kth, land_center = interpolate_depth(
        targets, lon, lat, z, valid, args.neighbors, args.idw_power, args.max_distance_km)
    depth = np.maximum(raw_depth, args.minimum_depth_m) if args.minimum_depth_m is not None else raw_depth
    clipped = int(np.count_nonzero(depth != raw_depth))
    payload = render_dep(nodes, depth)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    temporary = args.output.with_name(args.output.name + ".part")
    if temporary.exists():
        raise DepthError(f"temporary file exists: {temporary}")
    try:
        with temporary.open("w", encoding="utf-8", newline="\n") as stream:
            stream.write(payload)
        verify_dep(temporary, nodes, depth)
        os.replace(temporary, args.output)
    finally:
        if temporary.exists():
            temporary.unlink()
    report = {
        "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "mesh": str(args.mesh.resolve()), "mesh_sha256": sha256(args.mesh),
        "source_product": "ETOPO2022 surface", "sources": sources,
        "output": str(args.output.resolve()), "output_sha256": sha256(args.output),
        "node_count": len(nodes), "coverage": {"mesh_nodes_inside_source_footprints": len(nodes),
                                            "mesh_nodes_outside_source_footprints": 0,
                                            "valid_ocean_cells_in_local_mosaic": int(valid.sum()),
                                            "nearest_source_cell_land_or_missing_nodes": int(land_center.sum()),
                                            "nearest_source_cell_land_or_missing_ids_first": (np.flatnonzero(land_center)[:25]+1).tolist()},
        "interpolation": {"method": "spatial_inverse_distance_ocean_only", "neighbors": args.neighbors,
                          "power": args.idw_power, "max_distance_km": args.max_distance_km,
                          "nearest_ocean_distance_km_max": float(nearest.max()),
                          "kth_ocean_distance_km_max": float(kth.max())},
        "depth_m": {"source_convention": "EGM2008 elevation positive up",
                    "output_convention": "water depth positive down",
                    "minimum_depth_floor_m": args.minimum_depth_m,
                    "floor_adjusted_node_count": clipped,
                    "interpolated_raw_min_m": float(raw_depth.min()),
                    "interpolated_raw_median_m": float(np.median(raw_depth)),
                    "interpolated_raw_max_m": float(raw_depth.max()),
                    "output_min_m": float(depth.min()),
                    "output_median_m": float(np.median(depth)),
                    "output_max_m": float(depth.max())},
        "static_dep_readback_passed": True,
        "fvcom_model_read_verified": False,
        "notes": ["ETOPO source horizontal CRS is EPSG:4326; mesh lon/lat meaning is assumed from previous case.",
                  "IDW excludes source cells with z >= 0; a mesh node over coarse-grid land may use nearby sea cells.",
                  "No bathymetry smoothing or hydrodynamic stability check was applied."],
    }
    report_path.parent.mkdir(parents=True, exist_ok=True)
    with report_path.open("w", encoding="utf-8", newline="\n") as stream:
        json.dump(report, stream, ensure_ascii=False, indent=2)
        stream.write("\n")
    return report


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mesh", required=True, type=Path)
    parser.add_argument("--source", required=True, type=Path, action="append",
                        help="external ETOPO NetCDF tile; repeat for all tiles")
    parser.add_argument("--coordinates", choices=["lonlat"], required=True)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--report", type=Path)
    parser.add_argument("--neighbors", type=int, default=4)
    parser.add_argument("--idw-power", type=float, default=2.0)
    parser.add_argument("--max-distance-km", type=float, default=10.0)
    parser.add_argument("--minimum-depth-m", type=float,
                        help="explicit positive lower bound; omit to retain raw IDW depths")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args(argv)
    try:
        report = run(args)
    except (OSError, ValueError, KeyError, RuntimeError) as exc:
        print(f"ETOPO DEP generation failed: {exc}", file=sys.stderr)
        return 1
    print(f"Wrote {report['output']} for {report['node_count']} nodes; "
          f"minimum-depth floor adjusted {report['depth_m']['floor_adjusted_node_count']} nodes")
    print("Source coverage and DEP readback passed; FVCOM model read remains unverified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
