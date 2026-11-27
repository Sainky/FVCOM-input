#!/usr/bin/env python3
"""Convert an SMS 2dm triangular mesh to FVCOM grid text inputs.

The supported layout uses separate grid, depth, Coriolis and boundary files. It deliberately
requires ordered, one-based node and element IDs; other meshes need an explicit
renumbering and a matching mapping for every forcing file.
"""

import argparse
from collections import Counter
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys

from inspect_2dm import inspect_mesh


class ConversionError(ValueError):
    pass


def read_2dm(path):
    nodes, elements, strings = [], [], []
    pending = []
    for line_number, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        fields = line.split()
        if not fields:
            continue
        try:
            if fields[0] == "ND":
                if len(fields) != 5:
                    raise ConversionError("ND needs id, x, y and depth")
                node_id = int(fields[1])
                xyz = tuple(float(s.replace("D", "E").replace("d", "e")) for s in fields[2:])
                if node_id != len(nodes) + 1 or not all(math.isfinite(v) for v in xyz):
                    raise ConversionError("ND IDs must appear as 1..N in order, with finite values")
                nodes.append(xyz)
            elif fields[0] == "E3T":
                if len(fields) != 6:
                    raise ConversionError("E3T needs id, three node IDs and material")
                element_id, a, b, c, material = map(int, fields[1:])
                if element_id != len(elements) + 1:
                    raise ConversionError("E3T IDs must appear as 1..M in order")
                elements.append((a, b, c, material))
            elif fields[0] == "NS":
                for raw_id in map(int, fields[1:]):
                    if raw_id == 0:
                        raise ConversionError("NS cannot contain node zero")
                    pending.append(abs(raw_id))
                    if raw_id < 0:
                        strings.append(pending)
                        pending = []
        except (ValueError, ConversionError) as exc:
            raise ConversionError(f"line {line_number}: {exc}") from exc
    if pending:
        raise ConversionError("unterminated NS node string")
    if not nodes or not elements:
        raise ConversionError("mesh needs ND nodes and E3T triangles")
    for index, (a, b, c, _) in enumerate(elements, 1):
        if min(a, b, c) < 1 or max(a, b, c) > len(nodes):
            raise ConversionError(f"element {index} references an unknown node")
    return nodes, elements, strings


def select_boundary(strings, selected, elements, node_count):
    if not selected:
        raise ConversionError("select at least one open-boundary NS string")
    if len(set(selected)) != len(selected):
        raise ConversionError("open-boundary NS indices must be unique")
    edge_counts = Counter()
    for a, b, c, _ in elements:
        for left, right in ((a, b), (b, c), (c, a)):
            edge_counts[tuple(sorted((left, right)))] += 1
    obc_nodes = []
    for index in selected:
        if index < 1 or index > len(strings):
            raise ConversionError(f"NS string {index} does not exist")
        ids = strings[index - 1]
        if len(ids) < 2 or len(set(ids)) != len(ids):
            raise ConversionError(f"NS string {index} is too short or repeats nodes")
        if any(node < 1 or node > node_count for node in ids):
            raise ConversionError(f"NS string {index} references an unknown node")
        for left, right in zip(ids, ids[1:]):
            if edge_counts[tuple(sorted((left, right)))] != 1:
                raise ConversionError(f"NS string {index} segment {left}-{right} is not an outer boundary edge")
        obc_nodes.extend(ids)
    if len(set(obc_nodes)) != len(obc_nodes):
        raise ConversionError("selected strings share nodes; resolve corner ownership explicitly")
    return obc_nodes


def make_outputs(nodes, elements, obc_nodes, args):
    case = args.case
    n_nodes, n_elements = len(nodes), len(elements)
    files = {}
    files[f"{case}_dep.dat"] = "Node Number=" + f"{n_nodes:8d}\n" + "".join(
        f"  {x:20.6f}  {y:20.6f}  {z:20.6f}\n" for x, y, z in nodes
    )
    files[f"{case}_grd.dat"] = (
        f"Node Number ={n_nodes:8d}\nCell Number ={n_elements:8d}\n"
        + "".join(f"{i:10d}  {a:10d}  {b:10d}  {c:10d}\n"
                  for i, (a, b, c, _) in enumerate(elements, 1))
        + "".join(f"{i:10d}  {x:20.6f}  {y:20.6f}\n"
                  for i, (x, y, _) in enumerate(nodes, 1))
    )
    files[f"{case}_cor.dat"] = "Node Number =" + f"{n_nodes:8d}\n" + "".join(
        f"  {x:20.6f}  {y:20.6f}  {y:20.6f}\n" for x, y, _ in nodes
    )
    files[f"{case}_obc.dat"] = "OBC Node Number =" + f"{len(obc_nodes):8d}\n" + "".join(
        f"{index:4d}  {node:4d}  {args.obc_type:4d}\n"
        for index, node in enumerate(obc_nodes, 1)
    )
    if args.sponge_radius_m is not None:
        files[f"{case}_spg.dat"] = (
            f"Sponge Node Number ={len(obc_nodes):8d}\n"
            + "".join(f"  {node:6d}  {args.sponge_radius_m:6d}  {args.sponge_coefficient:10.5f}\n"
                      for node in obc_nodes)
        )
    if args.write_aux:
        files[f"{case}_lat_lon.dat"] = "".join(
            f"  {nodes[node-1][1]:20.6f}  {nodes[node-1][0]:20.6f}\n" for node in obc_nodes
        )
        files[f"{case}_field_cells.dat"] = f"Cell_field Number={n_elements:8d}\n" + "".join(
            f"{i:10d}  {sum(nodes[node-1][0] for node in (a,b,c))/3:20.6f}"
            f"  {sum(nodes[node-1][1] for node in (a,b,c))/3:20.6f}"
            f"  {sum(nodes[node-1][2] for node in (a,b,c))/3:20.6f}{i:10d}\n"
            for i, (a, b, c, _) in enumerate(elements, 1)
        )
        files[f"{case}_field_nodes.dat"] = f"Node_field Number={n_nodes:8d}\n" + "".join(
            f"{i:10d}  {x:20.6f}  {y:20.6f}  {z:20.6f}{i:10d}\n"
            for i, (x, y, z) in enumerate(nodes, 1)
        )
    return files


def verify_outputs(files, nodes, elements, obc_nodes, args):
    """Parse text output independently of fixed-width formatting."""
    case = args.case
    n, m = len(nodes), len(elements)
    for suffix, count in (("dep", n), ("cor", n), ("grd", n), ("obc", len(obc_nodes))):
        lines = files[f"{case}_{suffix}.dat"].splitlines()
        if int(lines[0].split("=")[-1]) != count:
            raise ConversionError(f"{suffix}: wrong header count")
        if suffix == "grd":
            if int(lines[1].split("=")[-1]) != m or len(lines) != 2 + m + n:
                raise ConversionError("grd: wrong cell count or row count")
            for i, row in enumerate(lines[2:2+m], 1):
                if [int(v) for v in row.split()] != [i, *elements[i-1][:3]]:
                    raise ConversionError(f"grd: wrong element {i}")
            for i, row in enumerate(lines[2+m:], 1):
                got = row.split()
                if len(got) != 3 or int(got[0]) != i or [float(v) for v in got[1:]] != [round(v, 6) for v in nodes[i-1][:2]]:
                    raise ConversionError(f"grd: wrong node {i}")
        else:
            if len(lines) != 1 + count:
                raise ConversionError(f"{suffix}: wrong row count")
            for i, row in enumerate(lines[1:], 1):
                got = row.split()
                if suffix == "obc":
                    if [int(v) for v in got] != [i, obc_nodes[i-1], args.obc_type]:
                        raise ConversionError(f"obc: wrong node {i}")
                else:
                    target = nodes[i-1] if suffix == "dep" else (*nodes[i-1][:2], nodes[i-1][1])
                    if len(got) != 3 or [float(v) for v in got] != [round(v, 6) for v in target]:
                        raise ConversionError(f"{suffix}: wrong row {i}")
    if args.sponge_radius_m is not None:
        lines = files[f"{case}_spg.dat"].splitlines()
        if int(lines[0].split("=")[-1]) != len(obc_nodes) or len(lines) != len(obc_nodes) + 1:
            raise ConversionError("spg: wrong row count")
        for node, row in zip(obc_nodes, lines[1:]):
            parts = row.split()
            if int(parts[0]) != node or int(parts[1]) != args.sponge_radius_m or float(parts[2]) != round(args.sponge_coefficient, 5):
                raise ConversionError(f"spg: wrong row for node {node}")


def convert(args):
    source = args.mesh.resolve()
    if not source.is_file():
        raise ConversionError(f"mesh does not exist: {source}")
    report = inspect_mesh(source)
    if not report["limited_checks_passed"]:
        raise ConversionError("mesh preflight contains errors; run inspect_2dm.py for details")
    if args.coordinates != "lonlat":
        raise ConversionError("this writer requires --coordinates lonlat so cor column 3 can use latitude")
    if args.obc_type < 0:
        raise ConversionError("OBC type must be nonnegative")
    if args.sponge_radius_m is None and args.sponge_coefficient is not None:
        raise ConversionError("sponge coefficient requires a radius")
    if args.sponge_radius_m is not None:
        if args.sponge_radius_m <= 0 or args.sponge_coefficient is None or not 0 < args.sponge_coefficient < 1:
            raise ConversionError("sponge radius must be positive and coefficient between 0 and 1")
    nodes, elements, strings = read_2dm(source)
    if any(z <= 0 for _, _, z in nodes):
        raise ConversionError("all node depths must be positive for this conversion; resolve land/dry nodes separately")
    if any(not (-180 <= x <= 360 and -90 <= y <= 90) for x, y, _ in nodes):
        raise ConversionError("node coordinates are outside plausible lon/lat bounds")
    obc_nodes = select_boundary(strings, args.open_string, elements, len(nodes))
    files = make_outputs(nodes, elements, obc_nodes, args)
    verify_outputs(files, nodes, elements, obc_nodes, args)
    output = args.output_dir.resolve()
    manifest_name = f"{args.case}_conversion.json"
    targets = [output / name for name in [*files, manifest_name]]
    if any(path == source for path in targets):
        raise ConversionError("output cannot replace the source mesh")
    existing = [path for path in targets if path.exists()]
    if existing and not args.force:
        raise ConversionError("output exists; use --force after reviewing: " + ", ".join(str(p) for p in existing))
    file_bytes = {name: content.encode("utf-8") for name, content in files.items()}
    manifest = {
        "schema_version": "0.1", "generated_at_utc": datetime.now(timezone.utc).isoformat(),
        "source": str(source), "source_sha256": report["sha256"],
        "format_contract": "separate FVCOM grd, dep, cor and obc text files",
        "case": args.case, "coordinates_assumed": args.coordinates,
        "depth_interpretation": "2dm_z_as_positive_down_depth; datum_unverified",
        "open_string_indices": args.open_string, "open_boundary_node_count": len(obc_nodes),
        "open_boundary_type": args.obc_type,
        "sponge_radius_m": args.sponge_radius_m, "sponge_coefficient": args.sponge_coefficient,
        "node_count": len(nodes), "element_count": len(elements),
        "depth_range_m": [min(z for _, _, z in nodes), max(z for _, _, z in nodes)],
        "files": {name: {"sha256": hashlib.sha256(data).hexdigest(), "bytes": len(data)}
                  for name, data in file_bytes.items()},
        "static_text_readback_passed": True, "fvcom_model_read_verified": False,
        "notes": ["Open boundary NS strings were selected explicitly; verify their physical classification.",
                  "The 2dm third coordinate is interpreted as positive-down depth; verify its source and datum.",
                  "Confirm OBC type and sponge settings against the target FVCOM run configuration."],
    }
    output.mkdir(parents=True, exist_ok=True)
    # All payloads are checked before writing; verify the actual bytes on disk too.
    for name, data in file_bytes.items():
        (output / name).write_bytes(data)
    actual = {name: (output / name).read_bytes() for name in file_bytes}
    for name, data in file_bytes.items():
        if actual[name] != data:
            raise ConversionError(f"written file differs from expected content: {name}")
    verify_outputs({name: data.decode("utf-8") for name, data in actual.items()},
                   nodes, elements, obc_nodes, args)
    with (output / manifest_name).open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(json.dumps(manifest, ensure_ascii=False, indent=2) + "\n")
    return manifest


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--case", required=True, help="output filename prefix")
    parser.add_argument("--coordinates", choices=["lonlat"], required=True)
    parser.add_argument("--open-string", type=int, action="append", required=True,
                        help="1-based NS string index; repeat for multiple disjoint strings")
    parser.add_argument("--obc-type", type=int, default=1)
    parser.add_argument("--sponge-radius-m", type=int)
    parser.add_argument("--sponge-coefficient", type=float)
    parser.add_argument("--write-aux", action="store_true",
                        help="also write lat_lon and field_cells/field_nodes text files")
    parser.add_argument("--force", action="store_true", help="replace existing outputs")
    args = parser.parse_args(argv)
    if not args.case or any(c not in "abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-" for c in args.case):
        parser.error("--case must contain only ASCII letters, digits, underscore or hyphen")
    try:
        manifest = convert(args)
    except (OSError, ValueError, UnicodeError) as exc:
        print(f"Conversion failed: {exc}", file=sys.stderr)
        return 1
    print(f"Converted {manifest['node_count']} nodes, {manifest['element_count']} triangles, "
          f"{manifest['open_boundary_node_count']} OBC nodes into {args.output_dir.resolve()}")
    print("Static readback passed; FVCOM model read remains unverified.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
