#!/usr/bin/env python3
"""Inspect common SMS E3T/ND/NS records without modifying the source mesh.

This is a preflight inventory, not a full mesh validator or FVCOM converter.
NS negative IDs terminate a string; their absolute values remain node IDs.
"""

import argparse
from collections import Counter, defaultdict
from datetime import datetime, timezone
import hashlib
import json
import math
from pathlib import Path
import sys


def inspect_mesh(path):
    path = Path(path).resolve()
    raw = path.read_bytes()
    nodes, triangles, strings = {}, {}, []
    records, issues = Counter(), {}
    pending = []

    def issue(code, severity, example):
        entry = issues.setdefault(code, {"severity": severity, "count": 0, "examples": []})
        entry["count"] += 1
        if len(entry["examples"]) < 12:
            entry["examples"].append(example)

    for number, line in enumerate(raw.decode("utf-8-sig").splitlines(), 1):
        fields = line.split()
        if not fields or fields[0].startswith(("#", "!")):
            continue
        record = fields[0]
        records[record] += 1
        try:
            if record == "ND":
                if len(fields) != 5:
                    raise ValueError("ND requires id, x, y, z")
                ident = int(fields[1])
                xyz = tuple(float(v.replace("D", "E").replace("d", "e")) for v in fields[2:])
                if ident <= 0 or not all(math.isfinite(v) for v in xyz):
                    raise ValueError("ND requires a positive ID and finite coordinates")
                if ident in nodes:
                    issue("duplicate_node_id", "error", ident)
                else:
                    nodes[ident] = xyz
            elif record == "E3T":
                if len(fields) != 6:
                    raise ValueError("E3T requires id, three nodes, material")
                ident, a, b, c, material = map(int, fields[1:])
                if min(ident, a, b, c) <= 0:
                    raise ValueError("E3T requires positive element and node IDs")
                if ident in triangles:
                    issue("duplicate_element_id", "error", ident)
                else:
                    triangles[ident] = ((a, b, c), material)
            elif record == "NS":
                if len(fields) < 2:
                    raise ValueError("NS requires node IDs")
                for value in map(int, fields[1:]):
                    if value == 0:
                        raise ValueError("NS node ID cannot be zero")
                    pending.append(abs(value))
                    if value < 0:
                        strings.append(pending)
                        pending = []
            elif record.startswith("E") and len(record) > 1 and record[1].isdigit():
                issue("unsupported_element_record", "error", {"line": number, "record": record})
        except ValueError as exc:
            raise ValueError(f"line {number}: {exc}") from exc

    if pending:
        issue("unterminated_node_string", "error", pending[:12])
    if not nodes or not triangles:
        raise ValueError("the file must contain ND nodes and E3T triangles")

    edges, used, seen_triangles, orientation = defaultdict(list), set(), {}, Counter()
    parent = {ident: ident for ident in triangles}

    def root(ident):
        while parent[ident] != ident:
            parent[ident] = parent[parent[ident]]
            ident = parent[ident]
        return ident

    for ident, (conn, _) in triangles.items():
        missing = sorted(set(conn) - nodes.keys())
        if missing:
            issue("missing_triangle_nodes", "error", {"element": ident, "nodes": missing})
            continue
        used.update(conn)
        key = tuple(sorted(conn))
        if key in seen_triangles:
            issue("duplicate_triangle", "error", [seen_triangles[key], ident])
        seen_triangles[key] = ident
        a, b, c = (nodes[n] for n in conn)
        abx, aby = b[0] - a[0], b[1] - a[1]
        acx, acy = c[0] - a[0], c[1] - a[1]
        area2 = abx * acy - aby * acx
        scale2 = max(abx * abx + aby * aby, acx * acx + acy * acy)
        if not math.isfinite(area2) or not math.isfinite(scale2):
            issue("geometry_numeric_overflow", "error", ident)
        elif len(set(conn)) < 3 or abs(area2) <= 1e-12 * scale2:
            issue("degenerate_triangle", "error", ident)
            orientation["degenerate"] += 1
        else:
            orientation["ccw" if area2 > 0 else "cw"] += 1
        for a_id, b_id in zip(conn, conn[1:] + conn[:1]):
            edges[tuple(sorted((a_id, b_id)))].append(ident)

    for edge, adjacent in edges.items():
        if len(adjacent) > 2:
            issue("nonmanifold_edge", "error", list(edge))
        for other in adjacent[1:]:
            parent[root(other)] = root(adjacent[0])

    if orientation["cw"]:
        issue("clockwise_triangles_native_xy", "warning", orientation["cw"])
    components = len({root(ident) for ident in triangles})
    if components > 1:
        issue("multiple_edge_connected_components", "warning", components)
    unused = sorted(nodes.keys() - used)
    if unused:
        issue("unused_nodes", "warning", {"count": len(unused), "ids": unused[:12]})
    xy_to_id = {}
    for ident, xyz in nodes.items():
        xy = xyz[:2]
        if xy in xy_to_id:
            issue("duplicate_xy", "warning", [xy_to_id[xy], ident])
        else:
            xy_to_id[xy] = ident

    string_reports = []
    for index, ids in enumerate(strings, 1):
        missing = sorted(set(ids) - nodes.keys())
        if missing:
            issue("missing_node_string_nodes", "error", {"string": index, "ids": missing[:12]})
        not_edges, interior = [], []
        for a_id, b_id in zip(ids, ids[1:]):
            adjacent = edges.get(tuple(sorted((a_id, b_id))), [])
            if not adjacent:
                not_edges.append([a_id, b_id])
            elif len(adjacent) != 1:
                interior.append([a_id, b_id])
        if not_edges:
            issue("node_string_segments_not_mesh_edges", "warning", {"string": index, "count": len(not_edges)})
        if interior:
            issue("node_string_segments_not_boundary_edges", "warning", {"string": index, "count": len(interior)})
        if len(ids) < 2:
            issue("short_node_string", "warning", index)
        string_reports.append({
            "index": index, "node_count": len(ids), "node_ids": ids,
            "classification": "unassigned", "closed": len(ids) > 1 and ids[0] == ids[-1],
            "missing_node_count": len(missing), "non_edge_segments": len(not_edges),
            "non_boundary_edge_segments": len(interior),
        })

    xs, ys, zs = zip(*nodes.values())
    all_zero = all(z == 0 for z in zs)
    if all_zero:
        issue("all_z_zero_bathymetry_missing_or_unconfirmed", "warning", len(nodes))
    unknown = {name: count for name, count in records.items()
               if name not in {"ND", "E3T", "NS", "MESH2D", "MESHNAME"}}
    if unknown:
        issue("uninterpreted_records", "warning", unknown)
    return {
        "report_schema_version": "0.1",
        "source": str(path), "sha256": hashlib.sha256(raw).hexdigest(),
        "inspected_at_utc": datetime.now(timezone.utc).isoformat(),
        "node_count": len(nodes), "triangle_count": len(triangles),
        "node_string_count": len(strings), "records": dict(sorted(records.items())),
        "bounds_native": {"x": [min(xs), max(xs)], "y": [min(ys), max(ys)], "z": [min(zs), max(zs)]},
        "coordinate_hint": "could_be_lonlat_not_a_crs_confirmation" if (
            min(xs) >= -180 and max(xs) <= 360 and min(ys) >= -90 and max(ys) <= 90
        ) else "coordinates_require_crs_metadata",
        "z_counts": {"negative": sum(z < 0 for z in zs), "zero": sum(z == 0 for z in zs), "positive": sum(z > 0 for z in zs)},
        "node_ids_contiguous_from_one": sorted(nodes) == list(range(1, len(nodes) + 1)),
        "element_ids_contiguous_from_one": sorted(triangles) == list(range(1, len(triangles) + 1)),
        "material_counts": dict(Counter(str(item[1]) for item in triangles.values())),
        "orientation_native_xy": dict(orientation),
        "boundary_edge_count": sum(len(adjacent) == 1 for adjacent in edges.values()),
        "edge_connected_components": components,
        "node_strings": string_reports,
        "issues": [{"code": code, **entry} for code, entry in sorted(issues.items())],
        "limited_checks_passed": not any(entry["severity"] == "error" for entry in issues.values()),
        "ready_for_fvcom": False,
        "limitations": [
            "No CRS, vertical datum, depth sign or physical boundary classification is confirmed.",
            "Native XY geometry only; no projection, dateline handling, overlaps or mesh quality/CFL checks.",
            "No FVCOM inputs are generated; target FVCOM 4.0 compatibility is unverified.",
        ],
    }


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("mesh", type=Path)
    parser.add_argument("--output", type=Path, help="write JSON report; otherwise print it")
    parser.add_argument("--force", action="store_true", help="replace an existing report")
    args = parser.parse_args(argv)
    try:
        if args.output:
            if args.output.resolve() == args.mesh.resolve() or (
                args.output.exists() and args.output.samefile(args.mesh)
            ):
                raise ValueError("report output cannot replace the source mesh")
            if args.output.exists() and not args.force:
                raise FileExistsError("report exists; use --force to replace it")
        report = inspect_mesh(args.mesh)
        payload = json.dumps(report, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
        if args.output:
            args.output.parent.mkdir(parents=True, exist_ok=True)
            with args.output.open("w" if args.force else "x", encoding="utf-8", newline="\n") as stream:
                stream.write(payload)
            print(f"Report: {args.output.resolve()}")
            print(f"Nodes: {report['node_count']}; triangles: {report['triangle_count']}; node strings: {report['node_string_count']}")
            print(f"Limited checks passed: {report['limited_checks_passed']}; ready for FVCOM: False")
        else:
            print(payload, end="")
        return 0 if report["limited_checks_passed"] else 1
    except (OSError, ValueError, UnicodeError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
