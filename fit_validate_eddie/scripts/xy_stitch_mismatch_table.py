#!/usr/bin/env python3

"""Summarize regional radial/vertical mismatches at each Z stitch."""

import argparse
import csv
from pathlib import Path


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "regional_csv",
        type=Path,
        help="xy_regions/xy_region_stitch_scans.csv from hybrid_stitch_scan.py",
    )
    parser.add_argument(
        "--output-prefix",
        type=Path,
        help="Output path without extension (defaults beside the input CSV)",
    )
    return parser.parse_args()


def compact_edge(value):
    rounded = round(value)
    if abs(value - rounded) < 0.51:
        return str(rounded)
    return f"{value:g}"


def load_stitch_rows(path):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))

    stitch_rows = []
    for row in rows:
        transition_z = float(row["transition_z_cm"])
        source_z = float(row["source_z_cm"])
        if abs(source_z - transition_z) > 1.0e-6:
            continue

        radial = float(row["radial_mean_photons"])
        vertical = float(row["vertical_mean_photons"])
        if vertical == 0.0:
            raise ValueError(
                f"Vertical prediction is zero for X bin {row['x_bin']}, "
                f"|Y| bin {row['abs_y_bin']} at Z={transition_z:g} cm"
            )

        stitch_rows.append({
            "transition_z_cm": transition_z,
            "x_bin": int(row["x_bin"]),
            "abs_y_bin": int(row["abs_y_bin"]),
            "x_min_cm": float(row["x_min_cm"]),
            "x_max_cm": float(row["x_max_cm"]),
            "abs_y_min_cm": float(row["abs_y_min_cm"]),
            "abs_y_max_cm": float(row["abs_y_max_cm"]),
            "source_positions": int(row["source_positions"]),
            "radial_mean_photons": radial,
            "vertical_mean_photons": vertical,
            "difference_percent": 100.0 * (radial / vertical - 1.0),
        })

    if not stitch_rows:
        raise ValueError(f"No rows at a stitch boundary were found in {path}")
    return stitch_rows


def markdown_table(rows):
    x_bins = sorted({row["x_bin"] for row in rows})
    y_bins = sorted({row["abs_y_bin"] for row in rows})
    lookup = {(row["x_bin"], row["abs_y_bin"]): row for row in rows}

    headers = []
    for x_bin in x_bins:
        row = lookup[(x_bin, y_bins[0])]
        headers.append(
            f"X {compact_edge(row['x_min_cm'])}-{compact_edge(row['x_max_cm'])}"
        )

    lines = [
        "| | " + " | ".join(headers) + " |",
        "|---|" + "|".join("---:" for _ in headers) + "|",
    ]
    for y_bin in y_bins:
        first = lookup[(x_bins[0], y_bin)]
        label = (
            f"\\|Y\\| {compact_edge(first['abs_y_min_cm'])}-"
            f"{compact_edge(first['abs_y_max_cm'])}"
        )
        values = [
            f"{lookup[(x_bin, y_bin)]['difference_percent']:+.1f}%"
            for x_bin in x_bins
        ]
        lines.append(f"| {label} | " + " | ".join(values) + " |")
    return "\n".join(lines)


def main():
    args = parse_args()
    rows = load_stitch_rows(args.regional_csv)
    prefix = args.output_prefix or (
        args.regional_csv.parent / "xy_region_stitch_mismatch"
    )
    prefix.parent.mkdir(parents=True, exist_ok=True)

    csv_path = prefix.with_suffix(".csv")
    fieldnames = list(rows[0])
    with csv_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(sorted(
            rows,
            key=lambda row: (
                row["transition_z_cm"], row["abs_y_bin"], row["x_bin"]
            ),
        ))

    sections = []
    for transition_z in sorted({row["transition_z_cm"] for row in rows}):
        side = "Low-Z" if transition_z == min(
            row["transition_z_cm"] for row in rows
        ) else "High-Z"
        selected = [
            row for row in rows if row["transition_z_cm"] == transition_z
        ]
        sections.extend([
            f"## {side} stitch: Z = {transition_z:g} cm",
            "",
            "Radial/vertical difference, "
            "`100 * (N_radial / N_vertical - 1)`:",
            "",
            markdown_table(selected),
            "",
        ])

    markdown_path = prefix.with_suffix(".md")
    markdown_path.write_text("\n".join(sections))

    print(markdown_path.read_text())
    print(f"Markdown: {markdown_path}")
    print(f"CSV: {csv_path}")


if __name__ == "__main__":
    main()
