#!/usr/bin/env python3
"""Build deterministic, dependency-free SVGs from the recovered figure tables.

Panel B is exported separately from its exact archived Plotly specification by
``export_panel_b_svg.py``. This script creates true-vector Panels A and C and
then nests all three SVG documents in the presentation-style composite.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
from pathlib import Path
import re
from xml.sax.saxutils import escape


REPO_ROOT = Path(__file__).resolve().parents[2]
ARCHIVE = REPO_ROOT / "artifacts" / "rg-gumbel-softmax-2024-02-27"
DATA = ARCHIVE / "data"
REBUILT = ARCHIVE / "figures" / "rebuilt"

DEFAULT_PANEL_A_DATA = DATA / "panel_a_optimal_dose_schedules.csv"
DEFAULT_PANEL_C_DATA = DATA / "panel_c_normalized_trajectory.csv"
DEFAULT_PANEL_B_SVG = REBUILT / "panel_b_loss_distribution.svg"

# Exact nominal-dose-to-RGB mapping sampled from the historical Plots.jl
# heatmap raster. Its 20-category reversed Bilbao gradient collapses six pairs
# of adjacent clinical grid levels.
BILBAO_21 = (
    "#ffffff", "#ffffff", "#d4d3d0", "#d4d3d0", "#c3bea8",
    "#c3bea8", "#beb692", "#b19d68", "#b19d68", "#ad9162",
    "#aa875f", "#a77d5d", "#a5735b", "#a26959", "#9a5152",
    "#9a5152", "#914248", "#823239", "#722328", "#4c0001",
    "#4c0001",
)

# Compact samples of the perceptually uniform viridis map. Colors between
# anchors are linearly interpolated for the 150 optimization iterations.
VIRIDIS = (
    (0.000, "#440154"),
    (0.125, "#482878"),
    (0.250, "#3e4989"),
    (0.375, "#31688e"),
    (0.500, "#26828e"),
    (0.625, "#1f9e89"),
    (0.750, "#35b779"),
    (0.875, "#6ece58"),
    (1.000, "#fde725"),
)


def fmt(value: float) -> str:
    """Stable compact decimal formatting for SVG geometry."""
    return f"{value:.4f}".rstrip("0").rstrip(".")


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_svg(path: Path, body: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body.rstrip() + "\n", encoding="utf-8", newline="\n")


def svg_document(width: int, height: int, content: list[str], description: str) -> str:
    return (
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
        f'viewBox="0 0 {width} {height}">\n'
        f"<title>{escape(description)}</title>\n"
        '<rect width="100%" height="100%" fill="white"/>\n'
        + "\n".join(content)
        + "\n</svg>"
    )


def text_element(
    x: float,
    y: float,
    value: str,
    *,
    size: int = 16,
    weight: str = "normal",
    anchor: str = "middle",
    family: str = "Arial, Helvetica, sans-serif",
    transform: str | None = None,
) -> str:
    transform_attr = f' transform="{transform}"' if transform else ""
    return (
        f'<text x="{fmt(x)}" y="{fmt(y)}" text-anchor="{anchor}" '
        f'font-family="{family}" font-size="{size}" font-weight="{weight}"'
        f'{transform_attr}>{escape(value)}</text>'
    )


def load_panel_a(path: Path) -> tuple[list[dict[str, str]], dict[int, dict[str, float]]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 36_000:
        raise ValueError(f"Panel A must contain 36,000 rows, found {len(rows)}")

    patients: dict[int, dict[str, float]] = {}
    seen: set[tuple[int, int]] = set()
    expected_days = tuple(
        day for cycle_start in range(0, 113, 28) for day in range(cycle_start, cycle_start + 18)
    )
    for row in rows:
        patient_id = int(row["patient_id"])
        event = int(row["dose_event"])
        day = int(row["day"])
        if (patient_id, event) in seen:
            raise ValueError(f"duplicate Panel A record for patient {patient_id}, event {event}")
        seen.add((patient_id, event))
        if day != expected_days[event - 1]:
            raise ValueError(f"unexpected dose day {day} for event {event}")
        metadata = {
            "cl2": float(row["cl2"]),
            "loss": float(row["optimal_loss"]),
            "cl2_rank": int(row["rank_sorted_by_cl2"]),
            "loss_rank": int(row["rank_sorted_by_loss"]),
        }
        if patient_id in patients and patients[patient_id] != metadata:
            raise ValueError(f"inconsistent Panel A metadata for patient {patient_id}")
        patients.setdefault(patient_id, metadata)
    if set(patients) != set(range(1, 401)):
        raise ValueError("Panel A patient IDs must be exactly 1 through 400")
    if len(seen) != 400 * 90:
        raise ValueError("Panel A does not contain 90 events per patient")
    for rank_field, value_field in (
        ("cl2_rank", "cl2"),
        ("loss_rank", "loss"),
    ):
        ranked = sorted(patients.items(), key=lambda item: item[1][rank_field])
        ranks = [int(metadata[rank_field]) for _, metadata in ranked]
        sort_keys = [
            (float(metadata[value_field]), patient_id)
            for patient_id, metadata in ranked
        ]
        if ranks != list(range(1, 401)):
            raise ValueError(f"Panel A {rank_field} must be a permutation of 1 through 400")
        if sort_keys != sorted(sort_keys):
            raise ValueError(f"Panel A {rank_field} is not monotonic in {value_field}")
    return rows, patients


def dose_color(dose: float) -> str:
    level = round(dose / 187.68)
    if not 0 <= level <= 20 or abs(dose - level * 187.68) > 1e-7:
        raise ValueError(f"dose {dose} is outside the nominal 21-level grid")
    return BILBAO_21[level]


def build_panel_a(data_path: Path) -> str:
    rows, patients = load_panel_a(data_path)
    width, height = 900, 1040
    plot_top, plot_height = 125.0, 800.0
    plot_width = 280.0
    lefts = {"cl2_rank": 90.0, "loss_rank": 435.0}
    row_height = plot_height / 400
    day_width = plot_width / 130
    content = [
        '<g id="panel-a" shape-rendering="crispEdges">',
        text_element(450, 34, "Patients sorted by clearance rate and loss value at", size=23, weight="bold"),
        text_element(450, 62, "optimal dosing regimen", size=23, weight="bold"),
        text_element(230, 103, "Sorted by Cl2", size=18, weight="bold"),
        text_element(575, 103, "Sorted by Loss", size=18, weight="bold"),
    ]

    for left in lefts.values():
        content.append(
            f'<rect x="{fmt(left)}" y="{fmt(plot_top)}" width="{fmt(plot_width)}" '
            f'height="{fmt(plot_height)}" fill="white" stroke="#222" stroke-width="1"/>'
        )

    # Draw only nonzero administrations; both zero-dose treatment events and
    # off-cycle days are represented by the white plot background.
    for rank_field, left in lefts.items():
        for row in rows:
            dose = float(row["nominal_dose_mg"])
            if dose == 0.0:
                continue
            patient = patients[int(row["patient_id"])]
            rank = int(patient[rank_field])
            day = int(row["day"])
            x = left + day * day_width
            y = plot_top + (400 - rank) * row_height
            content.append(
                f'<rect x="{fmt(x)}" y="{fmt(y)}" width="{fmt(day_width + 0.02)}" '
                f'height="{fmt(row_height + 0.02)}" fill="{dose_color(dose)}"/>'
            )

    # Axes and labels.
    content.append('</g><g id="panel-a-axes" fill="#111" stroke="#222">')
    for left in lefts.values():
        content.append(
            f'<line x1="{fmt(left)}" y1="{fmt(plot_top + plot_height)}" '
            f'x2="{fmt(left + plot_width)}" y2="{fmt(plot_top + plot_height)}"/>'
        )
        for tick in (0, 25, 50, 75, 100, 125):
            x = left + tick / 130 * plot_width
            content.append(f'<line x1="{fmt(x)}" y1="925" x2="{fmt(x)}" y2="932"/>')
            content.append(text_element(x, 952, str(tick), size=12))
        content.append(text_element(left + plot_width / 2, 983, "Day", size=16, weight="bold"))

    for tick in (1, 100, 200, 300, 400):
        y = plot_top + (400 - tick) * row_height + row_height / 2
        content.append(f'<line x1="83" y1="{fmt(y)}" x2="90" y2="{fmt(y)}"/>')
        content.append(text_element(76, y + 4, str(tick), size=12, anchor="end"))
    content.append(
        text_element(
            28,
            plot_top + plot_height / 2,
            "Sorted Patients",
            size=19,
            weight="bold",
            transform=f"rotate(-90 28 {fmt(plot_top + plot_height / 2)})",
        )
    )

    # Categorical shared color bar.
    bar_x, bar_y, bar_w, bar_h = 780.0, plot_top, 25.0, plot_height
    block_h = bar_h / 21
    for level, color in enumerate(BILBAO_21):
        y = bar_y + bar_h - (level + 1) * block_h
        content.append(
            f'<rect x="{fmt(bar_x)}" y="{fmt(y)}" width="{fmt(bar_w)}" '
            f'height="{fmt(block_h + 0.02)}" fill="{color}" stroke="none"/>'
        )
    content.append(
        f'<rect x="{fmt(bar_x)}" y="{fmt(bar_y)}" width="{fmt(bar_w)}" '
        f'height="{fmt(bar_h)}" fill="none" stroke="#222"/>'
    )
    for dose in (0.0, 1000.0, 2000.0, 3000.0, 3753.6):
        y = bar_y + bar_h - dose / 3753.6 * bar_h
        content.append(f'<line x1="805" y1="{fmt(y)}" x2="812" y2="{fmt(y)}"/>')
        label = "3753.6" if dose == 3753.6 else str(int(dose))
        content.append(text_element(818, y + 4, label, size=12, anchor="start"))
    content.append(
        text_element(
            874,
            bar_y + bar_h / 2,
            "Dose Amount (mg)",
            size=18,
            weight="bold",
            transform=f"rotate(90 874 {fmt(bar_y + bar_h / 2)})",
        )
    )
    content.append("</g>")
    return svg_document(width, height, content, "Panel A: optimal RG dose schedules sorted by Cl2 and loss")


def hex_rgb(color: str) -> tuple[int, int, int]:
    return tuple(int(color[index : index + 2], 16) for index in (1, 3, 5))


def viridis_color(value: float) -> str:
    value = min(1.0, max(0.0, value))
    for (left_t, left_hex), (right_t, right_hex) in zip(VIRIDIS, VIRIDIS[1:]):
        if value <= right_t:
            fraction = (value - left_t) / (right_t - left_t)
            left = hex_rgb(left_hex)
            right = hex_rgb(right_hex)
            rgb = tuple(round(a + fraction * (b - a)) for a, b in zip(left, right))
            return "#" + "".join(f"{channel:02x}" for channel in rgb)
    return VIRIDIS[-1][1]


def load_panel_c(path: Path) -> list[dict[str, str]]:
    with path.open(newline="", encoding="utf-8") as handle:
        rows = list(csv.DictReader(handle))
    if len(rows) != 7_350:
        raise ValueError(f"Panel C must contain 7,350 points, found {len(rows)}")
    counts: dict[int, int] = {}
    for row in rows:
        patient_id = int(row["patient_id"])
        counts[patient_id] = counts.get(patient_id, 0) + 1
        drug = float(row["drug_auc_normalized"])
        tumor = float(row["tumor_auc_normalized"])
        loss = float(row["loss_normalized"])
        if drug + tumor != loss:
            raise ValueError("Panel C normalized components no longer exactly sum to loss")
    expected_ids = set(range(1, 51)) - {30}
    if set(counts) != expected_ids or set(counts.values()) != {150}:
        raise ValueError("Panel C must contain 150 points for patients 1:50 except patient 30")
    return rows


def build_panel_c(data_path: Path) -> str:
    rows = load_panel_c(data_path)
    width, height = 900, 480
    left, right, top, bottom = 92.0, 28.0, 65.0, 75.0
    plot_width = width - left - right
    plot_height = height - top - bottom
    xmax, ymax = 0.8, 0.82
    content = [
        text_element(450, 34, "Normalized optimization trajectory of virtual patients", size=24, weight="bold"),
        f'<rect x="{fmt(left)}" y="{fmt(top)}" width="{fmt(plot_width)}" '
        f'height="{fmt(plot_height)}" fill="white"/>',
        '<g id="panel-c-points">',
    ]
    for row in rows:
        drug = float(row["drug_auc_normalized"])
        tumor = float(row["tumor_auc_normalized"])
        iteration_color = float(row["iteration_color_normalized"])
        x = left + drug / xmax * plot_width
        y = top + plot_height - tumor / ymax * plot_height
        content.append(
            f'<circle cx="{fmt(x)}" cy="{fmt(y)}" r="1.35" '
            f'fill="{viridis_color(iteration_color)}" fill-opacity="0.72"/>'
        )
    content.append('</g><g id="panel-c-axes" stroke="#222" fill="#111">')
    content.append(
        f'<line x1="{fmt(left)}" y1="{fmt(top + plot_height)}" '
        f'x2="{fmt(left + plot_width)}" y2="{fmt(top + plot_height)}" stroke-width="1.2"/>'
    )
    content.append(
        f'<line x1="{fmt(left)}" y1="{fmt(top)}" x2="{fmt(left)}" '
        f'y2="{fmt(top + plot_height)}" stroke-width="1.2"/>'
    )
    for tick in (0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7):
        x = left + tick / xmax * plot_width
        content.append(f'<line x1="{fmt(x)}" y1="405" x2="{fmt(x)}" y2="412"/>')
        content.append(text_element(x, 431, f"{tick:.1f}", size=13))
    for tick in (0.0, 0.2, 0.4, 0.6, 0.8):
        y = top + plot_height - tick / ymax * plot_height
        content.append(f'<line x1="85" y1="{fmt(y)}" x2="92" y2="{fmt(y)}"/>')
        content.append(text_element(78, y + 4, f"{tick:.1f}", size=13, anchor="end"))
    content.append(text_element(482, 466, "Drug Exposure (AUC)", size=20, weight="bold"))
    content.append(
        text_element(
            27,
            235,
            "Tumor Burden (AUC)",
            size=20,
            weight="bold",
            transform="rotate(-90 27 235)",
        )
    )
    content.append("</g>")
    return svg_document(width, height, content, "Panel C: normalized optimization trajectories")


def group_svg(source: str, x: int, y: int, width: int, height: int) -> str:
    match = re.match(r"\s*<svg\b([^>]*)>", source)
    if not match or not source.rstrip().endswith("</svg>"):
        raise ValueError("component is not a complete SVG document")
    viewbox = re.search(r'viewBox="0 0 ([0-9.]+) ([0-9.]+)"', match.group(1))
    if not viewbox:
        raise ValueError("component SVG needs a zero-origin viewBox")
    source_width, source_height = map(float, viewbox.groups())
    inner_start = match.end()
    inner_end = source.rfind("</svg>")
    inner = source[inner_start:inner_end]
    # Percentage-sized backgrounds otherwise refer to the composite viewport
    # after inlining rather than to their original component viewport.
    inner = inner.replace(
        '<rect width="100%" height="100%" fill="white"/>',
        f'<rect width="{fmt(source_width)}" height="{fmt(source_height)}" fill="white"/>',
        1,
    )
    scale_x, scale_y = width / source_width, height / source_height
    return (
        f'<g transform="translate({x} {y}) scale({fmt(scale_x)} {fmt(scale_y)})">'
        + inner
        + "</g>"
    )


def publication_labels_for_panel_b(source: str) -> str:
    """Apply the labels visible in the supplied composite to native Panel B."""
    native_title = (
        '<text class="annotation-text" text-anchor="middle" x="142.0703125" y="20" '
        'style="font-family: sans-serif; font-size: 20px; fill: rgb(0, 0, 0); '
        'fill-opacity: 1; white-space: pre;">Distribution of loss by Condition</text>'
    )
    composite_title = (
        '<text class="annotation-text" text-anchor="middle" x="142.0703125" y="4" '
        'style="font-family: sans-serif; font-size: 13px; font-weight: bold; '
        'fill: rgb(0, 0, 0); fill-opacity: 1; white-space: pre;">'
        '<tspan x="142.0703125" y="4">Comparison loss distribution in virtual patients:</tspan>'
        '<tspan x="142.0703125" y="18">optimal versus controls</tspan></text>'
    )
    if source.count(native_title) != 1:
        raise ValueError("could not uniquely locate Panel B's native title")
    source = source.replace(native_title, composite_title)
    if source.count(">loss</text>") != 1 or source.count(">Condition</text>") != 1:
        raise ValueError("could not uniquely locate Panel B's axis labels")
    source = source.replace(">loss</text>", ">Loss Value Normalized</text>")
    source = source.replace(">Condition</text>", ">Dosing Conditions</text>")
    return source


def build_composite(panel_a: str, panel_b: str, panel_c: str) -> str:
    width, height = 1918, 1060
    boxes = {
        "a": (4, 4, 950, 1052),
        "b": (963, 4, 951, 546),
        "c": (963, 558, 951, 498),
    }
    panel_b = publication_labels_for_panel_b(panel_b)
    content = [
        group_svg(panel_a, *boxes["a"]),
        group_svg(panel_b, *boxes["b"]),
        group_svg(panel_c, *boxes["c"]),
    ]
    for x, y, box_width, box_height in boxes.values():
        content.append(
            f'<rect x="{x}" y="{y}" width="{box_width}" height="{box_height}" '
            f'fill="none" stroke="#111" stroke-width="4"/>'
        )
    for label, (x, y, _, _) in boxes.items():
        content.append(
            text_element(
                x + 18,
                y + 52,
                label.upper(),
                size=49,
                weight="bold",
                anchor="start",
                family="Georgia, Times New Roman, serif",
            )
        )
    return svg_document(width, height, content, "RG Gumbel-softmax dose optimization result panels")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--panel-a-data", type=Path, default=DEFAULT_PANEL_A_DATA)
    parser.add_argument("--panel-c-data", type=Path, default=DEFAULT_PANEL_C_DATA)
    parser.add_argument("--panel-b-svg", type=Path, default=DEFAULT_PANEL_B_SVG)
    parser.add_argument("--output-directory", type=Path, default=REBUILT)
    args = parser.parse_args()

    panel_a = build_panel_a(args.panel_a_data.resolve())
    panel_c = build_panel_c(args.panel_c_data.resolve())
    panel_b = args.panel_b_svg.resolve().read_text(encoding="utf-8")
    if "<image" in panel_b or "<path" not in panel_b:
        raise ValueError("Panel B must be a genuine vector SVG")

    output = args.output_directory.resolve()
    panel_a_path = output / "panel_a_optimal_dose_heatmaps.svg"
    panel_c_path = output / "panel_c_normalized_trajectory.svg"
    composite_path = output / "rg_gumbel_softmax_three_panel.svg"
    write_svg(panel_a_path, panel_a)
    write_svg(panel_c_path, panel_c)
    write_svg(composite_path, build_composite(panel_a, panel_b, panel_c))

    for path in (panel_a_path, args.panel_b_svg.resolve(), panel_c_path, composite_path):
        print(f"{path}: {path.stat().st_size:,} bytes, SHA-256 {sha256(path)}")


if __name__ == "__main__":
    main()
