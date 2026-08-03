#!/usr/bin/env python3
"""Export the archived Panel B Plotly figure to a genuine SVG.

The archived HTML contains the complete Plotly trace and layout specification, but
references Plotly.js 2.6.3 from its original CDN.  This script opens that exact
HTML specification in headless Chrome, asks Plotly.js to serialize the graph as
SVG, and extracts the serialized vector document from Chrome's DOM dump.

No Julia environment or Python packages are required.  Network access is needed
once for the version-pinned Plotly.js URL already recorded in the HTML archive.
"""

from __future__ import annotations

import argparse
import hashlib
import html
import os
from pathlib import Path
import re
import shutil
import subprocess
import tempfile


REPO_ROOT = Path(__file__).resolve().parents[2]
DEFAULT_SOURCE = (
    REPO_ROOT
    / "artifacts"
    / "rg-gumbel-softmax-2024-02-27"
    / "figures"
    / "source"
    / "figure2_loss_distribution.html"
)
DEFAULT_OUTPUT = (
    REPO_ROOT
    / "artifacts"
    / "rg-gumbel-softmax-2024-02-27"
    / "figures"
    / "rebuilt"
    / "panel_b_loss_distribution.svg"
)
ARCHIVED_SOURCE_SHA256 = (
    "39a5e46744e2ca2cbe24b4725c9b25084f4f4e122797875552f50b6e63f42266"
)


def find_chrome(explicit: str | None) -> Path:
    """Locate a Chrome/Chromium executable without depending on Python modules."""
    if explicit:
        path = Path(explicit).expanduser().resolve()
        if path.is_file():
            return path
        raise FileNotFoundError(f"Chrome executable does not exist: {path}")

    for executable in ("google-chrome", "chrome", "chromium", "chromium-browser"):
        found = shutil.which(executable)
        if found:
            return Path(found)

    windows_candidates = (
        Path(os.environ.get("PROGRAMFILES", "C:/Program Files"))
        / "Google/Chrome/Application/chrome.exe",
        Path(os.environ.get("PROGRAMFILES(X86)", "C:/Program Files (x86)"))
        / "Google/Chrome/Application/chrome.exe",
        Path(os.environ.get("PROGRAMFILES(X86)", "C:/Program Files (x86)"))
        / "Microsoft/Edge/Application/msedge.exe",
        Path(os.environ.get("PROGRAMFILES", "C:/Program Files"))
        / "Microsoft/Edge/Application/msedge.exe",
    )
    for path in windows_candidates:
        if path.is_file():
            return path
    raise FileNotFoundError(
        "Could not find Chrome, Chromium, or Edge; pass --chrome EXE explicitly"
    )


def make_export_html(source: str) -> str:
    """Attach an SVG serialization promise to the HTML's only Plotly graph."""
    if source.count("Plotly.newPlot(") != 1:
        raise ValueError("Expected exactly one Plotly.newPlot call in the archive")

    source = source.replace(
        "Plotly.newPlot(", "window.__panelBPlot = Plotly.newPlot(", 1
    )
    exporter = r"""
    <script>
    window.__panelBPlot.then(function (graph) {
        return Plotly.toImage(graph, {format: "svg", width: 600, height: 400});
    }).then(function (uri) {
        var comma = uri.indexOf(",");
        var metadata = uri.substring(0, comma);
        var payload = uri.substring(comma + 1);
        var svg = metadata.indexOf(";base64") >= 0
            ? atob(payload)
            : decodeURIComponent(payload);
        document.body.innerHTML = '<pre id="svg-output"></pre>';
        document.getElementById("svg-output").textContent = svg;
        document.documentElement.setAttribute("data-export-ready", "true");
    }).catch(function (error) {
        document.body.innerHTML = '<pre id="export-error"></pre>';
        document.getElementById("export-error").textContent = String(error);
    });
    </script>
    """
    return source.replace("</body>", exporter + "\n</body>") if "</body>" in source else source + exporter


def extract_svg(dom: str) -> str:
    match = re.search(r'<pre id="svg-output">(.*?)</pre>', dom, flags=re.DOTALL)
    if not match:
        error = re.search(r'<pre id="export-error">(.*?)</pre>', dom, flags=re.DOTALL)
        detail = html.unescape(error.group(1)) if error else "export did not finish"
        raise RuntimeError(f"Plotly SVG export failed: {detail}")
    svg = html.unescape(match.group(1)).strip()
    if not svg.startswith("<svg") or not svg.endswith("</svg>"):
        raise RuntimeError("Chrome returned an incomplete SVG document")
    return svg + "\n"


def canonicalize_svg(svg: str) -> str:
    """Replace Plotly's random graph UID so repeated exports are byte-stable."""
    match = re.search(r'id="defs-([A-Za-z0-9_-]+)"', svg)
    if not match:
        raise RuntimeError("Could not locate Plotly's graph UID in the SVG")
    svg = svg.replace(match.group(1), "panelb")

    # Plotly also assigns each trace a fresh six-hex-digit class suffix.  Trace
    # order is fixed by the archived specification, so replace those suffixes
    # by stable ordinal labels without changing geometry or styling.
    trace_ids = list(dict.fromkeys(re.findall(r'\btrace([0-9a-f]{6})\b', svg)))
    for index, trace_id in enumerate(trace_ids, start=1):
        svg = re.sub(
            rf'\btrace{re.escape(trace_id)}\b', f"trace{index:03d}", svg
        )

    # Plotly emits a transparent black annotation background for the title.
    # Some strict SVG renderers ignore the CSS fill-opacity in that style and
    # display it as an opaque black box. ``fill: none`` is visually equivalent
    # in browsers and portable across renderers.
    svg = svg.replace(
        "stroke: rgb(0, 0, 0); stroke-opacity: 0; fill: rgb(0, 0, 0); fill-opacity: 0;",
        "stroke: none; stroke-opacity: 0; fill: none; fill-opacity: 0;",
    )
    return svg


def validate_svg(svg: str) -> None:
    """Reject empty files and raster-only SVG wrappers."""
    # Plots.jl encoded the violin envelopes as filled Plotly ``scatter``
    # traces, so the native document has a scatter layer rather than Plotly's
    # newer, dedicated violin layer.
    required = ("<svg", "</svg>", "<path", "scatterlayer", "point")
    missing = [token for token in required if token not in svg]
    if missing:
        raise RuntimeError(f"SVG is missing expected vector content: {missing}")
    if "<image" in svg:
        raise RuntimeError("SVG unexpectedly contains an embedded raster image")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, default=DEFAULT_SOURCE)
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    parser.add_argument("--chrome", help="path to Chrome, Chromium, or Edge")
    args = parser.parse_args()

    source_path = args.source.resolve()
    output_path = args.output.resolve()
    chrome = find_chrome(args.chrome)
    source_bytes = source_path.read_bytes()
    source_sha256 = hashlib.sha256(source_bytes).hexdigest()
    if source_path == DEFAULT_SOURCE.resolve() and source_sha256 != ARCHIVED_SOURCE_SHA256:
        raise RuntimeError(
            "Archived Panel B HTML does not match its expected SHA-256: "
            f"{source_sha256}"
        )
    source = source_bytes.decode("utf-8-sig")

    with tempfile.TemporaryDirectory(prefix="panel-b-svg-") as temporary:
        temporary_path = Path(temporary)
        export_html = temporary_path / "export.html"
        profile = temporary_path / "chrome-profile"
        export_html.write_text(make_export_html(source), encoding="utf-8")
        command = [
            str(chrome),
            "--headless=new",
            "--disable-gpu",
            "--no-first-run",
            "--no-default-browser-check",
            "--allow-file-access-from-files",
            "--log-level=3",
            "--virtual-time-budget=30000",
            f"--user-data-dir={profile}",
            "--dump-dom",
            export_html.as_uri(),
        ]
        completed = subprocess.run(
            command,
            check=False,
            capture_output=True,
            text=True,
            encoding="utf-8",
            errors="replace",
            timeout=60,
        )
        if completed.returncode:
            raise RuntimeError(
                f"Chrome exited with {completed.returncode}: {completed.stderr.strip()}"
            )
        svg = canonicalize_svg(extract_svg(completed.stdout))

    validate_svg(svg)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(svg, encoding="utf-8", newline="\n")
    output_sha256 = hashlib.sha256(output_path.read_bytes()).hexdigest()
    print(f"Source SHA-256: {source_sha256}")
    print(f"Wrote {output_path} ({output_path.stat().st_size:,} bytes)")
    print(f"SVG SHA-256: {output_sha256}")


if __name__ == "__main__":
    main()
