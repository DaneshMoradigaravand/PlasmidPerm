"""Writing results out: tabular formats and a self-contained HTML report."""

from __future__ import annotations

import datetime as _dt
import html
import json
from pathlib import Path

from . import __version__
from .predict import PredictionTable

__all__ = ["write_table", "write_html_report", "FORMATS"]

FORMATS = ("csv", "tsv", "json", "xlsx")

#: Columns that belong in the summary table; the full lineage and the raw
#: sequence are kept in the file but pushed to the end.
_PRIMARY = (
    "tag",
    "plasmid",
    "permissiveness",
    "sd",
    "se",
    "ci_low",
    "ci_high",
    "percentile",
    "percentile_low",
    "percentile_high",
    "confidence",
    "taxonomic_distance",
    "taxonomic_agreement",
    "novelty_percentile",
    "length",
    "qc_status",
    "qc",
)


def _ordered(df):
    closest = [c for c in df.columns if c.startswith("closest_")]
    lineage = [c for c in df.columns if c.startswith("lineage_")]
    head = [c for c in _PRIMARY if c in df.columns]
    head = head[:2] + closest + head[2:]
    tail = [c for c in df.columns if c not in head and c not in lineage]
    return df[head + lineage + tail]


def write_table(table: PredictionTable, path: str | Path, fmt: str = "csv") -> Path:
    """Write the predictions in ``fmt``; returns the path actually written."""
    if fmt not in FORMATS:
        raise ValueError(f"unknown format {fmt!r}; choose from {', '.join(FORMATS)}")
    path = Path(path)
    df = _ordered(table.to_dataframe())

    if fmt == "csv":
        df.to_csv(path, index=False)
    elif fmt == "tsv":
        df.to_csv(path, index=False, sep="\t")
    elif fmt == "json":
        path.write_text(json.dumps(table.rows, indent=2))
    elif fmt == "xlsx":
        try:
            df.to_excel(path, index=False, sheet_name="predictions")
        except ImportError as exc:  # openpyxl missing
            raise SystemExit(
                "writing .xlsx needs the optional dependency openpyxl: "
                "pip install 'plasmidperm[excel]'"
            ) from exc
    return path


def write_html_report(
    table: PredictionTable,
    path: str | Path,
    newick: str | None = None,
    title: str = "PlasmidPerm v2 report",
) -> Path:
    """Write a single self-contained HTML file: no network, no assets.

    Useful as the artefact you attach to a methods section or send to a
    collaborator, which v1 had no equivalent of.
    """
    path = Path(path)
    df = _ordered(table.to_dataframe())
    stamp = _dt.datetime.now().strftime("%Y-%m-%d %H:%M")

    display = [c for c in df.columns if c != "sequence"]
    header = "".join(f"<th>{html.escape(c)}</th>" for c in display)
    body_rows = []
    for _, row in df.iterrows():
        cells = []
        for col in display:
            value = row[col]
            cls = ""
            if col == "confidence":
                cls = " class=\"%s\"" % _confidence_class(float(value))
            cells.append(f"<td{cls}>{html.escape(str(value))}</td>")
        body_rows.append("<tr>" + "".join(cells) + "</tr>")

    warn_items = "".join(
        f"<li><code>{html.escape(tag)}</code>: {html.escape(msg)}</li>"
        for tag, msgs in table.warnings.items()
        for msg in msgs
    )
    warnings_block = (
        f"<h2>Input warnings</h2><ul>{warn_items}</ul>" if warn_items else ""
    )
    tree_block = (
        "<h2>Phylogeny (Newick)</h2><pre class=\"tree\">"
        + html.escape(newick)
        + "</pre>"
        if newick
        else ""
    )

    path.write_text(
        _TEMPLATE.format(
            title=html.escape(title),
            stamp=stamp,
            version=__version__,
            n=len(df),
            header=header,
            rows="\n".join(body_rows),
            warnings=warnings_block,
            tree=tree_block,
        ),
        encoding="utf-8",
    )
    return path


def _confidence_class(value: float) -> str:
    if value >= 0.66:
        return "high"
    if value >= 0.33:
        return "mid"
    return "low"


_TEMPLATE = """<!DOCTYPE html>
<html lang="en"><head><meta charset="utf-8">
<title>{title}</title>
<style>
  :root {{ color-scheme: light dark; }}
  body {{ font: 15px/1.5 -apple-system, "Segoe UI", Roboto, sans-serif;
         margin: 2rem auto; max-width: 1200px; padding: 0 1rem; }}
  h1 {{ font-size: 1.5rem; margin-bottom: 0.2rem; }}
  .meta {{ color: #667; margin-bottom: 1.5rem; }}
  table {{ border-collapse: collapse; width: 100%; font-size: 13px; }}
  th, td {{ border-bottom: 1px solid #8884; padding: 0.35rem 0.5rem;
            text-align: left; white-space: nowrap; }}
  th {{ position: sticky; top: 0; background: Canvas; }}
  td.high {{ background: #2e7d3222; font-weight: 600; }}
  td.mid  {{ background: #f9a82522; font-weight: 600; }}
  td.low  {{ background: #c6282822; font-weight: 600; }}
  pre.tree {{ white-space: pre-wrap; word-break: break-all;
              background: #8881; padding: 0.75rem; border-radius: 6px; }}
  .legend {{ font-size: 13px; color: #667; margin-top: 1.5rem; }}
</style></head><body>
<h1>{title}</h1>
<p class="meta">{n} prediction(s) &middot; generated {stamp} &middot;
PlasmidPerm v{version}</p>
<table><thead><tr>{header}</tr></thead><tbody>
{rows}
</tbody></table>
{warnings}
{tree}
<div class="legend">
<p><strong>permissiveness</strong> is the model's point estimate;
<strong>ci_low</strong>/<strong>ci_high</strong> bound the central 95% of the
individual regression trees, and <strong>percentile_low</strong>/<strong>percentile_high</strong>
express the same interval as a position in the training population.
<strong>novelty_percentile</strong> above 95 means the sequence lies outside the
range the model was fitted on, and <strong>confidence</strong> combines tree
agreement, taxonomic novelty and input quality.</p>
</div>
</body></html>
"""
