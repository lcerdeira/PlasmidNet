"""
PlasmidNet Dashboard - Interactive explorer of complete plasmids from PLSDB
and NCBI.  Built with Dash + Plotly.
"""

import math
import os
import re
import logging
import threading as _threading

import dash
from dash import dcc, html, dash_table, callback, Input, Output, State
import plotly.express as px
import plotly.graph_objects as go
from plotly.io.json import to_json_plotly as _to_json_plotly
import pandas as pd
from data_loader import (fetch_genbank_full, _fetch_genbank_text,
                         _parse_genbank_sequence, parse_genbank_text,
                         split_genbank_records)
import db
import seq_analysis
import plasmid_compare
import amr_harmonize

logging.basicConfig(level=logging.INFO)
logger = logging.getLogger(__name__)

# ---------------------------------------------------------------------------
# Load data (all from local SQLite — instant, full database)
# ---------------------------------------------------------------------------
logger.info("Loading data from SQLite ...")
overview = db.overview_stats()
taxonomy = db.top_genera(20)
amr_h = db.amr_harmonized()
mob_typing = {
    "rep_types": db.inc_group_counts(20),
    "relaxase_types": db.relaxase_counts(),
    "mpf_types": db.mpf_counts(),
    "mobility": db.mobility_distribution(),
}
import json as _json
_corr_cache = os.path.join(os.path.dirname(__file__), "data", "correlations_cache.json")
if os.path.exists(_corr_cache):
    with open(_corr_cache) as _f:
        correlations = _json.load(_f)
    logger.info("Loaded correlations from cache")
else:
    correlations = db.build_correlations()
    with open(_corr_cache, "w") as _f:
        _json.dump(correlations, _f)
    logger.info("Built and cached correlations")
gc_dist = db.gc_distribution()
length_dist = db.length_distribution()
logger.info(f"Loaded {overview['total']:,} plasmids from SQLite")

# ---------------------------------------------------------------------------
# App setup
# ---------------------------------------------------------------------------
app = dash.Dash(
    __name__,
    title="PlasmidNet - Dashboard",
    meta_tags=[{"name": "viewport", "content": "width=device-width, initial-scale=1"}],
    suppress_callback_exceptions=True,
)
server = app.server  # for gunicorn

# Register REST API
from api import api_bp
server.register_blueprint(api_bp)

# ---------------------------------------------------------------------------
# Color palette
# ---------------------------------------------------------------------------
COLORS = {
    "bg": "#faf7f2",
    "card": "#ffffff",
    "card_border": "#e2ddd5",
    "accent": "#0d9488",
    "accent2": "#6366f1",
    "accent3": "#10b981",
    "accent4": "#f97316",
    "accent5": "#ec4899",
    "text": "#1e293b",
    "text_muted": "#64748b",
    "danger": "#ef4444",
}

PLOTLY_TEMPLATE = "plotly_white"
CHART_COLORS = px.colors.qualitative.Set2


# ---------------------------------------------------------------------------
# Helper: stat card
# ---------------------------------------------------------------------------
def _parse_multi_fasta(text):
    """Parse FASTA text (possibly multi-record) into list of (name, sequence)."""
    import re
    results = []
    text = text.strip()
    if not text.startswith(">"):
        # Raw sequence
        seq = re.sub(r"[^ACGTNacgtn]", "", text)
        if seq:
            results.append(("uploaded", seq.upper()))
        return results
    current_name = ""
    current_seq = []
    for line in text.split("\n"):
        line = line.strip()
        if line.startswith(">"):
            if current_name and current_seq:
                results.append((current_name, "".join(current_seq).upper()))
            current_name = line[1:].split()[0] or "unnamed"
            current_seq = []
        else:
            current_seq.append(re.sub(r"[^ACGTNacgtn]", "", line))
    if current_name and current_seq:
        results.append((current_name, "".join(current_seq).upper()))
    return results


def stat_card(title, value, icon, color):
    return html.Div(
        className="stat-card",
        children=[
            html.Div(className="stat-icon", children=icon, style={"color": color}),
            html.Div([
                html.H3(f"{value:,}" if isinstance(value, (int, float)) else value,
                         className="stat-value"),
                html.P(title, className="stat-label"),
            ]),
        ],
    )


# ---------------------------------------------------------------------------
# Charts
# ---------------------------------------------------------------------------

def make_topology_chart():
    labels = ["Circular", "Linear"]
    values = [overview.get("topology_circular", 0), overview.get("topology_linear", 0)]
    fig = go.Figure(go.Pie(
        labels=labels, values=values,
        hole=0.55, marker_colors=[COLORS["accent"], COLORS["accent4"]],
        textinfo="label+percent", textfont_size=13,
        hovertemplate="<b>%{label}</b><br>Count: %{value:,}<br>Percent: %{percent}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=300,
        showlegend=False,
    )
    return fig


def make_source_chart():
    labels = ["RefSeq", "INSDC"]
    values = [overview.get("source_RefSeq", 0), overview.get("source_INSDC", 0)]
    fig = go.Figure(go.Pie(
        labels=labels, values=values,
        hole=0.55, marker_colors=[COLORS["accent2"], COLORS["accent3"]],
        textinfo="label+percent", textfont_size=13,
        hovertemplate="<b>%{label}</b><br>Count: %{value:,}<br>Percent: %{percent}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=300,
        showlegend=False,
    )
    return fig


def make_taxonomy_chart():
    if not taxonomy:
        return go.Figure()
    df = pd.DataFrame(
        sorted(taxonomy.items(), key=lambda x: x[1], reverse=True),
        columns=["Genus", "Plasmid Count"],
    )
    fig = px.bar(
        df, x="Plasmid Count", y="Genus", orientation="h",
        color="Plasmid Count", color_continuous_scale="Viridis",
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=550,
        yaxis=dict(autorange="reversed"), coloraxis_showscale=False,
        xaxis_title="Number of Plasmids", yaxis_title="",
    )
    return fig


# One colour per class, the same in every chart.  Classes beyond the eight
# slots share the neutral "other" colour and are named in the hover text.
OTHER_SERIES_COLOR = "#9c9c9c"
AMR_CLASS_COLORS = {
    "Beta-lactam": "#257de0", "Aminoglycoside": "#f47230",
    "Sulfonamide": "#00b894", "Tetracycline": "#f2a600",
    "Trimethoprim": "#ee7fac", "Phenicol": "#008a17",
    "Quinolone": "#6a4ce2", "Macrolide": "#ec4647",
}
METAL_CLASS_COLORS = {
    "Mercury": "#257de0", "Copper": "#f47230", "Silver": "#00b894",
    "Tellurium": "#f2a600", "Arsenic": "#ee7fac", "Cadmium": "#008a17",
    "Nickel": "#6a4ce2",
}
QAC_COLOR = "#257de0"


def _primary_class(drug_class, palette):
    """The class a multi-class gene is coloured by: its first class that has
    a colour slot, else "Other classes"."""
    for c in drug_class.split("/"):
        if c in palette:
            return c
    return "Other classes"


def make_resistance_gene_chart(category, limit=30):
    """Top genes of one category (antimicrobial, biocide or metal), counted
    once per plasmid whichever nomenclature annotated them."""
    genes = amr_h["genes"].get(category, [])[:limit]
    if not genes:
        return go.Figure()
    df = pd.DataFrame(genes)
    # CARD names some genes by a full sentence; shorten those on the axis
    # (the hover text keeps the whole name).
    df["full_name"] = df["gene"]
    df["gene"] = [g if len(g) <= 24 else g[:23] + "\u2026" for g in df["gene"]]
    layout = dict(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=450,
        xaxis_title="", yaxis_title="Number of Plasmids",
        xaxis_tickangle=-45,
    )
    hover = ("<b>%{customdata[1]}</b><br>%{customdata[0]}<br>"
             "Plasmids: %{y:,}<extra></extra>")
    if category == "biocide":
        fig = go.Figure(go.Bar(
            x=df["gene"], y=df["count"],
            customdata=df[["drug_class", "full_name"]],
            marker_color=QAC_COLOR, hovertemplate=hover,
        ))
        fig.update_layout(showlegend=False, **layout)
        return fig

    palette = METAL_CLASS_COLORS if category == "metal" else AMR_CLASS_COLORS
    df["series"] = [_primary_class(c, palette) for c in df["drug_class"]]
    fig = go.Figure()
    for name in list(palette) + ["Other classes"]:
        sub = df[df["series"] == name]
        if sub.empty:
            continue
        fig.add_trace(go.Bar(
            x=sub["gene"], y=sub["count"], name=name,
            customdata=sub[["drug_class", "full_name"]], hovertemplate=hover,
            marker_color=palette.get(name, OTHER_SERIES_COLOR),
        ))
    fig.update_layout(
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="center", x=0.5, font_size=11),
        xaxis=dict(categoryorder="array", categoryarray=list(df["gene"])),
        **layout,
    )
    return fig


def make_gc_chart(data=None):
    data = gc_dist if data is None else data
    if not data:
        return go.Figure()
    df = pd.DataFrame(
        list(data.items()), columns=["GC Range (%)", "Count"],
    )
    fig = px.bar(
        df, x="GC Range (%)", y="Count",
        color_discrete_sequence=[COLORS["accent3"]],
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=300,
        xaxis_title="GC Content (%)", yaxis_title="Number of Plasmids",
    )
    return fig


def make_length_chart(data=None):
    data = length_dist if data is None else data
    if not data:
        return go.Figure()
    df = pd.DataFrame(
        list(data.items()), columns=["Size Range", "Count"],
    )
    fig = px.bar(
        df, x="Size Range", y="Count",
        color_discrete_sequence=[COLORS["accent2"]],
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=300,
        xaxis_title="Plasmid Length", yaxis_title="Number of Plasmids",
    )
    return fig


def make_platform_chart(data=None):
    """Plasmids per sequencing platform (PLSDB plus the NCBI records counted
    in the banner); the hover text splits each bar by source."""
    data = db.platform_counts() if data is None else data
    if not data:
        return go.Figure()
    df = pd.DataFrame(data)
    df["total"] = df["plsdb"] + df["ncbi"]
    df["share"] = 100 * df["total"] / max(df["total"].sum(), 1)
    fig = go.Figure(go.Bar(
        x=df["platform"], y=df["total"],
        customdata=df[["plsdb", "ncbi", "share"]],
        marker_color=COLORS["accent"],
        hovertemplate=("<b>%{x}</b><br>Plasmids: %{y:,} (%{customdata[2]:.1f}%)"
                       "<br>PLSDB: %{customdata[0]:,}<br>NCBI: %{customdata[1]:,}"
                       "<extra></extra>"),
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=300, showlegend=False,
        xaxis=dict(title="", categoryorder="array",
                   categoryarray=list(df["platform"])),
        yaxis_title="Number of Plasmids",
    )
    return fig


def make_kingdom_chart():
    labels = ["Bacteria", "Archaea"]
    values = [overview.get("kingdom_Bacteria", 0), overview.get("kingdom_Archaea", 0)]
    fig = go.Figure(go.Pie(
        labels=labels, values=values,
        hole=0.55, marker_colors=[COLORS["accent3"], COLORS["accent5"]],
        textinfo="label+percent", textfont_size=13,
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=300,
        showlegend=False,
    )
    return fig


def make_drug_class_summary():
    """Plasmids per harmonised antimicrobial class (biocides and heavy metals
    have their own charts)."""
    classes = amr_h["classes"].get("antimicrobial", {})
    if not classes:
        return go.Figure()
    df = pd.DataFrame(list(classes.items())[:20],
                      columns=["Drug Class", "Plasmid Count"])
    fig = go.Figure(go.Bar(
        x=df["Plasmid Count"], y=df["Drug Class"], orientation="h",
        marker_color=[AMR_CLASS_COLORS.get(c, OTHER_SERIES_COLOR)
                      for c in df["Drug Class"]],
        hovertemplate="<b>%{y}</b><br>Plasmids: %{x:,}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=500,
        yaxis=dict(autorange="reversed"), showlegend=False,
        xaxis_title="Plasmids with Resistance", yaxis_title="",
    )
    return fig


# ---------------------------------------------------------------------------
# Circular Plasmid Architecture Map  (interactive Plotly polar)
# ---------------------------------------------------------------------------

# Gene categories from classify_gene(): one colour each, the same in the
# circular map, the linear map and the comparison views.
GENE_CATEGORIES = [  # (key, legend label, colour)
    ("AMR", "Antimicrobial resistance", "#ec4647"),
    ("MOB", "Mobility / conjugation", "#257de0"),
    ("TA", "Toxin\u2013antitoxin", "#f2a600"),
    ("VIR", "Virulence", "#6a4ce2"),
    ("QAC", "Biocide (QAC)", "#00b894"),
    ("Metal", "Heavy metal", "#f47230"),
    ("CDS", "Other CDS", "#9c9c9c"),
]
GENE_CAT_COLOR = {key: color for key, _, color in GENE_CATEGORIES}
GENE_CAT_LABEL = {key: label for key, label, _ in GENE_CATEGORIES}

# PLSDB resistance hits (AMRFinderPlus / CARD), by harmonised category
PLSDB_HIT_CATEGORIES = [  # (amr_harmonize category, legend label, colour)
    (amr_harmonize.ANTIMICROBIAL, "Antimicrobial resistance (PLSDB)", GENE_CAT_COLOR["AMR"]),
    (amr_harmonize.BIOCIDE, "Biocide / QAC (PLSDB)", GENE_CAT_COLOR["QAC"]),
    (amr_harmonize.METAL, "Heavy metal (PLSDB)", GENE_CAT_COLOR["Metal"]),
    (amr_harmonize.OTHER, "Virulence / stress (PLSDB)", GENE_CAT_COLOR["VIR"]),
]


def _plsdb_hit_groups(hits):
    """PLSDB resistance hits split by category: [(label, colour, hits)]."""
    groups = []
    for cat, label, color in PLSDB_HIT_CATEGORIES:
        members = [h for h in hits
                   if h.get("category", amr_harmonize.ANTIMICROBIAL) == cat]
        if members:
            groups.append((label, color, members))
    return groups


def _plsdb_hit_hover(f):
    return (f"<b>{f.get('gene', '')}</b><br>{f.get('product', '')}<br>"
            f"{f.get('class_label', '') or f.get('drug_class', '') or f.get('agent', '')}")


FEAT_COLORS = {
    "AMR": GENE_CAT_COLOR["AMR"],
    "MOB": GENE_CAT_COLOR["MOB"],
    "BGC": "#ee7fac",
    "GC_high": "#6b7280",
    "GC_low": "#c4c9d1",
}


def _gene_label(f):
    return f.get("gene") or f.get("locus_tag") or ""


def _annotate_genes(features):
    """Copy of the CDS list with ``_cat`` and ``_color`` set on each gene."""
    out = []
    for f in features or []:
        cat = classify_gene(_gene_label(f), f.get("product", ""))
        out.append({**f, "_cat": cat, "_color": GENE_CAT_COLOR[cat]})
    return out


def make_plasmid_map(plasmid_features: dict, genbank_features: list = None,
                     gc_profile: list = None):
    """
    Draw an interactive circular plasmid map using Plotly polar charts.
    Returns a go.Figure with zoom and hover-tooltip support.

    Rings (outside-in):
      Forward CDS | Reverse CDS | Classified features | GC content (Barpolar)
    Genes are colour-coded by classify_gene(): AMR, MOB, TA, VIR, QAC, Metal.
    """
    fig = go.Figure()
    length = plasmid_features.get("length", 1)
    if length == 0:
        length = 1

    def bp_to_deg(bp):
        return (bp / length) * 360

    # ── Ring radii (base, bar-height) ───────────────────────────────
    R_FWD  = (9.0, 1.5)   # forward CDS
    R_REV  = (7.0, 1.5)   # reverse CDS
    R_FEAT = (5.0, 1.5)   # PLSDB features (AMR/MOB/BGC with positions)
    R_GC   = (2.5, 2.0)   # GC content bars

    # ── helper: add a Barpolar ring ─────────────────────────────────
    def _add_ring(feats, base, height, default_color, name, lg,
                  hover_fn, show_legend=True):
        if not feats:
            return
        thetas, widths, hovers, colors_list = [], [], [], []
        for f in feats:
            s, e = f["start"], f["end"]
            if e < s:  # gene spanning the origin of a circular plasmid
                e += length
            thetas.append(bp_to_deg((s + e) / 2))
            widths.append(max(bp_to_deg(e - s), 0.6))
            hovers.append(hover_fn(f))
            colors_list.append(f.get("_color", default_color))
        fig.add_trace(go.Barpolar(
            r=[height] * len(feats), theta=thetas, width=widths, base=base,
            marker_color=colors_list, marker_line_color="white",
            marker_line_width=0.4, opacity=0.88,
            name=name, legendgroup=lg, showlegend=show_legend,
            hovertext=hovers, hoverinfo="text",
        ))

    # ── helper: CDS hover text ──────────────────────────────────────
    def _cds_hover(f, strand_label):
        gene = f.get("gene") or f.get("locus_tag") or ""
        cat = f.get("_cat", "CDS")
        cat_line = f"<b>[{cat}]</b> " if cat != "CDS" else ""
        return (
            f"{cat_line}<b>{gene}</b><br>"
            f"{f.get('product','')}<br>"
            f"{f['start']:,} – {f['end']:,} bp<br>"
            f"Strand: {strand_label}"
        )

    # ── GenBank CDS: outer ring forward strand, inner ring reverse ──
    # One trace per gene category and strand; the legend lists categories.
    if genbank_features:
        genes = _annotate_genes(genbank_features)
        for cat, label, color in GENE_CATEGORIES:
            shown = False
            for strand, ring, strand_label in ((1, R_FWD, "forward (+)"),
                                               (-1, R_REV, "reverse (\u2013)")):
                feats = [g for g in genes
                         if g["_cat"] == cat and (g.get("strand", 1) == 1) == (strand == 1)]
                _add_ring(feats, *ring, color, label, f"cat_{cat}",
                          lambda f, sl=strand_label: _cds_hover(f, sl),
                          show_legend=not shown)
                shown = shown or bool(feats)

    # ── PLSDB positioned features (AMR / MOB / BGC) ────────────────
    for label, color, feats in _plsdb_hit_groups(plasmid_features.get("amr", [])):
        _add_ring(feats, *R_FEAT, color, label, f"plsdb_{label}",
                  lambda f: f"{_plsdb_hit_hover(f)}<br>{f['start']:,} – {f['end']:,} bp")
    for feats, color, name, lg, hover_fn in [
        (plasmid_features.get("mob", []), FEAT_COLORS["MOB"], "MOB (PLSDB)", "mob_p",
         lambda f: f"<b>MOB: {f.get('element','')}</b><br>"
                   f"Biomarker: {f.get('biomarker','')}<br>"
                   f"{f['start']:,} – {f['end']:,} bp"),
        (plasmid_features.get("bgc", []), FEAT_COLORS["BGC"], "BGC (PLSDB)", "bgc_p",
         lambda f: f"<b>BGC: {f.get('type','')}</b><br>"
                   f"Completeness: {f.get('completeness','')}<br>"
                   f"{f['start']:,} – {f['end']:,} bp"),
    ]:
        _add_ring(feats, *R_FEAT, color, name, lg, hover_fn)

    # ── GC content ring (Barpolar, coloured above/below mean) ──────
    if gc_profile:
        gc_vals = [p["gc"] for p in gc_profile]
        gc_mean = sum(gc_vals) / len(gc_vals)
        gc_max_dev = max(abs(v - gc_mean) for v in gc_vals) or 0.01

        gc_thetas, gc_widths, gc_heights, gc_colors, gc_hovers = [], [], [], [], []
        step_deg = bp_to_deg(gc_profile[1]["pos"] - gc_profile[0]["pos"]) if len(gc_profile) > 1 else 1
        for p in gc_profile:
            gc_thetas.append(bp_to_deg(p["pos"]))
            gc_widths.append(step_deg)
            dev = (p["gc"] - gc_mean) / gc_max_dev
            gc_heights.append(R_GC[1] / 2 + dev * R_GC[1] / 2)
            gc_colors.append(FEAT_COLORS["GC_high"] if p["gc"] >= gc_mean
                             else FEAT_COLORS["GC_low"])
            gc_hovers.append(f"GC: {p['gc']*100:.1f}%  (mean {gc_mean*100:.1f}%)")

        fig.add_trace(go.Barpolar(
            r=gc_heights, theta=gc_thetas, width=gc_widths,
            base=R_GC[0],
            marker_color=gc_colors, marker_line_width=0, opacity=0.6,
            name="GC content", legendgroup="gc",
            hovertext=gc_hovers, hoverinfo="text",
        ))

    # ── Gene names (a polar text trace: annotations are cartesian) ──
    if genbank_features:
        # Every named gene on small plasmids; on large ones only the genes
        # of a functional category, or the labels pile up.
        named = [f for f in _annotate_genes(genbank_features) if f.get("gene")]
        if len(named) > 60:
            named = [f for f in named if f["_cat"] != "CDS"]
        # Up to three label rows around the map; a gene whose neighbours
        # fill all of them keeps its name in the hover text only.
        placed = {0: [], 1: [], 2: []}
        last = {0: -999.0, 1: -999.0, 2: -999.0}
        for f in sorted(named, key=lambda f: f["start"]):
            s_, e_ = f["start"], f["end"]
            if e_ < s_:
                e_ += length
            theta = bp_to_deg((s_ + e_) / 2) % 360
            # horizontal text takes more of the circle at the top and bottom
            room = 2.6 + (1.1 + 0.55 * len(f["gene"])) * abs(math.cos(math.radians(theta)))
            for row_ in (0, 1, 2):
                if theta - last[row_] >= room:
                    placed[row_].append((theta, f["gene"]))
                    last[row_] = theta
                    break
        for row_, labels in placed.items():
            if not labels:
                continue
            fig.add_trace(go.Scatterpolar(
                r=[R_FWD[0] + R_FWD[1] + 0.7 + 0.85 * row_] * len(labels),
                theta=[t for t, _ in labels], mode="text",
                text=[g for _, g in labels],
                textfont=dict(size=9, color=COLORS["text"]),
                hoverinfo="skip", showlegend=False, cliponaxis=False,
            ))

    # ── Tick labels & center text ───────────────────────────────────
    tick_interval = _nice_tick_interval(length)
    tick_vals = list(range(0, length, tick_interval))
    tick_degs = [bp_to_deg(t) for t in tick_vals]
    tick_labels = [f"{t//1000} kb" if t >= 1000 else str(t) for t in tick_vals]
    tick_labels[0] = "0"

    acc = plasmid_features.get("accession", "")
    topo = plasmid_features.get("topology", "circular")
    gc_val = plasmid_features.get("gc", 0)
    gc_pct = gc_val * 100 if gc_val <= 1 else gc_val
    organism = plasmid_features.get("organism", "")
    if organism:
        organism = organism.split(" (")[0].replace("_", " ")
    center = f"<b>{acc}</b><br>{_format_size(length)} | {topo}"
    if gc_pct > 0:
        center += f" | GC {gc_pct:.1f}%"
    if organism:
        center += f"<br><i>{organism}</i>"

    fig.add_annotation(
        x=0.5, y=0.5, xref="paper", yref="paper",
        text=center, showarrow=False,
        font=dict(size=11, color=COLORS["text"]), align="center",
    )

    # ── Layout ──────────────────────────────────────────────────────
    outer = R_FWD[0] + R_FWD[1] + 3
    fig.update_layout(
        template=PLOTLY_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font_color=COLORS["text"],
        margin=dict(t=30, b=30, l=30, r=30), height=720,
        polar=dict(
            radialaxis=dict(visible=False, range=[0, outer]),
            angularaxis=dict(
                direction="clockwise", rotation=90,
                tickvals=tick_degs, ticktext=tick_labels,
                tickfont=dict(size=9, color=COLORS["text_muted"]),
                gridcolor="#e2ddd5", linecolor="#cbd5e1",
            ),
            bgcolor="rgba(0,0,0,0)",
        ),
        legend=dict(
            orientation="h", yanchor="top", y=-0.03,
            xanchor="center", x=0.5, font_size=10,
            bgcolor="rgba(255,255,255,0.85)",
        ),
        hoverlabel=dict(
            bgcolor="#ffffff", bordercolor="#e2ddd5",
            font_size=12, font_color="#1e293b",
        ),
        dragmode="zoom",
    )
    return fig


# ---------------------------------------------------------------------------
# Linear maps: single plasmid, and Easyfig-style comparison
# ---------------------------------------------------------------------------

def _gene_arrow(start, end, strand, y, half, head):
    """Closed polygon (x list, y list, each ending in None) for a gene arrow."""
    head = min(head, (end - start) * 0.45)
    if strand == 1:
        tip = end - head
        xs = [start, tip, end, tip, start, start]
    else:
        tip = start + head
        xs = [end, tip, start, tip, end, end]
    ys = [y - half, y - half, y, y + half, y + half, y - half]
    return xs + [None], ys + [None]


def _add_gene_tracks(fig, tracks, span, half=0.16, row=None, col=None):
    """Draw gene arrows for several plasmids on one figure.

    ``tracks`` is a list of dicts with ``genes`` (from _annotate_genes),
    ``y``, ``length``, ``name`` and optionally ``flip`` (plasmid shown
    reverse-complemented) and ``shift`` (origin moved).  One filled trace per
    gene category (so the legend lists categories once) plus one invisible
    marker trace that carries the hover text of every gene.
    """
    kw = {"row": row, "col": col} if row else {}
    head = span * 0.006
    polys = {cat: ([], []) for cat, _, _ in GENE_CATEGORIES}
    hx, hy, htext = [], [], []
    for t in tracks:
        length = t["length"]
        flip, shift = t.get("flip", False), t.get("shift", 0)
        for g in t["genes"]:
            strand = g.get("strand", 1) * (-1 if flip else 1)
            # A gene across the displayed origin is drawn in two parts
            parts = [tuple(sorted(piece)) for piece in plasmid_compare.display_pieces(
                g["start"], g["end"], length, flip, shift)]
            for a, b in parts:
                xs, ys = _gene_arrow(a, b, strand, t["y"], half, head)
                polys[g["_cat"]][0].extend(xs)
                polys[g["_cat"]][1].extend(ys)
                label = GENE_CAT_LABEL[g["_cat"]]
                text = (f"<b>{_gene_label(g) or 'CDS'}</b> · {label}<br>"
                        f"{g.get('product', '')}<br>"
                        f"{t['name']}: {g['start']:,}–{g['end']:,} bp "
                        f"({'+' if g.get('strand', 1) == 1 else '–'} strand)")
                # hover points along the gene, so long genes respond anywhere
                n_pts = 1 + min(4, int((b - a) / max(span / 150, 1)))
                for k in range(n_pts):
                    hx.append(a + (b - a) * (k + 0.5) / n_pts)
                    hy.append(t["y"])
                    htext.append(text)
    for cat, label, color in GENE_CATEGORIES:
        xs, ys = polys[cat]
        if not xs:
            continue
        fig.add_trace(go.Scatter(
            x=xs, y=ys, mode="lines", fill="toself", fillcolor=color,
            line=dict(color="#ffffff", width=0.6), name=label,
            legendgroup="genes", legendgrouptitle_text="Genes",
            hoverinfo="skip",
        ), **kw)
    if hx:
        fig.add_trace(go.Scatter(
            x=hx, y=hy, mode="markers", marker=dict(size=14, opacity=0),
            hovertext=htext, hoverinfo="text", showlegend=False,
        ), **kw)


def make_linear_map(plasmid_features: dict, genbank_features: list = None,
                    gc_profile: list = None):
    """Linear map of one plasmid: gene arrows, PLSDB features, GC content.

    Drag horizontally to zoom; the slider under the plot moves the window.
    """
    from plotly.subplots import make_subplots

    length = plasmid_features.get("length", 0) or 1
    acc = plasmid_features.get("accession", "")
    genes = _annotate_genes(genbank_features)
    fig = make_subplots(rows=2, cols=1, shared_xaxes=True,
                        row_heights=[0.62, 0.38], vertical_spacing=0.06)

    # backbone
    fig.add_trace(go.Scatter(
        x=[1, length], y=[0, 0], mode="lines",
        line=dict(color="#94a3b8", width=1.5), hoverinfo="skip", showlegend=False,
    ), row=1, col=1)
    _add_gene_tracks(fig, [{"genes": genes, "y": 0, "length": length,
                            "flip": False, "name": acc}],
                     span=length, half=0.22, row=1, col=1)

    # PLSDB features with coordinates (AMRFinderPlus / CARD and MOB-suite hits)
    bars = [(label, color, hits, -0.62, _plsdb_hit_hover)
            for label, color, hits in _plsdb_hit_groups(plasmid_features.get("amr", []))]
    if plasmid_features.get("mob"):
        bars.append(("MOB (PLSDB)", FEAT_COLORS["MOB"], plasmid_features["mob"], -0.86,
                     lambda f: f"<b>MOB: {f.get('element', '')}</b><br>"
                               f"{f.get('biomarker', '')}"))
    for name, color, feats, y, text_fn in bars:
        xs, ys, hx, htext = [], [], [], []
        for f in feats:
            a, b = sorted((f["start"], f["end"]))
            xs += [a, b, None]
            ys += [y, y, None]
            hx.append((a + b) / 2)
            htext.append(f"{text_fn(f)}<br>{a:,}–{b:,} bp")
        fig.add_trace(go.Scatter(
            x=xs, y=ys, mode="lines", line=dict(color=color, width=7),
            name=name, legendgroup="plsdb",
            legendgrouptitle_text="PLSDB annotations", hoverinfo="skip",
        ), row=1, col=1)
        fig.add_trace(go.Scatter(
            x=hx, y=[y] * len(hx), mode="markers",
            marker=dict(size=12, opacity=0), hovertext=htext,
            hoverinfo="text", showlegend=False,
        ), row=1, col=1)

    # names of the classified genes (and of every named gene on small plasmids)
    named = [g for g in genes if g.get("gene")]
    to_label = named if len(named) <= 60 else [g for g in named if g["_cat"] != "CDS"]
    for g in to_label[:150]:
        a, b = (g["start"], g["end"]) if g["start"] <= g["end"] else (g["start"], length)
        fig.add_annotation(
            x=(a + b) / 2, y=0.27, text=g["gene"], showarrow=False,
            textangle=-60, xanchor="left", yanchor="bottom",
            font=dict(size=9, color=COLORS["text"]), row=1, col=1,
        )

    # GC content
    if gc_profile:
        gc_x = [p["pos"] for p in gc_profile]
        gc_y = [p["gc"] * 100 for p in gc_profile]
        mean = sum(gc_y) / len(gc_y)
        fig.add_trace(go.Scatter(
            x=gc_x, y=gc_y, mode="lines", line=dict(color="#6b7280", width=1.2),
            name="GC content (500 bp window)", legendgroup="gc",
            hovertemplate="%{x:,.0f} bp<br>GC %{y:.1f}%<extra></extra>",
        ), row=2, col=1)
        fig.add_trace(go.Scatter(
            x=[1, length], y=[mean, mean], mode="lines",
            line=dict(color="#94a3b8", width=1, dash="dot"),
            name=f"mean GC {mean:.1f}%", legendgroup="gc", hoverinfo="skip",
        ), row=2, col=1)

    fig.update_xaxes(range=[1 - length * 0.01, length * 1.01], showgrid=False,
                     zeroline=False, tickformat=",d")
    fig.update_xaxes(title_text="Position (bp)",
                     rangeslider=dict(visible=True, thickness=0.07), row=2, col=1)
    fig.update_yaxes(visible=False, range=[-1.1, 1.9], fixedrange=True, row=1, col=1)
    fig.update_yaxes(title_text="GC %", fixedrange=True, gridcolor="#eee9e1",
                     zeroline=False, row=2, col=1)
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=20, b=60, l=50, r=20), height=600,
        legend=dict(orientation="h", yanchor="bottom", y=1.02, x=0,
                    font_size=11, groupclick="toggleitem"),
        hoverlabel=dict(bgcolor="#ffffff", bordercolor="#e2ddd5",
                        font_size=12, font_color="#1e293b"),
        hoverdistance=30, dragmode="zoom",
    )
    return fig


def make_comparison_linear(names, lengths, genes_list, hsps, order, flips,
                           shifts=None, max_ribbons=400):
    """Easyfig-style comparison: one track of gene arrows per plasmid and,
    between neighbouring tracks, a ribbon for every BLASTn match.

    Ribbons are shaded by identity; grey joins same-strand matches and
    orange inverted ones, after the orientation changes in ``flips`` and the
    origin changes in ``shifts``.
    """
    n = len(order)
    span = max(lengths)
    shifts = shifts or [0] * len(lengths)
    track_y = {idx: float(n - 1 - k) for k, idx in enumerate(order)}
    half, pad = 0.11, 0.15

    fig = go.Figure()

    # Ribbons first, so genes are drawn on top of them
    groups = {}  # (identity bin, inverted) -> [xs, ys]
    hover = {"x": [], "y": [], "text": []}
    for k in range(n - 1):
        a, b = order[k], order[k + 1]
        pair = [h for h in hsps if h["q"] == a and h["s"] == b]
        pair = sorted(pair, key=lambda h: -h["length"])[:max_ribbons]
        ya, yb = track_y[a] - pad, track_y[b] + pad
        for h in pair:
            head = f"<b>{h['identity']:.1f}% identity</b> over {h['length']:,} bp"
            tail = (
                f"<br>{names[a]}: {min(h['q_start'], h['q_end']):,}–"
                f"{max(h['q_start'], h['q_end']):,}<br>"
                f"{names[b]}: {min(h['s_start'], h['s_end']):,}–"
                f"{max(h['s_start'], h['s_end']):,}")
            # A match across a displayed origin comes back as two pieces
            for (a1, a2), (b1, b2) in plasmid_compare.ribbon_pieces(
                    h, lengths, flips, shifts):
                inverted = (a2 - a1) * (b2 - b1) < 0
                xs, ys = groups.setdefault(
                    (plasmid_compare.identity_bin(h["identity"]), inverted), ([], []))
                xs.extend([a1, a2, b2, b1, a1, None])
                ys.extend([ya, ya, yb, yb, ya, None])
                hover["x"].append((a1 + a2 + b1 + b2) / 4)
                hover["y"].append((ya + yb) / 2)
                hover["text"].append(head + (" (inverted)" if inverted else "") + tail)
    bins = plasmid_compare.IDENTITY_BINS
    for inverted in (False, True):
        for b in range(len(bins) - 1, -1, -1):  # low identity first, high on top
            if (b, inverted) not in groups:
                continue
            xs, ys = groups[(b, inverted)]
            _, label, same_color, inv_color = bins[b]
            fig.add_trace(go.Scatter(
                x=xs, y=ys, mode="lines", fill="toself",
                fillcolor=inv_color if inverted else same_color,
                opacity=0.6, line=dict(width=0), name=label,
                legendgroup="inv" if inverted else "same",
                legendgrouptitle_text=("BLASTn identity, inverted" if inverted
                                       else "BLASTn identity, same strand"),
                hoverinfo="skip",
            ))
    if hover["x"]:
        fig.add_trace(go.Scatter(
            x=hover["x"], y=hover["y"], mode="markers",
            marker=dict(size=14, opacity=0), hovertext=hover["text"],
            hoverinfo="text", showlegend=False,
        ))

    # Backbones and genes
    bx, by = [], []
    for idx in order:
        bx += [1, lengths[idx], None]
        by += [track_y[idx], track_y[idx], None]
    fig.add_trace(go.Scatter(x=bx, y=by, mode="lines",
                             line=dict(color="#94a3b8", width=1.5),
                             hoverinfo="skip", showlegend=False))
    _add_gene_tracks(fig, [
        {"genes": genes_list[idx], "y": track_y[idx], "length": lengths[idx],
         "flip": flips[idx], "shift": shifts[idx], "name": names[idx]}
        for idx in order
    ], span=span, half=half)

    ticktext = []
    for idx in order:
        notes = []
        if flips[idx]:
            notes.append("reverse complement")
        if shifts[idx]:
            # first base drawn, in the coordinates of the deposited sequence
            first = lengths[idx] - shifts[idx] if flips[idx] else shifts[idx] + 1
            notes.append(f"starts at {first:,}")
        ticktext.append(f"{names[idx]}<br>{_format_size(lengths[idx])}"
                        + "".join(f"<br>{note}" for note in notes))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=20, b=40, l=10, r=20), height=150 + 130 * n,
        xaxis=dict(title="Distance from the start of each track (bp)",
                   range=[1 - span * 0.01, span * 1.01],
                   showgrid=False, zeroline=False, tickformat=",d"),
        yaxis=dict(tickvals=[track_y[idx] for idx in order], ticktext=ticktext,
                   range=[-0.5, n - 0.5], showgrid=False, zeroline=False,
                   fixedrange=True, automargin=True),
        legend=dict(orientation="h", yanchor="bottom", y=1.01, x=0,
                    font_size=11, groupclick="toggleitem"),
        hoverlabel=dict(bgcolor="#ffffff", bordercolor="#e2ddd5",
                        font_size=12, font_color="#1e293b"),
        hoverdistance=30, dragmode="zoom",
    )
    return fig


def make_similarity_figure(names, sim, clustering, threshold=0.8):
    """Clustered heatmap of pairwise similarity with its dendrogram."""
    from plotly.subplots import make_subplots

    n = len(names)
    order = clustering["order"]
    labels = [f"{names[i]} · C{clustering['labels'][i]}" for i in order]
    ypos = [5 + 10 * k for k in range(n)]
    z = [[sim["similarity"][i][j] * 100 for j in order] for i in order]
    custom = [[[sim["coverage"][i][j] * 100, sim["coverage"][j][i] * 100,
                sim["identity"][i][j], names[i], names[j]]
               for j in order] for i in order]

    fig = make_subplots(rows=1, cols=2, column_widths=[0.2, 0.8],
                        shared_yaxes=True, horizontal_spacing=0.01)
    if clustering["linkage"] is not None:
        from scipy.cluster.hierarchy import dendrogram
        tree = dendrogram(clustering["linkage"], no_plot=True)
        for xs, ys in zip(tree["dcoord"], tree["icoord"]):
            fig.add_trace(go.Scatter(
                x=xs, y=ys, mode="lines", line=dict(color="#475569", width=1.3),
                hoverinfo="skip", showlegend=False,
            ), row=1, col=1)
        fig.add_vline(x=1 - threshold, line=dict(color="#94a3b8", width=1, dash="dot"),
                      row=1, col=1)
    fig.add_trace(go.Heatmap(
        z=z, x=list(range(n)), y=ypos, customdata=custom,
        colorscale=[[0, "#f1f6fd"], [0.5, "#86b6ee"], [1, "#12499a"]],
        zmin=0, zmax=100, xgap=2, ygap=2,
        text=[[f"{v:.0f}" for v in row] for row in z], texttemplate="%{text}",
        textfont=dict(size=11),
        colorbar=dict(title="Similarity (%)", thickness=12, len=0.8),
        hovertemplate=("<b>%{customdata[3]}</b> vs <b>%{customdata[4]}</b><br>"
                       "Similarity: %{z:.1f}%<br>"
                       "Identity of aligned regions: %{customdata[2]:.1f}%<br>"
                       "%{customdata[3]} aligned: %{customdata[0]:.1f}%<br>"
                       "%{customdata[4]} aligned: %{customdata[1]:.1f}%"
                       "<extra></extra>"),
    ), row=1, col=2)
    fig.update_xaxes(autorange="reversed", title_text="Distance (1 – similarity)",
                     showgrid=False, zeroline=False, range=[1, 0], row=1, col=1)
    fig.update_xaxes(tickvals=list(range(n)), ticktext=[names[i] for i in order],
                     tickangle=-40, showgrid=False, row=1, col=2)
    fig.update_yaxes(tickvals=ypos, ticktext=labels, autorange="reversed",
                     showgrid=False, zeroline=False, row=1, col=1)
    fig.update_yaxes(autorange="reversed", showgrid=False, row=1, col=2)
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=20, b=20, l=10, r=10), height=max(360, 170 + 42 * n),
    )
    return fig


def _is_amr_gene(gene_name: str, product: str) -> bool:
    """Check if a gene is an AMR gene based on name or product."""
    amr_prefixes = ("bla", "aph", "aac", "ant", "aad", "mec", "van", "erm",
                    "tet", "sul", "dfr", "qnr", "mcr", "fos", "cat", "cfr",
                    "mph", "lin", "str", "flo")
    g = gene_name.lower()
    if any(g.startswith(p) for p in amr_prefixes):
        return True
    p = product.lower()
    # "phosphotransferase" alone is not enough: it also names the sugar
    # transport (PTS) proteins.
    return any(kw in p for kw in ("beta-lactamase", "carbapenem",
                                   "aminoglycoside", "chloramphenicol",
                                   "tetracycline", "macrolide", "sulfonamide",
                                   "trimethoprim", "quinolone resistance",
                                   "colistin", "fosfomycin", "streptomycin",
                                   "bleomycin"))


def _is_mob_gene(gene_name: str, product: str) -> bool:
    """Check if a gene is a mobilization / conjugation gene."""
    mob_prefixes = ("mob", "tra", "trb", "trc", "trf", "trh", "tri", "trk",
                    "trn", "tro", "trp", "tru", "trw", "virb", "vird")
    g = gene_name.lower()
    if any(g.startswith(p) for p in mob_prefixes):
        return True
    p = product.lower()
    return any(kw in p for kw in ("mobilization", "conjugal", "conjugative",
                                   "type iv secretion", "mating pair",
                                   "coupling protein", "relaxase"))


def _is_ta_gene(gene_name: str, product: str) -> bool:
    """Check if a gene is a toxin-antitoxin system component."""
    ta_names = {"rele", "relb", "higa", "higb", "mazf", "maze", "ccda", "ccdb",
                "pard", "pare", "parc", "hicb", "hica", "vapb", "vapc",
                "phd", "doc", "yoeb", "yefm", "mqsr", "mqsa", "hipb", "hipa",
                "pema", "pemk", "zeta", "epsilon", "fic", "yafq", "dina",
                "brna", "brnb", "pasa", "pasb", "pasc", "rnla", "rnlb"}
    if gene_name.lower() in ta_names:
        return True
    p = product.lower()
    return any(kw in p for kw in ("toxin-antitoxin", "addiction module",
                                   "killer protein", "antitoxin",
                                   "type ii toxin", "plasmid stabilization"))


def _is_virulence_gene(gene_name: str, product: str) -> bool:
    """Check if a gene is a virulence factor."""
    vir_prefixes = ("vir", "iro", "iuc", "iut", "ybt", "fyua", "sit", "kfu",
                    "clb", "cnf", "hly", "tsh", "iss", "cia", "cva", "cvab",
                    "etsa", "etsb", "pic", "sat", "pet", "esp", "eae",
                    "afa", "pap", "fim", "sfa", "iha", "hra")
    g = gene_name.lower()
    if any(g.startswith(p) for p in vir_prefixes):
        return True
    p = product.lower()
    return any(kw in p for kw in ("virulence", "hemolysin", "siderophore",
                                   "aerobactin", "yersiniabactin",
                                   "colicin", "invasin", "adhesin"))


def _is_qac_gene(gene_name: str, product: str) -> bool:
    """Check if a gene confers quaternary ammonium compound resistance."""
    qac_names = {"qace", "qaca", "qacb", "qacc", "qacd", "qacf", "qacg",
                 "qach", "qacj", "qacr", "smr", "emre", "sugE"}
    g = gene_name.lower()
    if g in qac_names or g.startswith("qac"):
        return True
    p = product.lower()
    return any(kw in p for kw in ("quaternary ammonium", "qac efflux",
                                   "small multidrug resistance"))


_METAL_PRODUCT_RE = re.compile(
    r"\b(mercur(y|ic)|arseni(c|te|cal)|arsenate|copper|silver|tellurium|"
    r"tellurite|lead|cadmium|chromate|heavy[- ]metal)\b")


def _is_metal_gene(gene_name: str, product: str) -> bool:
    """Check if a gene confers heavy metal resistance."""
    metal_prefixes = ("mer", "ars", "pco", "sil", "ter", "cop", "cus", "czc",
                      "cad", "pbr", "chr", "nik")
    g = gene_name.lower()
    if any(g.startswith(p) for p in metal_prefixes):
        return True
    # Whole words only: "lead" must not match "leader peptide".
    return bool(_METAL_PRODUCT_RE.search(product.lower()))


def classify_gene(gene_name: str, product: str) -> str:
    """Classify a gene into a functional category. Returns the category name."""
    if _is_amr_gene(gene_name, product):
        return "AMR"
    if _is_mob_gene(gene_name, product):
        return "MOB"
    if _is_ta_gene(gene_name, product):
        return "TA"
    if _is_virulence_gene(gene_name, product):
        return "VIR"
    if _is_qac_gene(gene_name, product):
        return "QAC"
    if _is_metal_gene(gene_name, product):
        return "Metal"
    return "CDS"


def _nice_tick_interval(length):
    """Calculate a nice tick interval for the backbone labels."""
    if length <= 5000:
        return 1000
    elif length <= 20000:
        return 5000
    elif length <= 100000:
        return 10000
    elif length <= 500000:
        return 50000
    else:
        return 100000


def _format_size(bp):
    if bp >= 1_000_000:
        return f"{bp / 1_000_000:.2f} Mb"
    elif bp >= 1000:
        return f"{bp / 1000:.1f} kb"
    return f"{bp} bp"


# ---------------------------------------------------------------------------
# Inc Groups & Mobility Charts
# ---------------------------------------------------------------------------

def make_inc_group_chart():
    """Bar chart of incompatibility group (replicon type) distribution."""
    rep = mob_typing.get("rep_types", {})
    if not rep:
        return go.Figure()
    df = pd.DataFrame(
        sorted(rep.items(), key=lambda x: x[1], reverse=True)[:20],
        columns=["Inc Group / Replicon Type", "Count"],
    )
    fig = px.bar(
        df, x="Count", y="Inc Group / Replicon Type", orientation="h",
        color="Count", color_continuous_scale="Tealgrn",
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=500,
        yaxis=dict(autorange="reversed"), coloraxis_showscale=False,
        xaxis_title="Number of Plasmids", yaxis_title="",
    )
    return fig


def make_mobility_chart():
    """Donut chart of predicted mobility distribution."""
    mob = mob_typing.get("mobility", {})
    if not mob:
        return go.Figure()
    color_map = {
        "conjugative": COLORS["accent3"],
        "mobilizable": COLORS["accent"],
        "non-mobilizable": COLORS["accent4"],
    }
    labels = list(mob.keys())
    values = list(mob.values())
    colors = [color_map.get(l, "#64748b") for l in labels]

    fig = go.Figure(go.Pie(
        labels=[l.capitalize() for l in labels], values=values,
        hole=0.55, marker_colors=colors,
        textinfo="label+percent", textfont_size=13,
        hovertemplate="<b>%{label}</b><br>Count: %{value:,}<br>Percent: %{percent}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        showlegend=False,
    )
    return fig


def make_relaxase_chart():
    """Bar chart of relaxase type distribution."""
    relax = mob_typing.get("relaxase_types", {})
    if not relax:
        return go.Figure()
    df = pd.DataFrame(
        sorted(relax.items(), key=lambda x: x[1], reverse=True),
        columns=["Relaxase Type", "Count"],
    )
    fig = px.bar(
        df, x="Relaxase Type", y="Count",
        color="Relaxase Type",
        color_discrete_sequence=px.colors.qualitative.Vivid,
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        xaxis_title="", yaxis_title="Number of Plasmids",
        showlegend=False,
    )
    return fig


def make_mpf_chart():
    """Bar chart of MPF (Mating Pair Formation) type distribution."""
    mpf = mob_typing.get("mpf_types", {})
    if not mpf:
        return go.Figure()
    df = pd.DataFrame(
        sorted(mpf.items(), key=lambda x: x[1], reverse=True),
        columns=["MPF Type", "Count"],
    )
    fig = px.bar(
        df, x="MPF Type", y="Count",
        color="MPF Type",
        color_discrete_sequence=px.colors.qualitative.Pastel,
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        xaxis_title="", yaxis_title="Number of Plasmids",
        showlegend=False,
    )
    return fig


# ---------------------------------------------------------------------------
# Correlation Charts
# ---------------------------------------------------------------------------

def make_amr_inc_heatmap():
    """Heatmap of AMR drug class vs Inc group co-occurrence."""
    amr_inc = correlations.get("amr_vs_inc", {})
    if not amr_inc:
        return go.Figure()

    all_inc = {}
    for dc_data in amr_inc.values():
        for inc, cnt in dc_data.items():
            all_inc[inc] = all_inc.get(inc, 0) + cnt
    top_inc = sorted(all_inc, key=all_inc.get, reverse=True)[:12]
    drug_classes = sorted(amr_inc.keys(),
                          key=lambda dc: sum(amr_inc[dc].values()), reverse=True)[:12]

    z = [[amr_inc[dc].get(inc, 0) for inc in top_inc] for dc in drug_classes]

    fig = go.Figure(go.Heatmap(
        z=z, x=top_inc, y=drug_classes,
        colorscale="YlOrRd", texttemplate="%{z}",
        textfont={"size": 10},
        hovertemplate="Drug: <b>%{y}</b><br>Inc Group: <b>%{x}</b><br>Count: %{z}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=480,
        xaxis=dict(tickangle=-45, side="bottom"),
        yaxis=dict(autorange="reversed"),
    )
    return fig


def make_amr_mobility_chart():
    """Grouped bar chart of AMR drug class vs predicted mobility."""
    amr_mob = correlations.get("amr_vs_mobility", {})
    if not amr_mob:
        return go.Figure()

    drug_classes = sorted(amr_mob.keys(),
                          key=lambda dc: sum(amr_mob[dc].values()), reverse=True)[:12]
    mob_types = ["conjugative", "mobilizable", "non-mobilizable"]
    mob_colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]

    fig = go.Figure()
    for mob, color in zip(mob_types, mob_colors):
        values = [amr_mob[dc].get(mob, 0) for dc in drug_classes]
        fig.add_trace(go.Bar(
            x=drug_classes, y=values, name=mob.capitalize(),
            marker_color=color,
            hovertemplate="<b>%{x}</b><br>%{fullData.name}: %{y}<extra></extra>",
        ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=420,
        barmode="group", xaxis_tickangle=-45,
        xaxis_title="", yaxis_title="Number of Plasmids",
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


def make_heavy_metal_genes_chart():
    """Bar chart of heavy metal resistance gene frequencies."""
    hm = correlations.get("heavy_metal_genes", {})
    if not hm:
        return go.Figure()

    metal_map = {}
    for gene in sorted(hm.keys()):
        g = gene.lower()
        if g.startswith("mer"): metal_map[gene] = "Mercury"
        elif g.startswith("ars"): metal_map[gene] = "Arsenic"
        elif g.startswith("pco"): metal_map[gene] = "Copper"
        elif g.startswith("sil"): metal_map[gene] = "Silver"
        elif g.startswith("ter"): metal_map[gene] = "Tellurium"
        else: metal_map[gene] = "Other"

    df = pd.DataFrame([
        {"Gene": g, "Count": c, "Metal": metal_map.get(g, "Other")}
        for g, c in sorted(hm.items(), key=lambda x: x[1], reverse=True)
    ])

    metal_colors = {
        "Mercury": "#ef4444", "Arsenic": "#f59e0b", "Copper": "#f97316",
        "Silver": "#94a3b8", "Tellurium": "#8b5cf6", "Other": "#64748b",
    }
    fig = px.bar(df, x="Gene", y="Count", color="Metal",
                 color_discrete_map=metal_colors)
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400,
        xaxis_tickangle=-45, xaxis_title="", yaxis_title="Number of Plasmids",
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


def make_heavy_metal_inc_heatmap():
    """Heatmap of heavy metal resistance vs Inc group."""
    hm_inc = correlations.get("heavy_metal_vs_inc", {})
    if not hm_inc:
        return go.Figure()

    metals = sorted(hm_inc.keys())
    all_inc = {}
    for m_data in hm_inc.values():
        for inc, cnt in m_data.items():
            all_inc[inc] = all_inc.get(inc, 0) + cnt
    top_inc = sorted(all_inc, key=all_inc.get, reverse=True)[:10]
    z = [[hm_inc[m].get(inc, 0) for inc in top_inc] for m in metals]

    fig = go.Figure(go.Heatmap(
        z=z, x=top_inc, y=metals,
        colorscale="Purples", texttemplate="%{z}", textfont={"size": 11},
        hovertemplate="Metal: <b>%{y}</b><br>Inc: <b>%{x}</b><br>Count: %{z}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        xaxis=dict(tickangle=-45), yaxis=dict(autorange="reversed"),
    )
    return fig


def make_heavy_metal_mobility_chart():
    """Stacked bar: heavy metal resistance by mobility type."""
    hm_mob = correlations.get("heavy_metal_vs_mobility", {})
    if not hm_mob:
        return go.Figure()

    metals = sorted(hm_mob.keys(), key=lambda m: sum(hm_mob[m].values()), reverse=True)
    mob_types = ["conjugative", "mobilizable", "non-mobilizable"]
    mob_colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]

    fig = go.Figure()
    for mob, color in zip(mob_types, mob_colors):
        vals = [hm_mob[m].get(mob, 0) for m in metals]
        fig.add_trace(go.Bar(x=metals, y=vals, name=mob.capitalize(), marker_color=color))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        barmode="stack", xaxis_title="", yaxis_title="Plasmid Count",
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


def make_phage_distribution_chart():
    """Side-by-side bars for phage elements and transposase counts."""
    phage = correlations.get("phage_distribution", {})
    trans = correlations.get("transposase_distribution", {})
    if not phage and not trans:
        return go.Figure()

    fig = go.Figure()
    if phage:
        fig.add_trace(go.Bar(
            x=list(phage.keys()), y=list(phage.values()),
            name="Phage / prophage elements", marker_color=COLORS["accent5"],
        ))
    if trans:
        fig.add_trace(go.Bar(
            x=list(trans.keys()), y=list(trans.values()),
            name="Transposases", marker_color=COLORS["accent2"],
        ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        barmode="group", xaxis_title="Elements per plasmid",
        yaxis_title="Number of Plasmids",
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


def make_phage_mobility_chart():
    """Bar chart: mean phage/integrase elements by mobility class."""
    phage_mob = correlations.get("phage_vs_mobility", {})
    if not phage_mob:
        return go.Figure()

    mob_types = ["conjugative", "mobilizable", "non-mobilizable"]
    mob_colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]
    means, counts, labels, colors = [], [], [], []
    for mob, color in zip(mob_types, mob_colors):
        if mob in phage_mob:
            labels.append(mob.capitalize())
            means.append(phage_mob[mob]["mean_phage_elements"])
            counts.append(phage_mob[mob]["count"])
            colors.append(color)

    fig = go.Figure(go.Bar(
        x=labels, y=means, marker_color=colors,
        text=[f"{m:.1f}" for m in means], textposition="outside",
        hovertemplate="<b>%{x}</b><br>Mean elements: %{y:.1f}<br>n = %{customdata}<extra></extra>",
        customdata=counts,
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=30, b=10, l=10, r=10), height=350,
        xaxis_title="", yaxis_title="Mean phage + integrase elements",
    )
    return fig


def make_pmlst_scheme_chart():
    """Bar chart of pMLST scheme distribution."""
    schemes = correlations.get("pmlst_schemes", {})
    if not schemes:
        return go.Figure()

    df = pd.DataFrame(
        sorted(schemes.items(), key=lambda x: x[1], reverse=True),
        columns=["pMLST Scheme", "Count"],
    )
    fig = px.bar(df, x="pMLST Scheme", y="Count",
                 color="Count", color_continuous_scale="Tealgrn")
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        xaxis_title="", yaxis_title="Number of Plasmids",
        coloraxis_showscale=False,
    )
    return fig


def make_pmlst_alleles_chart():
    """Bar chart of pMLST allele frequencies."""
    alleles = correlations.get("pmlst_alleles", {})
    if not alleles:
        return go.Figure()

    df = pd.DataFrame(
        sorted(alleles.items(), key=lambda x: x[1], reverse=True)[:20],
        columns=["Allele", "Count"],
    )
    fig = px.bar(df, x="Allele", y="Count",
                 color_discrete_sequence=[COLORS["accent"]])
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        xaxis_title="", yaxis_title="Number of Plasmids",
        xaxis_tickangle=-45,
    )
    return fig


def make_pmlst_mobility_chart():
    """Stacked bar: pMLST scheme vs mobility."""
    pmlst_mob = correlations.get("pmlst_vs_mobility", {})
    if not pmlst_mob:
        return go.Figure()

    schemes = sorted(pmlst_mob.keys(),
                     key=lambda s: sum(pmlst_mob[s].values()), reverse=True)
    mob_types = ["conjugative", "mobilizable", "non-mobilizable"]
    mob_colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]

    fig = go.Figure()
    for mob, color in zip(mob_types, mob_colors):
        vals = [pmlst_mob[s].get(mob, 0) for s in schemes]
        fig.add_trace(go.Bar(x=schemes, y=vals, name=mob.capitalize(), marker_color=color))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        barmode="stack", xaxis_title="", yaxis_title="Plasmid Count",
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


# ---------------------------------------------------------------------------
# Virulence, TA, QAC correlation charts
# ---------------------------------------------------------------------------

def _make_feature_inc_chart(data_key, title_label, bar_color):
    """Bar chart: Inc groups carrying a specific feature category."""
    inc_data = correlations.get(data_key, {})
    if not inc_data:
        return go.Figure()
    df = pd.DataFrame(
        sorted(inc_data.items(), key=lambda x: x[1], reverse=True)[:15],
        columns=["Inc Group", "Plasmids"],
    )
    fig = px.bar(df, x="Plasmids", y="Inc Group", orientation="h",
                 color_discrete_sequence=[bar_color])
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=420,
        yaxis=dict(autorange="reversed"),
        xaxis_title=f"Plasmids with {title_label}", yaxis_title="",
    )
    return fig


def _make_feature_mobility_chart(data_key, title_label):
    """Donut: mobility distribution of plasmids carrying a feature."""
    mob_data = correlations.get(data_key, {})
    if not mob_data or sum(mob_data.values()) == 0:
        return go.Figure()
    labels = [k.capitalize() for k in mob_data.keys()]
    values = list(mob_data.values())
    colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]
    fig = go.Figure(go.Pie(
        labels=labels, values=values, hole=0.55,
        marker_colors=colors[:len(labels)],
        textinfo="label+percent", textfont_size=12,
        hovertemplate="<b>%{label}</b><br>Count: %{value:,}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350, showlegend=False,
    )
    return fig


def _make_gene_frequency_chart(data_key, title_label, bar_color):
    """Bar chart: top gene names for a feature category."""
    gene_data = correlations.get(data_key, {})
    if not gene_data:
        return go.Figure()
    df = pd.DataFrame(
        sorted(gene_data.items(), key=lambda x: x[1], reverse=True)[:20],
        columns=["Gene", "Count"],
    )
    fig = px.bar(df, x="Gene", y="Count", color_discrete_sequence=[bar_color])
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350,
        xaxis_tickangle=-45, xaxis_title="", yaxis_title="Plasmid Count",
    )
    return fig


# ---------------------------------------------------------------------------
# Geography charts
# ---------------------------------------------------------------------------

MAP_DOT_MIN = 5        # px across: a location with few plasmids
MAP_DOT_MAX = 30       # px across: the location with the most plasmids
MAP_PLACE_CHARS = 48   # longest location name shown in the hover text
MAP_REPLICONS = 3      # replicons listed per location


def _map_locations(rows):
    """Group the plasmids of the map by sampling location and mobility class.

    Thousands of plasmids share the coordinates of a country or a city. One
    dot per plasmid draws them on top of each other, where only the last one
    can be pointed at, and sends every one of them to the browser. One dot
    per location shows the same places and also how many plasmids each holds.
    """
    groups = {}
    for r in rows:
        key = (round(r["lat"], 4), round(r["lng"], 4), r["predicted_mobility"])
        g = groups.get(key)
        if g is None:
            g = groups[key] = {"n": 0, "places": _collections.Counter(),
                               "replicons": _collections.Counter(),
                               "accession": r["NUCCORE_ACC"]}
        g["n"] += 1
        g["places"][(r.get("location_raw") or r.get("country") or "").strip()] += 1
        for rep in (r["rep_type"] or "").split(","):
            rep = rep.strip()
            if rep:
                g["replicons"][rep] += 1
    return groups


def _map_place(group):
    """The location as most records at this point give it, shortened."""
    place = group["places"].most_common(1)[0][0] or "Location not named"
    if len(place) > MAP_PLACE_CHARS:
        place = place[:MAP_PLACE_CHARS - 1].rstrip(" ,") + "…"
    return place


def _map_detail(group, others):
    """Rest of the hover text of a dot: the other mobility classes found at
    the same location, then the accession of a single plasmid or the most
    frequent replicons.

    others: (mobility class, plasmids) of the other dots at this location.
    The dots of one location lie on top of each other and only the upper one
    can be pointed at, so each of them names the others.
    """
    lines = []
    if others:
        lines.append("Also here: " + ", ".join(f"{n:,} {mob}" for mob, n in others))
    top = group["replicons"].most_common(MAP_REPLICONS)
    if group["n"] == 1:
        reps = ", ".join(rep for rep, _ in top) or "no replicon assigned"
        lines.append(f"{group['accession']} · {reps}")
    elif top:
        lines.append("Most frequent replicons: "
                     + ", ".join(f"{rep} ({n:,})" for rep, n in top))
    else:
        lines.append("No replicon assigned")
    return "<br>".join(lines)


def make_global_map():
    """Map of the sampling locations: one dot per location and mobility class,
    sized by the number of plasmids."""
    geo = db.geo_plasmid_data()
    if not geo:
        return go.Figure()

    groups = _map_locations(geo)
    biggest = max(g["n"] for g in groups.values())
    classes = (("conjugative", COLORS["accent3"]),
               ("mobilizable", COLORS["accent"]),
               ("non-mobilizable", COLORS["accent4"]))

    def others(key):
        return [(mob, groups[key[:2] + (mob,)]["n"]) for mob, _ in classes
                if mob != key[2] and key[:2] + (mob,) in groups]

    fig = go.Figure()
    for mob, color in classes:
        # largest first, so that a small dot is drawn over a large one
        points = sorted(((key, g) for key, g in groups.items() if key[2] == mob),
                        key=lambda kg: (-kg[1]["n"], kg[0]))
        if not points:
            continue
        fig.add_trace(go.Scattergeo(
            lat=[key[0] for key, _ in points],
            lon=[key[1] for key, _ in points],
            name=mob.capitalize(), mode="markers",
            marker=dict(
                size=[g["n"] for _, g in points], sizemode="area",
                sizeref=2.0 * biggest / MAP_DOT_MAX ** 2, sizemin=MAP_DOT_MIN / 2,
                color=color, opacity=0.55, line=dict(width=0.5, color="white"),
            ),
            customdata=[[_map_place(g), _map_detail(g, others(key))]
                        for key, g in points],
            hovertemplate=("<b>%{customdata[0]}</b><br>"
                           f"{mob.capitalize()} plasmids here: "
                           "%{marker.size:,}<br>%{customdata[1]}<extra></extra>"),
        ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=550,
        geo=dict(
            projection_type="natural earth",
            showland=True, landcolor="#f0ebe3",
            showocean=True, oceancolor="#e8f4f8",
            showcountries=True, countrycolor="#cbd5e1",
            showcoastlines=True, coastlinecolor="#94a3b8",
        ),
        legend=dict(orientation="h", yanchor="top", y=-0.02,
                    xanchor="center", x=0.5, font_size=11,
                    itemsizing="constant"),
    )
    return fig


def make_country_mobility_chart():
    """Stacked bar: mobility distribution by top 20 countries."""
    geo_summary = db.geo_country_summary()
    if not geo_summary:
        return go.Figure()

    # Aggregate by country
    country_mob = {}
    for r in geo_summary:
        c = r["country"]
        m = r["predicted_mobility"] or "unknown"
        country_mob.setdefault(c, {})
        country_mob[c][m] = country_mob[c].get(m, 0) + r["cnt"]

    # Top 20 by total
    top = sorted(country_mob.items(),
                 key=lambda x: sum(x[1].values()), reverse=True)[:20]
    countries = [c for c, _ in top]

    mob_types = ["conjugative", "mobilizable", "non-mobilizable"]
    mob_colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]

    fig = go.Figure()
    for mob, color in zip(mob_types, mob_colors):
        vals = [country_mob[c].get(mob, 0) for c in countries]
        fig.add_trace(go.Bar(x=countries, y=vals, name=mob.capitalize(),
                             marker_color=color))
    fig.update_layout(
        template=PLOTLY_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=450,
        barmode="stack", xaxis_title="", yaxis_title="Plasmid Count",
        xaxis_tickangle=-45,
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


def make_country_inc_chart():
    """Heatmap: top Inc groups vs top countries."""
    country_inc = db.geo_country_inc_top(15)
    if not country_inc:
        return go.Figure()

    # Get top Inc groups across all countries
    all_inc = {}
    for country, incs in country_inc.items():
        for inc, cnt in incs.items():
            all_inc[inc] = all_inc.get(inc, 0) + cnt
    top_inc = sorted(all_inc, key=all_inc.get, reverse=True)[:12]
    countries = sorted(country_inc.keys(),
                       key=lambda c: sum(country_inc[c].values()), reverse=True)

    z = [[country_inc[c].get(inc, 0) for inc in top_inc] for c in countries]

    fig = go.Figure(go.Heatmap(
        z=z, x=top_inc, y=countries,
        colorscale="YlGnBu", texttemplate="%{z}",
        textfont={"size": 9},
        hovertemplate="Country: <b>%{y}</b><br>Inc: <b>%{x}</b><br>Count: %{z}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=500,
        xaxis=dict(tickangle=-45), yaxis=dict(autorange="reversed"),
    )
    return fig


def make_temporal_animation():
    """Animated scatter map: plasmid reports by year."""
    return _build_animated_map(db.geo_temporal_data(), height=600)


def _build_animated_map(raw_data, color_scale="YlOrRd", height=550):
    """Animated map of the plasmids reported per country up to each year.

    raw_data: rows of year, country, lat, lng and cnt, ordered by year.
    Every row of a country carries the same point (db._country_points).
    """
    if not raw_data:
        return go.Figure()

    place, by_year = {}, {}
    for r in raw_data:
        place.setdefault(r["country"], (round(r["lat"], 3), round(r["lng"], 3)))
        by_year.setdefault(str(r["year"]), []).append((r["country"], r["cnt"]))

    totals, cumulative_rows = {}, []
    for year in sorted(by_year):
        for country, cnt in by_year[year]:
            totals[country] = totals.get(country, 0) + cnt
        # every country seen so far is in the frame of this year
        for country, total in totals.items():
            lat, lng = place[country]
            cumulative_rows.append({"year": year, "country": country,
                                    "lat": lat, "lng": lng, "cumulative": total})

    cum_df = pd.DataFrame(cumulative_rows)
    fig = px.scatter_geo(
        cum_df, lat="lat", lon="lng",
        size="cumulative", color="cumulative",
        hover_name="country",
        animation_frame="year",
        color_continuous_scale=color_scale,
        size_max=40, projection="natural earth",
    )

    # The count is already in the size of each dot and the year is the frame:
    # no need to send both again, with the coordinates, for the hover text.
    def _slim(trace, year):
        trace.customdata = None
        trace.hovertemplate = ("<b>%{hovertext}</b><br>"
                               f"Plasmids up to {year}: "
                               "%{marker.size:,}<extra></extra>")

    for trace in fig.data:
        _slim(trace, min(by_year))
    for frame in fig.frames:
        for trace in frame.data:
            _slim(trace, frame.name)

    fig.update_layout(
        template=PLOTLY_TEMPLATE,
        paper_bgcolor="rgba(0,0,0,0)", plot_bgcolor="rgba(0,0,0,0)",
        font_color=COLORS["text"],
        margin=dict(t=30, b=10, l=10, r=10), height=height,
        geo=dict(showland=True, landcolor="#f0ebe3",
                 showocean=True, oceancolor="#e8f4f8",
                 showcountries=True, countrycolor="#cbd5e1",
                 showcoastlines=True, coastlinecolor="#94a3b8"),
        coloraxis_colorbar=dict(title="Plasmids"),
    )
    if fig.layout.updatemenus:
        fig.layout.updatemenus[0].buttons[0].args[1]["frame"]["duration"] = 800
        fig.layout.updatemenus[0].buttons[0].args[1]["transition"]["duration"] = 400
    return fig


def make_host_distribution_chart():
    """Donut chart: plasmid host/source categories."""
    host_counts = db.host_category_counts()
    if not host_counts:
        return go.Figure()
    host_colors = {
        "Human": "#e74c3c", "Animal": "#f39c12", "Soil": "#8b4513",
        "Water": "#3498db", "Food": "#2ecc71", "Environment": "#9b59b6",
    }
    labels = list(host_counts.keys())
    values = list(host_counts.values())
    colors = [host_colors.get(l, "#95a5a6") for l in labels]
    fig = go.Figure(go.Pie(
        labels=labels, values=values, hole=0.5,
        marker_colors=colors, textinfo="label+percent", textfont_size=12,
        hovertemplate="<b>%{label}</b><br>Plasmids: %{value:,}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400, showlegend=False,
    )
    return fig


def make_host_mobility_chart():
    """Stacked bar: mobility by host category."""
    host_mob = db.host_vs_mobility()
    if not host_mob:
        return go.Figure()
    hosts = sorted(host_mob.keys(), key=lambda h: sum(host_mob[h].values()), reverse=True)
    mob_types = ["conjugative", "mobilizable", "non-mobilizable"]
    mob_colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]
    fig = go.Figure()
    for mob, color in zip(mob_types, mob_colors):
        fig.add_trace(go.Bar(
            x=hosts, y=[host_mob[h].get(mob, 0) for h in hosts],
            name=mob.capitalize(), marker_color=color,
        ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400,
        barmode="stack", xaxis_title="", yaxis_title="Plasmid Count",
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


def make_host_inc_heatmap():
    """Heatmap: top Inc groups vs host categories."""
    host_inc = db.host_vs_inc()
    if not host_inc:
        return go.Figure()
    all_inc = {}
    for cat_data in host_inc.values():
        for inc, cnt in cat_data.items():
            all_inc[inc] = all_inc.get(inc, 0) + cnt
    top_inc = sorted(all_inc, key=all_inc.get, reverse=True)[:12]
    hosts = sorted(host_inc.keys(), key=lambda h: sum(host_inc[h].values()), reverse=True)
    z = [[host_inc[h].get(inc, 0) for inc in top_inc] for h in hosts]
    fig = go.Figure(go.Heatmap(
        z=z, x=top_inc, y=hosts,
        colorscale="YlGnBu", texttemplate="%{z}", textfont={"size": 9},
        hovertemplate="Host: <b>%{y}</b><br>Inc: <b>%{x}</b><br>Count: %{z}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400,
        xaxis=dict(tickangle=-45), yaxis=dict(autorange="reversed"),
    )
    return fig


def make_host_amr_heatmap():
    """Heatmap: top AMR drug classes vs host categories."""
    host_amr = db.host_vs_amr_class()
    if not host_amr:
        return go.Figure()
    # Get top drug classes
    all_dc = {}
    skip = {"", "COPPER", "COPPER/SILVER", "MERCURY", "SILVER",
            "TELLURIUM", "ARSENIC", "ZINC", "LEAD", "CADMIUM", "CHROMIUM"}
    for cat_data in host_amr.values():
        for dc, cnt in cat_data.items():
            if dc.upper() not in skip:
                all_dc[dc] = all_dc.get(dc, 0) + cnt
    top_dc = sorted(all_dc, key=all_dc.get, reverse=True)[:12]
    hosts = sorted(host_amr.keys(), key=lambda h: sum(host_amr[h].values()), reverse=True)
    z = [[host_amr[h].get(dc, 0) for dc in top_dc] for h in hosts]
    fig = go.Figure(go.Heatmap(
        z=z, x=top_dc, y=hosts,
        colorscale="YlOrRd", texttemplate="%{z}", textfont={"size": 9},
        hovertemplate="Host: <b>%{y}</b><br>Drug: <b>%{x}</b><br>Count: %{z}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400,
        xaxis=dict(tickangle=-45), yaxis=dict(autorange="reversed"),
    )
    return fig


# ---------------------------------------------------------------------------
# Analytics charts
# ---------------------------------------------------------------------------

def make_matched_comparison():
    """Heatmap: conjugative % per species x country (matched comparison)."""
    rows = db.analytics_matched_comparison()
    if not rows:
        return go.Figure()

    from collections import defaultdict
    data = defaultdict(lambda: defaultdict(lambda: {"conj": 0, "total": 0}))
    for r in rows:
        d = data[r["genus"]][r["country"]]
        d["total"] += r["cnt"]
        if r["mobility"] == "conjugative":
            d["conj"] += r["cnt"]

    genera = sorted(data.keys())
    countries = sorted({c for g in data.values() for c in g.keys()},
                       key=lambda c: -sum(data[g][c]["total"] for g in genera))

    z = []
    text = []
    for genus in genera:
        row_z = []
        row_t = []
        for country in countries:
            d = data[genus][country]
            if d["total"] >= 10:
                pct = d["conj"] / d["total"] * 100
                row_z.append(round(pct, 1))
                row_t.append(f"{pct:.0f}%<br>n={d['total']}")
            else:
                row_z.append(None)
                row_t.append("")
        z.append(row_z)
        text.append(row_t)

    fig = go.Figure(go.Heatmap(
        z=z, x=countries, y=genera,
        colorscale="RdYlGn", zmid=50,
        text=text, texttemplate="%{text}", textfont={"size": 9},
        hovertemplate="<b>%{y}</b> in %{x}<br>Conjugative: %{z:.1f}%<extra></extra>",
        colorbar=dict(title="% Conjugative"),
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400,
        xaxis=dict(tickangle=-45), yaxis=dict(autorange="reversed"),
    )
    return fig


def make_rarefaction_chart():
    """Rarefaction curves: conjugative fraction vs sample size per country."""
    results = db.analytics_rarefaction(n_iter=50)
    if not results:
        return go.Figure()

    df = pd.DataFrame(results)
    fig = go.Figure()
    colors = px.colors.qualitative.Set2 + px.colors.qualitative.Pastel
    for i, country in enumerate(df["country"].unique()):
        cdf = df[df["country"] == country].sort_values("n")
        fig.add_trace(go.Scatter(
            x=cdf["n"], y=cdf["conj_mean"],
            mode="lines+markers", name=country,
            line=dict(color=colors[i % len(colors)]),
            error_y=dict(type="data", array=cdf["conj_std"].tolist(),
                         visible=True, thickness=1),
            hovertemplate=(f"<b>{country}</b><br>"
                           "n=%{x}<br>Conjugative: %{y:.1%}<extra></extra>"),
        ))

    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=450,
        xaxis_title="Sample size (n)", yaxis_title="Conjugative fraction",
        yaxis=dict(tickformat=".0%"),
        legend=dict(font_size=10),
    )
    return fig


def make_feature_importance_chart():
    """Random Forest feature importance for predicting mobility."""
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.preprocessing import LabelEncoder
    import numpy as np

    rows = db.analytics_feature_matrix()
    if not rows or len(rows) < 100:
        return go.Figure()

    df = pd.DataFrame(rows)

    # Encode categoricals
    features = ["country", "genus", "host_category", "year", "length", "gc"]
    encoders = {}
    X_data = {}
    for col in ["country", "genus", "host_category", "year"]:
        le = LabelEncoder()
        X_data[col] = le.fit_transform(df[col].fillna("Unknown"))
        encoders[col] = le
    X_data["length"] = df["length"].fillna(0).values.astype(float)
    X_data["gc"] = df["gc"].fillna(0).values.astype(float)

    # Add Inc group features (top 10)
    top_inc = ["IncFIB", "IncFII", "IncFIA", "IncI1", "IncN",
               "IncHI2", "IncC", "IncX4", "ColRNAI", "IncR"]
    for inc in top_inc:
        X_data[f"has_{inc}"] = df["rep_type"].fillna("").str.contains(inc).astype(int).values
        features.append(f"has_{inc}")

    X = pd.DataFrame(X_data)[features]
    y = LabelEncoder().fit_transform(df["mobility"])

    # Train Random Forest
    rf = RandomForestClassifier(n_estimators=100, max_depth=10,
                                random_state=42, n_jobs=-1)
    rf.fit(X, y)
    importances = rf.feature_importances_

    # Clean feature names for display
    display_names = []
    for f in features:
        if f.startswith("has_"):
            display_names.append(f[4:])
        else:
            display_names.append(f.capitalize())

    imp_df = pd.DataFrame({
        "Feature": display_names,
        "Importance": importances,
    }).sort_values("Importance", ascending=True)

    fig = px.bar(imp_df, x="Importance", y="Feature", orientation="h",
                 color="Importance", color_continuous_scale="Viridis")
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=500,
        coloraxis_showscale=False,
        xaxis_title="Feature Importance (Gini)", yaxis_title="",
    )
    return fig


def make_simpson_paradox_table():
    """Table showing Simpson's paradox and high species-divergence cases."""
    paradoxes = db.analytics_simpson_paradox()
    if not paradoxes:
        return html.P("No significant species-level divergence detected. "
                      "Regional mobility differences are consistent across species.",
                      className="text-muted")

    rows = []
    for p in paradoxes:
        species_detail = ", ".join(
            f"{sp}: {pct}%" for sp, pct in list(p["species"].items())[:4]
        )
        flag = "PARADOX" if p.get("paradox") else f"{p.get('spread', 0)}pp spread"
        rows.append(html.Tr([
            html.Td(p["inc_group"]),
            html.Td(f"{p['overall_conj_pct']}%"),
            html.Td(f"{p['total']:,}"),
            html.Td(flag, style={"color": "#e74c3c" if p.get("paradox") else "#f39c12",
                                 "fontWeight": "600"}),
            html.Td(species_detail, style={"fontSize": "0.85rem"}),
        ]))

    return html.Table(className="analytics-table", children=[
        html.Thead(html.Tr([
            html.Th("Inc Group"),
            html.Th("Overall % Conj."),
            html.Th("n"),
            html.Th("Status"),
            html.Th("Per-species % Conjugative"),
        ])),
        html.Tbody(rows),
    ])


def make_umap_chart(color_by="mobility"):
    """UMAP scatter plot of plasmid feature space."""
    umap_path = os.path.join(os.path.dirname(__file__), "data", "umap_embedding.npz")
    if not os.path.exists(umap_path):
        return go.Figure()

    import numpy as np
    data = np.load(umap_path, allow_pickle=True)
    df = pd.DataFrame({
        "UMAP1": data["x"], "UMAP2": data["y"],
        "Mobility": data["mobility"], "Genus": data["genus"],
        "Country": data["country"], "Host": data["host"],
        "Accession": data["acc"],
    })

    color_map = {
        "mobility": {"col": "Mobility", "palette": {
            "conjugative": COLORS["accent3"],
            "mobilizable": COLORS["accent"],
            "non-mobilizable": COLORS["accent4"],
        }},
        "genus": {"col": "Genus", "palette": None},
        "host": {"col": "Host", "palette": None},
    }

    cfg = color_map.get(color_by, color_map["mobility"])
    col = cfg["col"]

    if cfg["palette"]:
        fig = px.scatter(df, x="UMAP1", y="UMAP2", color=col,
                         color_discrete_map=cfg["palette"],
                         hover_data=["Accession", "Genus", "Mobility"],
                         opacity=0.5)
    else:
        # Limit to top 8 categories
        top = df[col].value_counts().head(8).index.tolist()
        df_plot = df[df[col].isin(top)]
        fig = px.scatter(df_plot, x="UMAP1", y="UMAP2", color=col,
                         color_discrete_sequence=px.colors.qualitative.Set2,
                         hover_data=["Accession", "Mobility"],
                         opacity=0.5)

    fig.update_traces(marker_size=3)
    # The embedding is stored as 32-bit floats, which travel as 17 digits
    # each; three decimals are far finer than a pixel of the plot.
    for trace in fig.data:
        trace.x = np.round(np.asarray(trace.x, dtype=float), 3)
        trace.y = np.round(np.asarray(trace.y, dtype=float), 3)
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=550,
        xaxis_title="UMAP 1", yaxis_title="UMAP 2",
        legend=dict(font_size=10),
    )
    return fig


def make_xgboost_shap_chart():
    """XGBoost + SHAP: feature importance with interaction effects."""
    import xgboost as xgb
    import shap
    import numpy as np
    from sklearn.preprocessing import LabelEncoder

    rows = db.analytics_feature_matrix()
    if not rows or len(rows) < 500:
        return go.Figure(), None

    df = pd.DataFrame(rows)

    # Encode features
    features = []
    X_cols = {}
    for col in ["country", "genus", "host_category", "year"]:
        le = LabelEncoder()
        X_cols[col] = le.fit_transform(df[col].fillna("Unknown"))
        features.append(col)

    X_cols["length"] = np.log1p(df["length"].fillna(0).values.astype(float))
    features.append("length")
    X_cols["gc"] = df["gc"].fillna(0).values.astype(float)
    features.append("gc")

    # Top Inc groups as binary features
    top_inc = ["IncFIB", "IncFII", "IncFIA", "IncI1", "IncN",
               "IncHI2", "IncC", "IncX4", "ColRNAI", "IncR"]
    for inc in top_inc:
        X_cols[inc] = df["rep_type"].fillna("").str.contains(inc).astype(int).values
        features.append(inc)

    X = pd.DataFrame(X_cols)[features]
    y_le = LabelEncoder()
    y = y_le.fit_transform(df["mobility"])

    # Train XGBoost
    model = xgb.XGBClassifier(
        n_estimators=200, max_depth=6, learning_rate=0.1,
        subsample=0.8, colsample_bytree=0.8,
        random_state=42, n_jobs=-1, eval_metric="mlogloss",
    )
    model.fit(X, y)

    # SHAP values (use TreeExplainer for speed)
    explainer = shap.TreeExplainer(model)
    # Sample for speed
    X_sample = X.sample(min(5000, len(X)), random_state=42)
    shap_values = explainer.shap_values(X_sample)

    # Mean absolute SHAP per feature (across all classes)
    sv = np.array(shap_values)
    if sv.ndim == 3:
        # Shape (n_samples, n_features, n_classes) — average over samples and classes
        mean_shap = np.mean(np.abs(sv), axis=(0, 2))
    elif sv.ndim == 2:
        mean_shap = np.abs(sv).mean(axis=0)
    else:
        mean_shap = np.abs(sv).flatten()
    mean_shap = mean_shap[:len(features)]  # safety trim

    # Display names
    display = [f.replace("_", " ").capitalize() for f in features]

    imp_df = pd.DataFrame({
        "Feature": display, "SHAP Importance": mean_shap,
    }).sort_values("SHAP Importance", ascending=True)

    fig = px.bar(imp_df, x="SHAP Importance", y="Feature", orientation="h",
                 color="SHAP Importance", color_continuous_scale="Viridis")
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=500,
        coloraxis_showscale=False,
        xaxis_title="Mean |SHAP value|", yaxis_title="",
    )

    # Accuracy info
    from sklearn.metrics import accuracy_score
    acc = accuracy_score(y, model.predict(X))

    return fig, round(acc * 100, 1)


def make_temporal_trends_chart():
    """Line chart: AMR drug class prevalence trends by year."""
    rows = db.q("""
        SELECT SUBSTR(n.NUCCORE_CreateDate, 1, 4) AS year,
               a.drug_class, COUNT(DISTINCT n.NUCCORE_ACC) AS cnt
        FROM nuccore n
        JOIN amr a ON n.NUCCORE_ACC = a.NUCCORE_ACC
        WHERE a.drug_class IN ('BETA-LACTAM', 'AMINOGLYCOSIDE', 'TETRACYCLINE',
                               'SULFONAMIDE', 'QUINOLONE', 'TRIMETHOPRIM',
                               'PHENICOL', 'MERCURY', 'QUATERNARY AMMONIUM')
          AND LENGTH(n.NUCCORE_CreateDate) >= 4
          AND CAST(SUBSTR(n.NUCCORE_CreateDate, 1, 4) AS INTEGER) >= 2010
        GROUP BY year, a.drug_class
        ORDER BY year
    """)
    if not rows:
        return go.Figure()

    # Normalize by total plasmids per year
    year_totals = db.q("""
        SELECT SUBSTR(NUCCORE_CreateDate, 1, 4) AS year, COUNT(*) AS total
        FROM nuccore
        WHERE LENGTH(NUCCORE_CreateDate) >= 4
          AND CAST(SUBSTR(NUCCORE_CreateDate, 1, 4) AS INTEGER) >= 2010
        GROUP BY year
    """)
    totals = {r["year"]: r["total"] for r in year_totals}

    df = pd.DataFrame(rows)
    df["prevalence"] = df.apply(
        lambda r: r["cnt"] / totals.get(r["year"], 1) * 100, axis=1)

    fig = px.line(
        df, x="year", y="prevalence", color="drug_class",
        markers=True,
        color_discrete_sequence=px.colors.qualitative.Set2 + px.colors.qualitative.Pastel,
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=450,
        xaxis_title="Year", yaxis_title="% of plasmids carrying resistance",
        legend=dict(title="Drug Class", font_size=9),
    )
    return fig


def make_inc_trends_chart():
    """Line chart: Inc group prevalence trends by year."""
    rows = db.q("""
        SELECT SUBSTR(n.NUCCORE_CreateDate, 1, 4) AS year, t.rep_type
        FROM nuccore n
        JOIN typing t ON n.NUCCORE_ACC = t.NUCCORE_ACC
        WHERE t.rep_type != ''
          AND LENGTH(n.NUCCORE_CreateDate) >= 4
          AND CAST(SUBSTR(n.NUCCORE_CreateDate, 1, 4) AS INTEGER) >= 2010
    """)
    if not rows:
        return go.Figure()

    year_totals = db.q("""
        SELECT SUBSTR(NUCCORE_CreateDate, 1, 4) AS year, COUNT(*) AS total
        FROM nuccore WHERE LENGTH(NUCCORE_CreateDate) >= 4
          AND CAST(SUBSTR(NUCCORE_CreateDate, 1, 4) AS INTEGER) >= 2010
        GROUP BY year
    """)
    totals = {r["year"]: r["total"] for r in year_totals}

    top_inc = ["IncFIB", "IncFII", "IncFIA", "IncI1", "IncN", "IncHI2", "ColRNAI", "IncC"]
    year_inc = {}
    for r in rows:
        year = r["year"]
        for rt in r["rep_type"].split(","):
            rt = rt.strip()
            if rt in top_inc:
                year_inc.setdefault(year, {}).setdefault(rt, 0)
                year_inc[year][rt] += 1

    plot_rows = []
    for year in sorted(year_inc.keys()):
        total = totals.get(year, 1)
        for inc in top_inc:
            cnt = year_inc[year].get(inc, 0)
            plot_rows.append({"year": year, "Inc Group": inc,
                              "prevalence": cnt / total * 100})

    df = pd.DataFrame(plot_rows)
    fig = px.line(df, x="year", y="prevalence", color="Inc Group", markers=True,
                  color_discrete_sequence=px.colors.qualitative.Set2)
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=450,
        xaxis_title="Year", yaxis_title="% of plasmids",
        legend=dict(title="Inc Group", font_size=9),
    )
    return fig


def make_amr_cooccurrence_chart():
    """Heatmap of AMR gene co-occurrence on the same plasmid."""
    rows = db.amr_cooccurrence(min_count=100)
    if not rows:
        return go.Figure()

    # Build matrix from top gene pairs
    genes = set()
    for r in rows[:50]:
        genes.add(r["gene1"])
        genes.add(r["gene2"])
    genes = sorted(genes)

    matrix = {g: {g2: 0 for g2 in genes} for g in genes}
    for r in rows:
        if r["gene1"] in matrix and r["gene2"] in matrix:
            matrix[r["gene1"]][r["gene2"]] = r["cnt"]
            matrix[r["gene2"]][r["gene1"]] = r["cnt"]

    z = [[matrix[g1][g2] for g2 in genes] for g1 in genes]
    fig = go.Figure(go.Heatmap(
        z=z, x=genes, y=genes,
        colorscale="YlOrRd",
        hovertemplate="<b>%{y}</b> + <b>%{x}</b><br>Co-occur: %{z} plasmids<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=550,
        xaxis=dict(tickangle=-45, tickfont=dict(size=8)),
        yaxis=dict(tickfont=dict(size=8), autorange="reversed"),
    )
    return fig


def make_integron_cassette_chart(integron_data):
    """Bar chart of gene cassettes found near qacEdelta1."""
    genes = integron_data.get("cassette_genes", [])
    if not genes:
        return go.Figure()

    # Normalize drug class names
    class_map = {
        "SULFONAMIDE": "Sulfonamide", "sulfonamide antibiotic": "Sulfonamide",
        "AMINOGLYCOSIDE": "Aminoglycoside", "aminoglycoside antibiotic": "Aminoglycoside",
        "TRIMETHOPRIM": "Trimethoprim", "diaminopyrimidine antibiotic": "Trimethoprim",
        "BETA-LACTAM": "Beta-lactam", "PHENICOL": "Phenicol",
        "RIFAMYCIN": "Rifamycin", "QUINOLONE": "Quinolone",
        "fluoroquinolone antibiotic": "Quinolone",
        "AMINOGLYCOSIDE/QUINOLONE": "Aminoglycoside/Quinolone",
        "fluoroquinolone antibiotic; aminoglycoside antibiotic": "Aminoglycoside/Quinolone",
        "QUATERNARY AMMONIUM": "QAC",
    }
    df = pd.DataFrame(genes)
    df["drug_class"] = df["drug_class"].fillna("").map(
        lambda x: class_map.get(x, x if x else "Other"))
    fig = px.bar(df, x="gene", y="cnt", color="drug_class",
                 color_discrete_sequence=px.colors.qualitative.Set2 + px.colors.qualitative.Pastel)
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400,
        xaxis_tickangle=-45, xaxis_title="",
        yaxis_title="Plasmids with gene within 5kb of qacEdelta1",
        legend=dict(title="Drug Class", font_size=9),
    )
    return fig


def make_integron_mobility_chart(integron_data):
    """Donut: mobility of class 1 integron-carrying plasmids."""
    mob = integron_data.get("mobility", {})
    if not mob:
        return go.Figure()
    labels = [k.capitalize() for k in mob.keys()]
    values = list(mob.values())
    colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]
    fig = go.Figure(go.Pie(
        labels=labels, values=values, hole=0.55,
        marker_colors=colors[:len(labels)],
        textinfo="label+percent", textfont_size=12,
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=350, showlegend=False,
    )
    return fig


def make_comobilization_chart(comob_data):
    """Heatmap: conjugative Inc x mobilizable Inc co-occurrence."""
    pairs = comob_data.get("top_pairs", [])
    if not pairs:
        return go.Figure()

    # Build matrix
    conj_incs = sorted(set(c for c, m, n in pairs))[:10]
    mob_incs = sorted(set(m for c, m, n in pairs))[:10]
    pair_map = {(c, m): n for c, m, n in pairs}

    z = [[pair_map.get((c, m), 0) for m in mob_incs] for c in conj_incs]
    fig = go.Figure(go.Heatmap(
        z=z, x=[f"mob:{m}" for m in mob_incs],
        y=[f"conj:{c}" for c in conj_incs],
        colorscale="Purples", texttemplate="%{z}", textfont={"size": 9},
        hovertemplate="Conjugative: <b>%{y}</b><br>Mobilizable: <b>%{x}</b><br>Co-located: %{z}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=450,
        xaxis=dict(tickangle=-45, tickfont=dict(size=9)),
        yaxis=dict(tickfont=dict(size=9), autorange="reversed"),
    )
    return fig


# ---------------------------------------------------------------------------
def make_is_family_chart():
    """Bar chart of IS element family distribution."""
    families = db.is_family_counts()
    if not families:
        return go.Figure()
    # Top 15 families
    top = list(families.items())[:15]
    df = pd.DataFrame([
        {"Family": f, "Annotations": d["count"], "Plasmids": d["plasmids"]}
        for f, d in top
    ])
    fig = px.bar(df, x="Family", y="Annotations",
                 color_discrete_sequence=[COLORS["accent2"]],
                 hover_data={"Plasmids": True})
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=420,
        xaxis_tickangle=-45, xaxis_title="", yaxis_title="Total annotations",
    )
    return fig


def make_is_mobility_chart():
    """Stacked bar: IS families by mobility type."""
    fam_mob = db.is_family_by_mobility()
    if not fam_mob:
        return go.Figure()
    top_fams = sorted(fam_mob.keys(),
                      key=lambda f: sum(fam_mob[f].values()), reverse=True)[:12]
    mob_types = ["conjugative", "mobilizable", "non-mobilizable"]
    mob_colors = [COLORS["accent3"], COLORS["accent"], COLORS["accent4"]]

    fig = go.Figure()
    for mob, color in zip(mob_types, mob_colors):
        vals = [fam_mob[f].get(mob, 0) for f in top_fams]
        fig.add_trace(go.Bar(x=top_fams, y=vals, name=mob.capitalize(),
                             marker_color=color))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=420,
        barmode="stack", xaxis_tickangle=-45, xaxis_title="",
        yaxis_title="Annotations",
        legend=dict(orientation="h", yanchor="bottom", y=1.02,
                    xanchor="right", x=1, font_size=11),
    )
    return fig


def make_is_inc_heatmap():
    """Heatmap: IS families vs Inc groups."""
    inc_is = db.is_family_by_inc()
    if not inc_is:
        return go.Figure()
    # Get top IS families and Inc groups
    all_is = {}
    for inc, fams in inc_is.items():
        for fam, cnt in fams.items():
            all_is[fam] = all_is.get(fam, 0) + cnt
    top_is = sorted(all_is, key=all_is.get, reverse=True)[:12]
    top_inc = sorted(inc_is.keys(),
                     key=lambda i: sum(inc_is[i].values()), reverse=True)[:10]

    z = [[inc_is[inc].get(fam, 0) for fam in top_is] for inc in top_inc]
    fig = go.Figure(go.Heatmap(
        z=z, x=top_is, y=top_inc,
        colorscale="Viridis", texttemplate="%{z}", textfont={"size": 9},
        hovertemplate="Inc: <b>%{y}</b><br>IS: <b>%{x}</b><br>Count: %{z:,}<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=420,
        xaxis=dict(tickangle=-45), yaxis=dict(autorange="reversed"),
    )
    return fig


def make_relaxase_t4ss_chart():
    """Heatmap: observed relaxase x T4SS co-occurrence with known rules overlay."""
    data, all_relax, all_mpf = db.relaxase_t4ss_compatibility()
    if not data:
        return go.Figure()

    # Build matrix
    matrix = {r: {m: 0 for m in all_mpf} for r in all_relax}
    known = {r: {m: False for m in all_mpf} for r in all_relax}
    for d in data:
        matrix[d["relaxase"]][d["mpf"]] = d["count"]
        known[d["relaxase"]][d["mpf"]] = d["known_compatible"]

    z = [[matrix[r][m] for m in all_mpf] for r in all_relax]
    text = []
    for r in all_relax:
        row = []
        for m in all_mpf:
            cnt = matrix[r][m]
            tag = " *" if known[r][m] else ""
            row.append(f"{cnt:,}{tag}")
        text.append(row)

    fig = go.Figure(go.Heatmap(
        z=z, x=[f"T4SS: {m}" for m in all_mpf],
        y=[f"Relaxase: {r}" for r in all_relax],
        colorscale="YlOrRd", text=text, texttemplate="%{text}",
        textfont={"size": 10},
        hovertemplate="<b>%{y}</b> + <b>%{x}</b><br>Co-located: %{z:,}<br>(* = known compatible)<extra></extra>",
    ))
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=400,
        yaxis=dict(autorange="reversed"),
    )
    return fig


def make_comobilization_ml_chart():
    """Random Forest to predict co-mobilization from plasmid features."""
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.preprocessing import LabelEncoder
    from sklearn.model_selection import cross_val_score
    import numpy as np

    positives, negatives = db.comobilization_ml_data()
    if len(positives) < 50 or len(negatives) < 50:
        return go.Figure(), None

    # Build feature matrix
    rows = []
    for r in positives:
        rows.append({**r, "colocated": 1})
    for r in negatives:
        r["conj_mpf"] = ""
        r["conj_inc"] = ""
        rows.append({**r, "colocated": 0})

    df = pd.DataFrame(rows)

    # Features
    features = []
    X_data = {}

    # Relaxase type (key feature)
    for relax in ["MOBF", "MOBP", "MOBQ", "MOBH", "MOBC", "MOBV"]:
        col = f"relax_{relax}"
        X_data[col] = df["relaxase_type"].fillna("").str.contains(relax).astype(int).values
        features.append(col)

    # OriT type
    for orit in ["MOBF", "MOBP", "MOBQ"]:
        col = f"orit_{orit}"
        X_data[col] = df["orit_type"].fillna("").str.contains(orit).astype(int).values
        features.append(col)

    # Plasmid size
    X_data["log_length"] = np.log1p(df["length"].fillna(0).values.astype(float))
    features.append("log_length")
    X_data["gc"] = df["gc"].fillna(0).values.astype(float)
    features.append("gc")

    # Genus
    le_genus = LabelEncoder()
    X_data["genus"] = le_genus.fit_transform(df["genus"].fillna("Unknown"))
    features.append("genus")

    # Inc groups
    for inc in ["IncFIB", "IncFII", "IncFIA", "IncI1", "IncN", "ColRNAI"]:
        col = f"inc_{inc}"
        X_data[col] = df["mob_inc"].fillna("").str.contains(inc).astype(int).values
        features.append(col)

    X = pd.DataFrame(X_data)[features]
    y = df["colocated"].values

    # Train with cross-validation
    rf = RandomForestClassifier(n_estimators=100, max_depth=8, random_state=42)
    cv_scores = cross_val_score(rf, X, y, cv=5, scoring="accuracy")
    rf.fit(X, y)

    # Feature importance
    importances = rf.feature_importances_
    display_names = [f.replace("relax_", "Relaxase: ").replace("orit_", "OriT: ")
                      .replace("inc_", "Inc: ").replace("log_", "Log ")
                      .replace("_", " ").capitalize()
                     for f in features]

    imp_df = pd.DataFrame({
        "Feature": display_names, "Importance": importances,
    }).sort_values("Importance", ascending=True)

    fig = px.bar(imp_df, x="Importance", y="Feature", orientation="h",
                 color="Importance", color_continuous_scale="Viridis")
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=500,
        coloraxis_showscale=False,
        xaxis_title="Feature Importance (Gini)", yaxis_title="",
    )

    accuracy = round(cv_scores.mean() * 100, 1)
    return fig, accuracy


# ---------------------------------------------------------------------------
# Charts will be pre-computed after all functions are defined (see below)
_shap_fig = _shap_acc = None

# ---------------------------------------------------------------------------
# Layout
# ---------------------------------------------------------------------------

HEADER = html.Div(className="header", children=[
    html.Div(className="header-content", children=[
        html.Div(className="header-brand", children=[
            html.Span("Plasmid", className="brand-plasmid"),
            html.Span("NET", className="brand-net"),
        ]),
        html.Div(className="header-links", children=[
            html.A("Docs", href="https://plasmidnet.readthedocs.io/en/latest/",
                    target="_blank", className="header-link", title="Documentation"),
            html.A(
                html.Img(src="https://cdn.jsdelivr.net/gh/devicons/devicon/icons/github/github-original.svg",
                         style={"height": "20px", "width": "20px", "opacity": "0.7"}),
                href="https://github.com/lcerdeira/plasmidnet",
                target="_blank", className="header-link", title="View on GitHub",
            ),
        ]),
    ]),
])

def stats_row():
    """Hero banner.  Built on every page load from live counts, so plasmids
    added by sync_ncbi.py show up without restarting the app."""
    live = db.live_totals()
    total = live["plsdb"] + live["ncbi_extra"]
    synced = []
    if live["last_sync"]:
        synced.append(html.P(f"Synced with NCBI on {live['last_sync'][:10]} (UTC)",
                             className="hero-sync"))
    if live["ncbi_not_counted"]:
        synced.append(html.P(
            f"{live['ncbi_not_counted']:,} NCBI records are not counted: each is "
            "a plasmid already listed (its RefSeq or INSDC copy, or a record "
            "with the same sequence)"
            + (" or was set aside by curation." if db.has_table("curation") else "."),
            className="hero-sync"))
    return html.Div(className="hero-banner", children=[
        html.Div(className="hero-inner", children=[
            html.Img(src="/assets/logo.png", className="hero-logo"),
            html.Div(className="hero-stats", children=[
                html.H2(f"{total:,}", className="hero-number"),
                html.P("Total Plasmids", className="hero-title"),
                html.Div(className="hero-breakdown", children=[
                    html.Span(f"PLSDB {live['plsdb']:,}", className="hero-tag"),
                    html.Span("+", className="hero-plus"),
                    html.Span(f"NCBI {live['ncbi_extra']:,}", className="hero-tag"),
                ]),
                *synced,
            ]),
        ]),
        # About section
        html.Div(className="hero-about", children=[
            html.Details([
                html.Summary("About PlasmidNet", className="about-toggle"),
                html.Div(className="about-text", children=[
                    html.P([
                        "Plasmids are the primary vehicles of antimicrobial resistance (AMR) "
                        "gene dissemination among bacteria, yet understanding their global "
                        "distribution, mobility, and evolutionary dynamics remains fragmented "
                        "across disconnected databases and tools."
                    ]),
                    html.P([
                        "PlasmidNet was created to bridge this gap \u2014 providing a single, "
                        "interactive platform that unifies ",
                        html.B(f"{total:,} complete plasmids"),
                        " from PLSDB and NCBI with comprehensive analytics for AMR, "
                        "virulence, mobilization, geographic spread, and sequence analysis. "
                        "By combining classical epidemiological approaches with machine learning, "
                        "PlasmidNet enables researchers to ask questions that span the full "
                        "complexity of plasmid biology:"
                    ]),
                    html.Ul([
                        html.Li("Which incompatibility groups carry the most dangerous "
                                "resistance genes, and are they spreading?"),
                        html.Li("Are regional differences in plasmid mobility driven by "
                                "biology or sequencing bias?"),
                        html.Li("Which mobilizable plasmids are hitchhiking on conjugative "
                                "ones, and can we predict co-mobilization?"),
                        html.Li("Is a plasmid sequence natural or engineered \u2014 and what "
                                "cloning artifacts reveal about its history?"),
                    ]),
                    html.P([
                        "Built for the One Health community \u2014 from clinical microbiologists "
                        "tracking hospital outbreaks to environmental scientists monitoring "
                        "resistance in soil and water. PlasmidNet is open-source and freely "
                        "available, with a REST API for programmatic access and full "
                        "documentation at ",
                        html.A("plasmidnet.readthedocs.io",
                               href="https://plasmidnet.readthedocs.io/en/latest/",
                               target="_blank", style={"color": COLORS["accent"]}),
                        ".",
                    ]),
                ]),
            ]),
        ]),
    ])


TABS = html.Div(className="tabs-container", children=[
    dcc.Tabs(
        id="main-tabs",
        value="overview",
        children=[
            dcc.Tab(label="Overview", value="overview", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="Taxonomy", value="taxonomy", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="AMR", value="amr", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="Inc/MOB/IS", value="mobility", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="Correlations", value="correlations", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="Geography", value="geography", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="Analytics", value="analytics", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="API", value="api_explorer", className="tab", selected_className="tab--selected"),
            dcc.Tab(label="Viewer", value="viewer", className="tab", selected_className="tab--selected"),
        ],
    ),
])


def overview_tab():
    # Read on every visit, like the banner: the NCBI sync and the imports
    # change it while the app runs.  Empty until the platforms are imported.
    platforms = db.platform_counts()
    return html.Div(className="tab-content", children=[
        html.Div(className="chart-grid-3", children=[
            html.Div(className="chart-card", children=[
                html.H3("Topology Distribution", className="chart-title"),
                dcc.Graph(figure=make_topology_chart(), config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("Data Source", className="chart-title"),
                dcc.Graph(figure=make_source_chart(), config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("Host Kingdom", className="chart-title"),
                dcc.Graph(figure=make_kingdom_chart(), config={"displayModeBar": False}),
            ]),
        ]),
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("Plasmid Length Distribution", className="chart-title"),
                dcc.Graph(figure=make_length_chart(), config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("GC Content Distribution", className="chart-title"),
                dcc.Graph(figure=make_gc_chart(), config={"displayModeBar": False}),
            ]),
        ]),
        *([html.Div(className="chart-grid-1", children=[
            html.Div(className="chart-card", children=[
                html.H3("Sequencing Platform", className="chart-title"),
                html.P("Technology named in the assembly data of each GenBank "
                       "record. \"hybrid\" is two or more platforms; "
                       "\"unknown\" is a record that does not say, as is usual "
                       "for older records.", className="chart-subtitle"),
                dcc.Graph(figure=make_platform_chart(platforms),
                          config={"displayModeBar": False}),
            ]),
        ])] if platforms else []),
    ])


def taxonomy_tab():
    return html.Div(className="tab-content", children=[
        html.Div(className="chart-grid-1", children=[
            html.Div(className="chart-card", children=[
                html.H3("Top 20 Host Genera", className="chart-title"),
                html.P("Number of plasmids per bacterial genus. "
                       "Click a bar to see that genus below.",
                       className="chart-subtitle"),
                dcc.Graph(id="taxonomy-genera-chart", figure=make_taxonomy_chart(),
                          config={"displayModeBar": False}),
            ]),
        ]),
        html.Div(className="chart-card", style={"marginTop": "20px"}, children=[
            html.H3("Explore by Taxonomy", className="chart-title"),
            html.Div(className="filter-row", children=[
                html.Div([
                    html.Label("Genus", className="filter-label"),
                    dcc.Input(
                        id="taxonomy-genus-input", type="text",
                        placeholder="e.g., Escherichia", className="filter-input",
                    ),
                ]),
                html.Div([
                    html.Label("Species", className="filter-label"),
                    dcc.Input(
                        id="taxonomy-species-input", type="text",
                        placeholder="e.g., Escherichia coli", className="filter-input",
                    ),
                ]),
                html.Button("Search", id="taxonomy-search-btn", className="btn-primary"),
            ]),
            html.Div(id="taxonomy-search-result", className="search-result"),
        ]),
    ])


def amr_tab():
    def card(title, subtitle, figure):
        return html.Div(className="chart-grid-1", children=[
            html.Div(className="chart-card", children=[
                html.H3(title, className="chart-title"),
                html.P(subtitle, className="chart-subtitle"),
                dcc.Graph(figure=figure, config={"displayModeBar": False}),
            ]),
        ])

    return html.Div(className="tab-content", children=[
        html.P(
            f"Gene and class names from AMRFinderPlus and CARD are harmonised: "
            f"{amr_h['raw_classes']} class labels in the source annotations map to "
            f"{amr_h['harmonised_classes']} classes, and each gene is counted once "
            f"per plasmid whichever spelling annotated it.",
            className="chart-subtitle",
        ),
        card("AMR Genes by Drug Class",
             "Number of plasmids carrying at least one gene of each antimicrobial class",
             make_drug_class_summary()),
        card("Individual AMR Gene Frequency",
             "Number of plasmids carrying each antimicrobial resistance gene",
             make_resistance_gene_chart("antimicrobial")),
        card("QAC / Biocide Resistance Gene Frequency",
             "Number of plasmids carrying each quaternary ammonium compound resistance gene",
             make_resistance_gene_chart("biocide")),
        card("Heavy Metal Resistance Gene Frequency",
             "Number of plasmids carrying each heavy metal resistance gene",
             make_resistance_gene_chart("metal")),
    ])


_TEXTAREA_STYLE = {
    "width": "100%", "fontFamily": "monospace", "fontSize": "0.9rem",
    "borderRadius": "8px", "border": "1px solid #e2ddd5",
    "padding": "10px", "background": "#faf7f2",
}


def _upload_box(component_id, text, multiple=False, style=None):
    return dcc.Upload(
        id=component_id,
        children=html.Div([
            "Drag & drop or ",
            html.A("click to upload", style={"color": COLORS["accent"],
                                              "fontWeight": "600"}),
            f" {text}",
        ]),
        className="upload-area", multiple=multiple, style=style or {},
    )


def _viewer_map_panel():
    return html.Div(className="chart-card", children=[
        html.H3("Plasmid Map", className="chart-title"),
        html.P(
            "Enter an NCBI accession, or upload your own GenBank file, to see "
            "the plasmid as a circular or linear map with every CDS listed.",
            className="chart-subtitle",
        ),
        html.Div(className="lookup-row", children=[
            dcc.Input(
                id="viewer-input", type="text",
                placeholder="e.g., NZ_CP031107.1",
                className="filter-input lookup-input-wide",
                value="",
            ),
            html.Button("Visualize", id="viewer-btn", className="btn-primary"),
        ]),
        _upload_box("viewer-upload", "a GenBank file (.gb, .gbk, .gbff)",
                    style={"marginTop": "12px"}),
        html.P(
            "For an accession, genes and sequence come from NCBI GenBank and "
            "typing, resistance and cluster data from the PlasmidNet database. "
            "An uploaded file is read in memory and is not stored.",
            className="chart-subtitle", style={"marginTop": "8px"},
        ),
        dcc.Loading(
            type="circle", color=COLORS["accent"],
            children=html.Div(id="viewer-result"),
        ),
    ])


def _viewer_compare_panel():
    return html.Div(children=[
        html.Div(className="chart-card", children=[
            html.H3("Compare Plasmids", className="chart-title"),
            html.P("Align 2 to 10 plasmids with BLASTn (every plasmid against "
                   "every other) and see them as a linear comparison, a "
                   "circular ring plot and a clustered homology matrix.",
                   className="chart-subtitle"),
            html.P("Enter NCBI accessions (one per line) and/or upload FASTA "
                   "or GenBank files. The first plasmid is the reference of "
                   "the circular plot.",
                   className="chart-subtitle"),
            dcc.Textarea(
                id="compare-accessions",
                placeholder="MH595533\nMH595534\nNC_011102.1",
                style={**_TEXTAREA_STYLE, "height": "100px", "marginTop": "8px"},
            ),
            _upload_box("compare-upload", "FASTA / GenBank files", multiple=True,
                        style={"marginTop": "12px"}),
            html.Div(id="compare-upload-list", className="chart-subtitle",
                     style={"marginTop": "6px"}),
            html.Div(style={"marginTop": "12px", "display": "flex",
                            "gap": "18px", "alignItems": "center",
                            "flexWrap": "wrap"}, children=[
                html.Button("Compare", id="compare-btn", className="btn-primary"),
                dcc.RadioItems(
                    id="compare-order",
                    options=[
                        {"label": " Order tracks by similarity", "value": "cluster"},
                        {"label": " Keep the order entered", "value": "input"},
                    ],
                    value="cluster", inline=True,
                    labelStyle={"marginRight": "16px", "fontSize": "0.9rem"},
                ),
            ]),
            dcc.Checklist(
                id="compare-options",
                options=[
                    {"label": " Rotate circular plasmids to a common start "
                              "(linear view)", "value": "rotate"},
                    {"label": " Uploaded FASTA files are complete circular "
                              "plasmids", "value": "fasta_circular"},
                ],
                value=["rotate"], inline=True,
                style={"marginTop": "10px"},
                labelStyle={"marginRight": "16px", "fontSize": "0.9rem"},
            ),
        ]),
        dcc.Loading(
            type="circle", color=COLORS["accent"],
            children=html.Div(id="compare-results"),
        ),
    ])


def _viewer_seq_panel():
    return html.Div(children=[
        html.Div(className="chart-card", children=[
            html.H3("Sequence Analysis", className="chart-title"),
            html.P("Scan a DNA sequence for restriction sites, cryptic promoters, "
                   "RBS, codon bias, vector signatures, and engineering indicators.",
                   className="chart-subtitle"),
            html.P("Fetch from NCBI, upload a file, or paste/edit directly.",
                   className="chart-subtitle"),
            html.Div(className="filter-row", children=[
                dcc.Input(
                    id="seq-accession", type="text",
                    placeholder="NCBI accession (e.g., MH595533)",
                    className="filter-input",
                    style={"width": "250px"},
                ),
                html.Button("Fetch & Analyze", id="seq-fetch-btn",
                            className="btn-primary"),
            ]),
            _upload_box("seq-upload", "a FASTA or GenBank file",
                        style={"marginTop": "12px"}),
            html.P("Or paste / edit sequence below:",
                   className="chart-subtitle", style={"marginTop": "12px"}),
            dcc.Textarea(
                id="seq-input",
                placeholder=">my_plasmid\nATGCATGCATGC...",
                style={**_TEXTAREA_STYLE, "height": "150px", "fontSize": "0.85rem"},
            ),
            html.Button("Analyze Sequence", id="seq-paste-btn",
                        className="btn-secondary", style={"marginTop": "10px"}),
        ]),
        dcc.Loading(
            type="circle", color=COLORS["accent"],
            children=html.Div(id="seq-results"),
        ),
    ])


VIEWER_PANES = ("map", "compare", "seq")


def viewer_tab():
    """Viewer: plasmid map, comparison and sequence analysis as sub-tabs.

    All three panes stay in the page and are shown or hidden by
    toggle_viewer_pane(), so inputs and results survive a switch of sub-tab.
    """
    sub = dict(className="tab", selected_className="tab--selected")
    return html.Div(className="tab-content", children=[
        dcc.Tabs(id="viewer-subtabs", value="map", children=[
            dcc.Tab(label="Plasmid map", value="map", **sub),
            dcc.Tab(label="Compare (BLASTn)", value="compare", **sub),
            dcc.Tab(label="Sequence analysis", value="seq", **sub),
        ]),
        html.Div(id="viewer-pane-map", style={"marginTop": "16px"},
                 children=_viewer_map_panel()),
        html.Div(id="viewer-pane-compare",
                 style={"marginTop": "16px", "display": "none"},
                 children=_viewer_compare_panel()),
        html.Div(id="viewer-pane-seq",
                 style={"marginTop": "16px", "display": "none"},
                 children=_viewer_seq_panel()),
    ])


def mobility_tab():
    sample_note = ""
    ss = mob_typing.get("sample_size", 0)
    if ss and ss < 72000:
        sample_note = f" (based on sample of {ss:,} plasmids)"

    return html.Div(className="tab-content", children=[
        # Row 1: Inc groups + Mobility
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("Incompatibility Groups (Replicon Types)", className="chart-title"),
                html.P(
                    f"Top 20 replicon type classifications{sample_note}",
                    className="chart-subtitle",
                ),
                dcc.Graph(figure=make_inc_group_chart(), config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("Predicted Mobility", className="chart-title"),
                html.P(
                    "Distribution of conjugative, mobilizable, and non-mobilizable plasmids",
                    className="chart-subtitle",
                ),
                dcc.Graph(figure=make_mobility_chart(), config={"displayModeBar": False}),
            ]),
        ]),
        # Row 2: Relaxase + MPF
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("Relaxase Types", className="chart-title"),
                html.P(
                    "Relaxase classification determines the mobilization mechanism",
                    className="chart-subtitle",
                ),
                dcc.Graph(figure=make_relaxase_chart(), config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("MPF Types (Mating Pair Formation)", className="chart-title"),
                html.P(
                    "Type IV secretion system classification for conjugative transfer",
                    className="chart-subtitle",
                ),
                dcc.Graph(figure=make_mpf_chart(), config={"displayModeBar": False}),
            ]),
        ]),

        # ── IS Elements & Transposons ──────────────────────────────
        html.Div(className="correlation-section", style={"marginTop": "28px"}, children=[
            html.H3("IS Elements & Transposon Families",
                     className="correlation-heading"),
            html.P("438,616 PGAP annotations across 72,556 plasmids",
                   className="chart-subtitle"),
        ]),
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("IS Family Distribution", className="chart-title"),
                dcc.Graph(figure=make_is_family_chart(),
                          config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("IS Families by Mobility", className="chart-title"),
                dcc.Graph(figure=make_is_mobility_chart(),
                          config={"displayModeBar": False}),
            ]),
        ]),
        html.Div(className="chart-grid-1", children=[
            html.Div(className="chart-card", children=[
                html.H3("IS Families by Inc Group", className="chart-title"),
                dcc.Graph(figure=make_is_inc_heatmap(),
                          config={"displayModeBar": False}),
            ]),
        ]),
    ])


def correlations_tab():
    ss = correlations.get("sample_size", 0)
    note = f" (n = {ss:,} sampled plasmids)" if ss else ""

    return html.Div(className="tab-content", children=[
        # Section header
        html.Div(className="section-header", children=[
            html.H2("Cross-Feature Correlations", className="section-title"),
            html.P(
                f"Co-occurrence analysis across AMR, Inc groups, mobility, "
                f"heavy metals, phage elements, and pMLST{note}",
                className="chart-subtitle",
            ),
        ]),

        # --- 1. AMR vs Inc Groups & Mobility ---
        html.Div(className="correlation-section", children=[
            html.H3("1. AMR Drug Class vs Inc Groups & Mobility",
                     className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("AMR Drug Class x Inc Group Co-occurrence",
                             className="chart-title"),
                    html.P("Heatmap showing how resistance classes cluster with "
                           "specific incompatibility groups",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_amr_inc_heatmap(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("AMR Drug Class x Mobility",
                             className="chart-title"),
                    html.P("Resistance gene carriage by plasmid transfer mechanism",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_amr_mobility_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 2. Heavy Metal Resistance ---
        html.Div(className="correlation-section", children=[
            html.H3("2. Heavy Metal Resistance Genes",
                     className="correlation-heading"),
            html.Div(className="chart-grid-1", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Heavy Metal Gene Frequency", className="chart-title"),
                    html.P("Mercury, arsenic, copper, silver, and tellurium "
                           "resistance genes on plasmids",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_heavy_metal_genes_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Heavy Metal x Inc Group", className="chart-title"),
                    html.P("Which Inc groups carry metal resistance",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_heavy_metal_inc_heatmap(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Heavy Metal x Mobility", className="chart-title"),
                    html.P("Transfer potential of metal-resistant plasmids",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_heavy_metal_mobility_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 3. Phage & Mobile Genetic Elements ---
        html.Div(className="correlation-section", children=[
            html.H3("3. Phage & Mobile Genetic Elements",
                     className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Element Distribution", className="chart-title"),
                    html.P("Phage/prophage elements and transposases per plasmid",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_phage_distribution_chart(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Phage Elements x Mobility", className="chart-title"),
                    html.P("Mean phage elements by mobility class",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_phage_mobility_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 4. pMLST Distribution ---
        html.Div(className="correlation-section", children=[
            html.H3("4. pMLST Distribution", className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("pMLST Schemes", className="chart-title"),
                    html.P("Plasmid MLST scheme frequency",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_pmlst_scheme_chart(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("pMLST Allele Frequency", className="chart-title"),
                    html.P("Top 20 alleles across all typed plasmids",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_pmlst_alleles_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
            html.Div(className="chart-grid-1", children=[
                html.Div(className="chart-card", children=[
                    html.H3("pMLST Scheme x Mobility", className="chart-title"),
                    html.P("Transfer potential by plasmid MLST scheme",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_pmlst_mobility_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 5. Virulence Factors ---
        html.Div(className="correlation-section", children=[
            html.H3(
                f"5. Virulence Factors ({correlations.get('vir_total', 0):,} "
                f"plasmids with virulence genes)",
                className="correlation-heading",
            ),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Top Virulence Genes", className="chart-title"),
                    html.P("Most frequent virulence-associated genes",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_gene_frequency_chart(
                        "vir_gene_counts", "virulence", "#c0392b"),
                        config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Virulence x Mobility", className="chart-title"),
                    html.P("Transfer potential of virulence-carrying plasmids",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_feature_mobility_chart(
                        "vir_vs_mobility", "virulence"),
                        config={"displayModeBar": False}),
                ]),
            ]),
            html.Div(className="chart-grid-1", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Virulence x Inc Group", className="chart-title"),
                    html.P("Which Inc groups carry virulence factors",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_feature_inc_chart(
                        "vir_vs_inc", "virulence", "#c0392b"),
                        config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 6. Toxin-Antitoxin Systems ---
        html.Div(className="correlation-section", children=[
            html.H3(
                f"6. Toxin-Antitoxin Systems ({correlations.get('ta_total', 0):,} "
                f"plasmids with TA genes)",
                className="correlation-heading",
            ),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Top TA Genes", className="chart-title"),
                    html.P("Most frequent toxin-antitoxin components (from PGAP)",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_gene_frequency_chart(
                        "ta_gene_counts", "TA", "#e67e22"),
                        config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("TA x Mobility", className="chart-title"),
                    html.P("Mobility of plasmids carrying TA systems",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_feature_mobility_chart(
                        "ta_vs_mobility", "TA"),
                        config={"displayModeBar": False}),
                ]),
            ]),
            html.Div(className="chart-grid-1", children=[
                html.Div(className="chart-card", children=[
                    html.H3("TA x Inc Group", className="chart-title"),
                    html.P("Which Inc groups carry TA systems",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_feature_inc_chart(
                        "ta_vs_inc", "TA", "#e67e22"),
                        config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 7. Quaternary Ammonium Compounds ---
        html.Div(className="correlation-section", children=[
            html.H3(
                f"7. QAC Resistance ({correlations.get('qac_total', 0):,} "
                f"plasmids with QAC genes)",
                className="correlation-heading",
            ),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("QAC Resistance Genes", className="chart-title"),
                    html.P("Quaternary ammonium compound efflux genes",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_gene_frequency_chart(
                        "qac_gene_counts", "QAC", "#1abc9c"),
                        config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("QAC x Mobility", className="chart-title"),
                    html.P("Transfer potential of QAC-resistant plasmids",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_feature_mobility_chart(
                        "qac_vs_mobility", "QAC"),
                        config={"displayModeBar": False}),
                ]),
            ]),
            html.Div(className="chart-grid-1", children=[
                html.Div(className="chart-card", children=[
                    html.H3("QAC x Inc Group", className="chart-title"),
                    html.P("Which Inc groups carry QAC resistance",
                           className="chart-subtitle"),
                    dcc.Graph(figure=_make_feature_inc_chart(
                        "qac_vs_inc", "QAC", "#1abc9c"),
                        config={"displayModeBar": False}),
                ]),
            ]),
        ]),
    ])


def geography_tab():
    return html.Div(className="tab-content", children=[
        html.Div(className="section-header", children=[
            html.H2("Geographic Distribution", className="section-title"),
            html.P(f"{db.geo_plasmid_count():,} geolocated plasmids from PLSDB "
                   f"across {db.geo_country_count():,} countries and territories",
                   className="chart-subtitle"),
        ]),

        # --- 1. Global map ---
        html.Div(className="correlation-section", children=[
            html.H3("1. Global Plasmid Map by Mobility",
                     className="correlation-heading"),
            html.Div(className="chart-card", children=[
                html.P("Each dot is a sampling location, coloured by predicted "
                       "mobility; the more plasmids come from it, the larger the "
                       "dot. Records that name only a country share one point in "
                       "that country, which is why some dots are large. Hover to "
                       "see the place, the number of plasmids and their most "
                       "frequent replicons.",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_global_map(),
                          config={"scrollZoom": True}),
            ]),
        ]),

        # --- 2. Country comparison ---
        html.Div(className="correlation-section", children=[
            html.H3("2. Country Comparison",
                     className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Mobility by Country (Top 20)",
                             className="chart-title"),
                    html.P("Conjugative, mobilizable, and non-mobilizable "
                           "plasmid counts per country",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_country_mobility_chart(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Inc Groups by Country",
                             className="chart-title"),
                    html.P("Incompatibility group distribution across "
                           "top reporting countries",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_country_inc_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 3. Temporal animations ---
        html.Div(className="correlation-section", children=[
            html.H3("3. Temporal Spread Animations",
                     className="correlation-heading"),
            html.Div(className="chart-card", children=[
                html.H3("All Plasmids", className="chart-title"),
                html.P("Cumulative plasmid reports per country (2000-2024). "
                       "Press play to watch the global spread.",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_temporal_animation(),
                          config={"scrollZoom": True}),
            ]),
            html.Div(className="chart-grid-2", style={"marginTop": "16px"}, children=[
                html.Div(className="chart-card", children=[
                    html.H3("Inc Group Spread", className="chart-title"),
                    html.P("Select an Inc group to see its temporal spread",
                           className="chart-subtitle"),
                    dcc.Dropdown(
                        id="geo-inc-dropdown",
                        options=[{"label": g, "value": g}
                                 for g in list(mob_typing["rep_types"].keys())[:15]],
                        value="IncFIB",
                        className="filter-input",
                        style={"width": "200px", "marginBottom": "10px"},
                    ),
                    dcc.Loading(html.Div(id="geo-inc-animation")),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Mobility Type Spread", className="chart-title"),
                    html.P("Select a mobility type to see its temporal spread",
                           className="chart-subtitle"),
                    dcc.Dropdown(
                        id="geo-mob-dropdown",
                        options=[{"label": m.capitalize(), "value": m}
                                 for m in ["conjugative", "mobilizable", "non-mobilizable"]],
                        value="conjugative",
                        className="filter-input",
                        style={"width": "200px", "marginBottom": "10px"},
                    ),
                    dcc.Loading(html.Div(id="geo-mob-animation")),
                ]),
            ]),
        ]),

        # --- 4. Host / Source correlations ---
        html.Div(className="correlation-section", children=[
            html.H3("4. Plasmid Host & Source",
                     className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Host / Source Distribution", className="chart-title"),
                    html.P("Classification: Human, Animal, Soil, Water, Food, Environment",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_host_distribution_chart(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Mobility by Host", className="chart-title"),
                    html.P("Transfer potential varies significantly by source",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_host_mobility_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Inc Groups by Host", className="chart-title"),
                    html.P("Which replicon types dominate in each host category",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_host_inc_heatmap(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("AMR Drug Classes by Host", className="chart-title"),
                    html.P("Resistance profiles differ between human, animal, "
                           "and environmental sources",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_host_amr_heatmap(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),
    ])


# ── pling clusters (Analytics) ──────────────────────────────────────
# Seven hues in a fixed order whose neighbours stay apart for colour-blind
# readers (checked for the white card); the remaining genera share a grey.
PLING_GENUS_COLORS = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac",
                      "#008a17", "#6a4ce2"]
PLING_OTHER_GENERA = "#a8adb3"
PLING_CLUSTERED, PLING_HUB, PLING_NO_DATA = COLORS["accent"], "#f47230", "#b8bec6"
# Three hues that stay apart in every pairing, as bubbles can touch any other
# bubble.  Green and orange are the dashboard's colours for these two classes.
PLING_MOBILITY_COLORS = {"conjugative": "#00b894", "mobilizable": "#257de0",
                         "non-mobilizable": "#f47230"}
PLING_TOP = 25          # subcommunities drawn as bars
PLING_TABLE_MIN = 20    # smallest subcommunity in the bubble chart and the table
PLING_NAMED = 8         # largest bubbles that get their name, where it fits


def _pling_group_name(group):
    return (f"{group['community']}/{group['subcommunity']} · "
            f"{group['replicon'] or 'no replicon typed'}")


def make_pling_bubble_chart(summary, named=PLING_NAMED):
    """Every pling subcommunity of the summary as one bubble.

    Across: median length of its plasmids (log scale).  Up: share of them
    with an antimicrobial resistance gene.  Area: number of plasmids.
    Colour: predominant mobility class.  The largest bubbles are named by
    their most frequent replicon when the name does not run into another.
    """
    groups = [g for g in summary["groups"] if g["median_length"] > 0]
    if not groups:
        return go.Figure()
    # largest first, so that a small bubble is drawn on top of a large one
    groups = sorted(groups, key=lambda g: -g["plasmids"])
    lengths = [g["median_length"] for g in groups]
    x_range = [math.log10(min(lengths) / 1.7), math.log10(max(lengths) * 1.7)]
    y_range = [-9, 109]
    biggest = groups[0]["plasmids"]
    diameter_max = 72

    fig = go.Figure(go.Scatter(
        x=lengths, y=[g["amr_share"] for g in groups], mode="markers",
        showlegend=False,
        marker=dict(
            size=[g["plasmids"] for g in groups], sizemode="area",
            sizeref=2.0 * biggest / diameter_max ** 2, sizemin=4,
            color=[PLING_MOBILITY_COLORS.get(g["mobility"], PLING_OTHER_GENERA)
                   for g in groups],
            opacity=0.78, line=dict(color=COLORS["card"], width=1.5)),
        customdata=[[_pling_group_name(g), g["plasmids"], g["mobility"],
                     g["mobility_share"], g["species"], g["species_share"],
                     g["n_genera"]] for g in groups],
        hovertemplate=(
            "%{customdata[0]}<br><b>%{customdata[1]:,} plasmids</b>"
            "<br>Median length: %{x:,} bp"
            "<br>With an antimicrobial resistance gene: %{y:.0f}%"
            "<br>Mobility: %{customdata[2]} (%{customdata[3]:.0f}%)"
            "<br>Species: %{customdata[4]} (%{customdata[5]:.0f}%)"
            "<br>Host genera: %{customdata[6]}<extra></extra>"),
    ))
    present = {g["mobility"] for g in groups}
    keys = [(name.capitalize(), color) for name, color in PLING_MOBILITY_COLORS.items()
            if name in present]
    if present - set(PLING_MOBILITY_COLORS):
        keys.append(("Not predicted", PLING_OTHER_GENERA))
    for name, color in keys:  # the legend: the bubbles are one trace
        fig.add_scatter(x=[None], y=[None], mode="markers", name=name,
                        marker=dict(size=11, color=color), hoverinfo="skip")

    # Names for the largest bubbles, each replicon once.  Places are worked
    # out for a plot of 720 x 380 px, the smallest the chart is shown at (a
    # wider plot only moves the bubbles further apart).  A name sits next to
    # its bubble or, where that is crowded, further out at the end of a thin
    # line; it never covers another name or a sizeable bubble.  With no free
    # place the name is left to the hover text.
    plot_w, plot_h = 720.0, 380.0

    def pixels(g):
        px = (math.log10(g["median_length"]) - x_range[0]) / (x_range[1] - x_range[0]) * plot_w
        py = (y_range[1] - g["amr_share"]) / (y_range[1] - y_range[0]) * plot_h
        return px, py, diameter_max / 2 * math.sqrt(g["plasmids"] / biggest)

    def apart(a, b):
        return a[2] < b[0] or a[0] > b[2] or a[3] < b[1] or a[1] > b[3]

    sizeable = [(g, pixels(g)) for g in groups[:60]]
    sizeable = [(g, (px - r, py - r, px + r, py + r)) for g, (px, py, r) in sizeable if r >= 7]
    directions = [(0, -1), (0, 1), (1, 0), (-1, 0),
                  (0.7, -0.7), (-0.7, -0.7), (0.7, 0.7), (-0.7, 0.7)]
    taken, used = [], set()
    for g in groups[:named + 4]:
        text = g["replicon"]
        if not text or text in used or len(used) >= named:
            continue
        px, py, radius = pixels(g)
        half_w, half_h = 3.3 * len(text) + 5, 8
        places = [(ux * (radius + gap + abs(ux) * half_w), uy * (radius + gap + half_h))
                  for gap in (4, 22, 42, 64) for ux, uy in directions]
        for dx, dy in places:
            box = (px + dx - half_w, py + dy - half_h, px + dx + half_w, py + dy + half_h)
            if (box[0] >= 0 and box[2] <= plot_w and box[1] >= 0 and box[3] <= plot_h
                    and all(apart(box, b) for b in taken)
                    and all(apart(box, b) for other, b in sizeable if other is not g)):
                taken.append(box)
                used.add(text)
                fig.add_annotation(
                    x=math.log10(g["median_length"]), y=g["amr_share"], text=text,
                    ax=dx, ay=dy, showarrow=True, arrowhead=0, arrowwidth=1,
                    arrowcolor="#94a3b8", standoff=radius + 1,
                    font=dict(size=11, color=COLORS["text"]),
                    bgcolor="rgba(255,255,255,0.8)", borderpad=1)
                break

    ticks = [v for v in (300, 1e3, 3e3, 1e4, 3e4, 1e5, 3e5, 1e6, 3e6)
             if x_range[0] <= math.log10(v) <= x_range[1]]
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        height=480, margin=dict(t=10, b=10, l=10, r=20), hovermode="closest",
        hoverlabel=dict(bgcolor="#ffffff", font_size=12),
        legend=dict(orientation="h", yanchor="bottom", y=1.0, x=0,
                    title_text="Predominant mobility", itemclick=False,
                    itemdoubleclick=False, font=dict(color=COLORS["text_muted"])),
        xaxis=dict(title="Median plasmid length", type="log", range=x_range,
                   tickvals=ticks,
                   ticktext=[f"{v / 1000:g} kb" if v < 1e6 else f"{v / 1e6:g} Mb"
                             for v in ticks],
                   gridcolor="#eee9e1", zeroline=False,
                   tickfont=dict(color=COLORS["text_muted"])),
        yaxis=dict(title="Plasmids with an antimicrobial resistance gene",
                   range=y_range, tickvals=[0, 25, 50, 75, 100], ticksuffix="%",
                   gridcolor="#eee9e1", zeroline=False,
                   tickfont=dict(color=COLORS["text_muted"])),
    )
    return fig


def make_pling_subcommunity_chart(summary, top=PLING_TOP):
    """The largest pling subcommunities, each bar split by host genus.

    Genera keep their colour whatever ``top`` is: the seven with the most
    clustered plasmids overall take the seven hues, in that order.
    """
    groups = summary["groups"][:top]
    if not groups:
        return go.Figure()
    genera = summary["genera"][:len(PLING_GENUS_COLORS)]
    labels = [_pling_group_name(g) for g in groups]

    fig = go.Figure()
    # no mark of its own: heads the hover box with what the group has in common
    fig.add_bar(
        y=labels, x=[0] * len(groups), orientation="h", showlegend=False,
        marker_color="rgba(0,0,0,0)",
        customdata=[[g["plasmids"], g["species"], g["species_share"],
                     g["replicon"] or "none typed", g["replicon_share"],
                     g["mobility"], g["mobility_share"], g["amr_share"],
                     g["median_length"], g["n_genera"]] for g in groups],
        hovertemplate=(
            "<b>%{customdata[0]:,} plasmids</b>, %{customdata[9]} host genera"
            "<br>Species: %{customdata[1]} (%{customdata[2]:.0f}%)"
            "<br>Replicon: %{customdata[3]} (%{customdata[4]:.0f}%)"
            "<br>Mobility: %{customdata[5]} (%{customdata[6]:.0f}%)"
            "<br>With an antimicrobial resistance gene: %{customdata[7]:.0f}%"
            "<br>Median length: %{customdata[8]:,} bp<extra></extra>"),
    )
    series = [(genus, color, [g["genera"].get(genus, 0) for g in groups])
              for genus, color in zip(genera, PLING_GENUS_COLORS)]
    series.append(("Other genera", PLING_OTHER_GENERA,
                   [g["plasmids"] - sum(g["genera"].get(x, 0) for x in genera)
                    for g in groups]))
    def share(count, total):
        """Whole percent, without calling a part of the group all or none of it."""
        pct = 100 * count / total
        if 0 < pct < 0.5:
            return "<1%"
        if 99.5 <= pct < 100:
            return ">99%"
        return f"{pct:.0f}%"

    for name, color, counts in series:
        fig.add_bar(
            y=labels, x=[c or None for c in counts], name=name, orientation="h",
            # a line in the card colour leaves a gap between the segments
            marker=dict(color=color, line=dict(color=COLORS["card"], width=1)),
            customdata=[share(c, g["plasmids"]) for c, g in zip(counts, groups)],
            hovertemplate="<b>%{x:,}</b> " + name + " (%{customdata})<extra></extra>",
        )
    fig.add_scatter(
        y=labels, x=[g["plasmids"] for g in groups], mode="text",
        text=[f"  {g['plasmids']:,}" for g in groups], textposition="middle right",
        textfont=dict(color=COLORS["text"], size=11), cliponaxis=False,
        hoverinfo="skip", showlegend=False,
    )
    fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        barmode="stack", bargap=0.38, barcornerradius=4, hovermode="y unified",
        height=90 + 27 * len(groups), margin=dict(t=10, b=10, l=10, r=30),
        legend=dict(orientation="h", yanchor="bottom", y=1.0, x=0,
                    title_text="Host genus", traceorder="normal",
                    font=dict(color=COLORS["text_muted"])),
        xaxis=dict(title="PLSDB plasmids", gridcolor="#eee9e1", zeroline=False,
                   range=[0, groups[0]["plasmids"] * 1.1],
                   tickfont=dict(color=COLORS["text_muted"])),
        yaxis=dict(title="", autorange="reversed", ticks="", automargin=True,
                   tickfont=dict(size=11), spikedash="solid", spikethickness=1,
                   spikecolor="#c2c2c2"),
    )
    return fig


def _pling_coverage(summary, ncbi_counted):
    """Two bars on one scale: what pling says about the PLSDB plasmids, and
    the NCBI plasmids, which it does not cover."""
    plsdb = summary["clustered"] + summary["hubs"] + summary["unassigned"]
    scale = max(plsdb, ncbi_counted, 1)

    def block(count, total, color, text_color, name, label=""):
        return html.Div(
            html.Span(label), className="coverage-block",
            title=f"{name}: {count:,} ({100 * count / max(total, 1):.1f}%)",
            style={"flex": f"{count} 1 0", "backgroundColor": color,
                   "color": text_color})

    def row(source, total, blocks, said):
        return [
            html.Div([source, html.Span(f"{total:,} plasmids")],
                     className="coverage-source"),
            html.Div(className="coverage-track", role="img",
                     style={"width": f"{100 * total / scale:.2f}%"},
                     children=[b for b in blocks if b is not None],
                     **{"aria-label": said}),
        ]

    in_sub = 100 * summary["clustered"] / max(plsdb, 1)
    rows = row(
        "PLSDB", plsdb,
        [block(summary["clustered"], plsdb, PLING_CLUSTERED, "#ffffff",
               "In a pling subcommunity",
               f"{summary['clustered']:,} in a subcommunity ({in_sub:.0f}%)"),
         block(summary["hubs"], plsdb, PLING_HUB, "#ffffff", "Hub plasmids")
         if summary["hubs"] else None,
         block(summary["unassigned"], plsdb, PLING_NO_DATA, "#0b0b0b",
               "No pling information") if summary["unassigned"] else None],
        f"PLSDB: {summary['clustered']:,} plasmids in a pling subcommunity, "
        f"{summary['hubs']:,} hub plasmids, {summary['unassigned']:,} without "
        f"pling information.")
    no_data = f"{summary['unassigned']:,} PLSDB"
    if ncbi_counted:
        rows += row(
            "NCBI", ncbi_counted,
            [block(ncbi_counted, ncbi_counted, PLING_NO_DATA, "#0b0b0b",
                   "No pling information", "not clustered by pling")],
            f"NCBI: none of the {ncbi_counted:,} plasmids has pling information.")
        no_data += f" + {ncbi_counted:,} NCBI"

    def key(color, text):
        return html.Span([html.I(style={"backgroundColor": color}), text])

    return html.Div([
        html.Div(rows, className="coverage-rows"),
        html.Div(className="coverage-legend", children=[
            key(PLING_CLUSTERED, f"In a pling subcommunity: {summary['clustered']:,}"),
            key(PLING_HUB, f"Hub plasmids, which pling sets aside: {summary['hubs']:,}"),
            key(PLING_NO_DATA, f"No pling information: {no_data}"),
        ]),
    ])


def _pling_table_rows(summary):
    return [{
        "Community": g["community"], "Subcommunity": g["subcommunity"],
        "Plasmids": g["plasmids"],
        "Most frequent species": g["species"],
        "Species (%)": round(g["species_share"]),
        "Most frequent replicon": g["replicon"] or "none typed",
        "Replicon (%)": round(g["replicon_share"]),
        "Predominant mobility": g["mobility"],
        "Mobility (%)": round(g["mobility_share"]),
        "With antimicrobial resistance gene (%)": round(g["amr_share"]),
        "Host genera": g["n_genera"],
        "Median length (bp)": g["median_length"],
    } for g in summary["groups"]]


def _build_pling_section():
    """pling clusters of the PLSDB plasmids: coverage, largest subcommunities
    and the table behind the chart.  Built with the Analytics tab, so again
    whenever the database changes: the summary is kept by db.pling_summary
    and the NCBI count is the one of the banner."""
    summary = db.pling_summary(PLING_TABLE_MIN)
    if not summary or not summary["clustered"]:
        return html.Div()  # pling table not loaded
    ncbi_counted = db.live_totals()["ncbi_extra"]
    cite = html.A("Frolova, Roberts & Iqbal, pling PLSDB clusters (Zenodo)",
                  href="https://doi.org/10.5281/zenodo.23336685", target="_blank",
                  style={"color": COLORS["accent"]})
    shown = summary["groups"][:PLING_TOP]
    shown_share = 100 * sum(g["plasmids"] for g in shown) / summary["clustered"]
    largest = summary["largest_community"]
    ncbi_note = (
        f" The {ncbi_counted:,} plasmids that PlasmidNet takes from NCBI were "
        "not clustered, so none of them appears in this section."
        if ncbi_counted else "")
    return html.Div(className="correlation-section", children=[
        html.H3("pling Plasmid Clusters (PLSDB plasmids only)",
                className="correlation-heading"),
        html.Div(className="chart-card", children=[
            html.H3("What pling Covers", className="chart-title"),
            html.P(["pling groups plasmids by the rearrangements and indels "
                    "that separate them: plasmids that share sequence form a "
                    "community, and those with nearly the same structure a "
                    "subcommunity. Source: ", cite, "."],
                   className="chart-subtitle"),
            html.P([html.B("The clusters were computed for PLSDB only."), ncbi_note],
                   className="chart-subtitle"),
            _pling_coverage(summary, ncbi_counted),
            html.P(f"{summary['subcommunities']:,} subcommunities in "
                   f"{summary['communities']:,} communities. Community "
                   f"{largest['community']} alone holds {largest['plasmids']:,} "
                   f"plasmids in {largest['subcommunities']:,} subcommunities, "
                   f"and {summary['single_plasmid_subcommunities']:,} "
                   "subcommunities hold a single plasmid.",
                   className="chart-subtitle", style={"marginTop": "10px"}),
        ]),
        html.Div(className="chart-card", children=[
            html.H3("pling Subcommunities at a Glance", className="chart-title"),
            html.P(f"One bubble for each of the {len(summary['groups']):,} "
                   f"subcommunities with {PLING_TABLE_MIN} or more PLSDB "
                   "plasmids; the larger the bubble, the more plasmids (the "
                   f"largest holds {summary['groups'][0]['plasmids']:,}). From "
                   "left to right the plasmids get longer, and from bottom to "
                   "top more of them carry an antimicrobial resistance gene. "
                   "The colour is the mobility class most of them have. "
                   "Large groups are named by their most frequent replicon "
                   "where there is room; point at a bubble for its details. "
                   "NCBI plasmids are not included.",
                   className="chart-subtitle"),
            html.Div(style={"overflowX": "auto"}, children=dcc.Graph(
                figure=make_pling_bubble_chart(summary),
                config={"displayModeBar": False}, style={"minWidth": "820px"})),
        ]),
        html.Div(className="chart-card", children=[
            html.H3("Largest pling Subcommunities and Their Hosts",
                    className="chart-title"),
            html.P(f"The {len(shown)} largest subcommunities, which hold "
                   f"{shown_share:.0f}% of the clustered PLSDB plasmids. Each "
                   "bar is one group of structurally similar plasmids, named "
                   "community/subcommunity with its most frequent replicon, "
                   "and split by host genus: a bar of several colours is a "
                   "plasmid found across genera. NCBI plasmids are not "
                   "included.",
                   className="chart-subtitle"),
            # on a narrow screen the chart keeps its width and scrolls sideways,
            # so the labels do not squeeze the bars
            html.Div(style={"overflowX": "auto"}, children=dcc.Graph(
                figure=make_pling_subcommunity_chart(summary),
                config={"displayModeBar": False}, style={"minWidth": "640px"})),
            html.H4(f"Subcommunities with {PLING_TABLE_MIN} or more plasmids",
                    className="chart-title", style={"marginTop": "18px"}),
            html.P("The figures behind the two charts. Shares are "
                   "percentages of the plasmids of the subcommunity; resistance "
                   "counts antimicrobial classes only, not metals or biocides. "
                   "The members of a subcommunity are listed in the Viewer and "
                   "by /api/pling.",
                   className="chart-subtitle"),
            _data_table(_pling_table_rows(summary), page_size=10),
        ]),
    ])


def analytics_tab():
    return html.Div(className="tab-content", children=[
        html.Div(className="section-header", children=[
            html.H2("Statistical Analytics", className="section-title"),
            html.P("Confound decomposition: are regional mobility differences "
                   "biological or sampling bias?",
                   className="chart-subtitle"),
        ]),

        # --- 0. UMAP Clustering ---
        html.Div(className="correlation-section", children=[
            html.H3("Plasmid Feature Space (UMAP)", className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("Coloured by Mobility", className="chart-title"),
                    html.P("15,000 plasmids embedded in 2D by Inc group, genus, "
                           "host, length, GC. Clusters = natural plasmid ecotypes.",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_umap_chart("mobility"),
                              config={"scrollZoom": True}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Coloured by Host Genus", className="chart-title"),
                    html.P("Same embedding coloured by bacterial genus. "
                           "Species-specific clusters reveal host-plasmid associations.",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_umap_chart("genus"),
                              config={"scrollZoom": True}),
                ]),
            ]),
        ]),

        # --- pling clusters (PLSDB only) ---
        _build_pling_section(),

        # --- 1. Matched comparison ---
        html.Div(className="correlation-section", children=[
            html.H3("1. Matched Comparison (Species-Controlled)",
                     className="correlation-heading"),
            html.Div(className="chart-card", children=[
                html.H3("Conjugative % by Species x Country", className="chart-title"),
                html.P("Each cell shows the conjugative fraction for a single species "
                       "in a single country. Green = more conjugative, red = less. "
                       "If regional differences persist within the same species, "
                       "the effect is not purely a species-composition artifact.",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_matched_comparison(),
                          config={"displayModeBar": False}),
            ]),
        ]),

        # --- 2. Rarefaction ---
        html.Div(className="correlation-section", children=[
            html.H3("2. Rarefaction Analysis (Sample Size Effect)",
                     className="correlation-heading"),
            html.Div(className="chart-card", children=[
                html.H3("Conjugative Fraction vs Sample Size",
                         className="chart-title"),
                html.P("Each country is subsampled to equal n (50x bootstrap). "
                       "Error bars show standard deviation. If curves converge, "
                       "the differences are real. If they diverge, they may be noise. "
                       "Wide error bars at small n indicate insufficient data.",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_rarefaction_chart(),
                          config={"displayModeBar": False}),
            ]),
        ]),

        # --- 3. XGBoost + SHAP Feature Importance ---
        html.Div(className="correlation-section", children=[
            html.H3("3. XGBoost + SHAP Feature Importance",
                     className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("SHAP Values (XGBoost)", className="chart-title"),
                    html.P("XGBoost trained on 57K plasmids. SHAP values show "
                           "each feature's contribution to the mobility prediction.",
                           className="chart-subtitle"),
                    html.P(f"Model accuracy: {_shap_acc}%",
                           className="chart-subtitle",
                           style={"fontWeight": "600", "color": COLORS["accent"]}),
                    dcc.Graph(figure=_shap_fig,
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Random Forest Importance", className="chart-title"),
                    html.P("Gini importance from a separate Random Forest model "
                           "for comparison with SHAP.",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_feature_importance_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 4. Temporal Trends ---
        html.Div(className="correlation-section", children=[
            html.H3("4. Temporal Trends (2010-2024)",
                     className="correlation-heading"),
            html.Div(className="chart-grid-2", children=[
                html.Div(className="chart-card", children=[
                    html.H3("AMR Drug Class Prevalence Over Time",
                             className="chart-title"),
                    html.P("Percentage of plasmids carrying each resistance class "
                           "per year. Rising trends suggest increasing selective pressure.",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_temporal_trends_chart(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("Inc Group Prevalence Over Time",
                             className="chart-title"),
                    html.P("Percentage of plasmids with each Inc group per year. "
                           "Shifts indicate changing plasmid populations.",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_inc_trends_chart(),
                              config={"displayModeBar": False}),
                ]),
            ]),
        ]),

        # --- 5. Simpson's paradox ---
        html.Div(className="correlation-section", children=[
            html.H3("5. Simpson's Paradox Detector",
                     className="correlation-heading"),
            html.Div(className="chart-card", children=[
                html.H3("Inc Groups Where Overall Trend Reverses by Species",
                         className="chart-title"),
                html.P("Cases where an Inc group appears mostly conjugative overall, "
                       "but is mostly non-mobilizable within individual species "
                       "(or vice versa). This reveals confounding by species composition.",
                       className="chart-subtitle"),
                make_simpson_paradox_table(),
            ]),
        ]),

        # --- 6. AMR Co-occurrence Network ---
        html.Div(className="correlation-section", children=[
            html.H3("6. AMR Gene Co-occurrence Network",
                     className="correlation-heading"),
            html.Div(className="chart-card", children=[
                html.H3("Which Resistance Genes Travel Together",
                         className="chart-title"),
                html.P("Heatmap showing AMR genes co-occurring on the same plasmid "
                       "(min 100 co-occurrences). Hot spots reveal "
                       "multi-drug resistance cassettes.",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_amr_cooccurrence_chart(),
                          config={"displayModeBar": False}),
            ]),
        ]),

        # --- 7. Integron & Gene Cassette Analysis ---
        _build_integron_section(),

        # --- 8. Co-mobilization Analysis ---
        _build_comob_section(),

        # --- 9. Retro-mobilization & HGT Routes ---
        _build_retromob_section(),

        # --- 10. KPC Transposon Context ---
        _build_kpc_section(),

        # --- 11. Integron ML + Transposon-AMR ---
        _build_integron_ml_section(),
    ])


def is_families_tab():
    return html.Div(className="tab-content", children=[
        html.Div(className="section-header", children=[
            html.H2("IS Elements & Transposon Families", className="section-title"),
            html.P("Distribution of insertion sequences and transposons across "
                   "438,616 PGAP annotations from 72,556 PLSDB plasmids",
                   className="chart-subtitle"),
        ]),

        # Row 1: Family distribution + Mobility
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("IS Family Distribution", className="chart-title"),
                html.P("Top 15 IS element and transposon families by annotation count",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_is_family_chart(),
                          config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("IS Families by Mobility", className="chart-title"),
                html.P("Which IS families are enriched in conjugative vs "
                       "non-mobilizable plasmids",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_is_mobility_chart(),
                          config={"displayModeBar": False}),
            ]),
        ]),

        # Row 2: IS x Inc heatmap
        html.Div(className="chart-grid-1", children=[
            html.Div(className="chart-card", children=[
                html.H3("IS Families by Inc Group", className="chart-title"),
                html.P("Which IS element families dominate in each "
                       "incompatibility group. Different plasmid backbones "
                       "harbour distinct mobile element repertoires.",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_is_inc_heatmap(),
                          config={"displayModeBar": False}),
            ]),
        ]),
    ])


def api_explorer_tab():
    return html.Div(className="tab-content", children=[
        html.Div(className="section-header", children=[
            html.H2("API Explorer", className="section-title"),
            html.P("Interactive access to the PlasmidNet REST API. "
                   "Full docs at /api/ endpoint.",
                   className="chart-subtitle"),
        ]),
        html.Div(className="chart-card", children=[
            html.H3("Query the Database", className="chart-title"),
            html.Div(className="filter-row", children=[
                html.Div([
                    html.Label("Endpoint", className="filter-label"),
                    dcc.Dropdown(
                        id="api-endpoint",
                        options=[
                            {"label": "Search plasmids", "value": "search"},
                            {"label": "AMR by gene", "value": "amr"},
                            {"label": "AMR by drug class", "value": "amr_class"},
                            {"label": "Typing by Inc group", "value": "typing"},
                            {"label": "Taxonomy by genus", "value": "taxonomy"},
                            {"label": "Plasmid details", "value": "plasmid"},
                            {"label": "Database stats", "value": "stats"},
                        ],
                        value="search",
                        style={"width": "250px"},
                    ),
                ]),
                html.Div([
                    html.Label("Query", className="filter-label"),
                    dcc.Input(
                        id="api-query", type="text",
                        placeholder="e.g., KPC, Klebsiella, IncFIB...",
                        className="filter-input",
                        style={"width": "300px"},
                    ),
                ]),
                html.Button("Run", id="api-run-btn", className="btn-primary"),
            ]),
            html.P(id="api-url-display", className="chart-subtitle",
                   style={"marginTop": "8px", "fontFamily": "monospace"}),
        ]),
        dcc.Loading(
            type="circle", color=COLORS["accent"],
            children=html.Div(id="api-results"),
        ),
    ])


FOOTER = html.Div(className="footer", children=[
    html.P([
        "Copyright © 2026 PlasmidNet. All rights reserved. | ",
        html.A("", href="https://github.com/lcerdeira/plasmidnet",
               target="_blank"),
        " | Built with ",
        html.A("Dash", href="https://dash.plotly.com/", target="_blank"),
        " & ",
        html.A("Plotly", href="https://plotly.com/", target="_blank"),
    ]),
])

DOWNLOAD_BAR = html.Div(className="download-bar", children=[
    html.Div(className="download-bar-inner", children=[
        html.Span("Export Data:", className="download-label"),
        dcc.Dropdown(
            id="download-dataset",
            options=[{"label": label, "value": key}
                     for key, (label, _) in db.EXPORT_QUERIES.items()],
            value=None,
            placeholder="Select dataset...",
            className="download-dropdown",
            style={"width": "250px"},
        ),
        html.Button("Download CSV", id="download-btn", className="btn-secondary",
                     style={"marginLeft": "8px"}),
        dcc.Download(id="download-csv"),
    ]),
])

def serve_layout():
    return html.Div(className="app-container", children=[
        HEADER,
        html.Div(className="main-content", children=[
            stats_row(),
            TABS,
            html.Div(id="tab-content"),
        ]),
        DOWNLOAD_BAR,
        FOOTER,
    ])


app.layout = serve_layout


# ---------------------------------------------------------------------------
# Callbacks
# ---------------------------------------------------------------------------

# Tabs that show the same thing to every visitor. Building one (queries,
# figures) and turning it into JSON takes from 0.1 s to over 1 s, so each is
# built once and kept until the database changes. Viewer and API are cheap
# and are built on every visit.
KEPT_TABS = {
    "overview": overview_tab,
    "taxonomy": taxonomy_tab,
    "amr": amr_tab,
    "mobility": mobility_tab,
    "correlations": correlations_tab,
    "geography": geography_tab,
    "analytics": analytics_tab,
}
_kept_tabs = {}      # tab -> (db.data_version() when built, content as plain JSON data)
_kept_tab_locks = {tab: _threading.Lock() for tab in KEPT_TABS}


def _kept_tab(tab):
    """Content of a tab as plain lists and dicts, built at most once per
    state of the database.

    Dash sends plain data as it is, where components and figures have to be
    converted on every request (the larger part of the time for big tabs).
    """
    version = db.data_version()
    kept = _kept_tabs.get(tab)
    if kept and kept[0] == version:
        return kept[1]
    with _kept_tab_locks[tab]:
        kept = _kept_tabs.get(tab)
        if kept and kept[0] == version:      # built while this request waited
            return kept[1]
        content = _json.loads(_to_json_plotly(KEPT_TABS[tab]()))
        _kept_tabs[tab] = (version, content)
        return content


@callback(Output("tab-content", "children"), Input("main-tabs", "value"))
def render_tab(tab):
    if tab in KEPT_TABS:
        return _kept_tab(tab)
    if tab == "viewer":
        return viewer_tab()
    if tab == "api_explorer":
        return api_explorer_tab()
    return _kept_tab("overview")


# ── Viewer sub-tabs ─────────────────────────────────────────────────────

@callback(
    [Output(f"viewer-pane-{pane}", "style") for pane in VIEWER_PANES],
    Input("viewer-subtabs", "value"),
)
def toggle_viewer_pane(selected):
    return [{"marginTop": "16px", "display": "block" if pane == selected else "none"}
            for pane in VIEWER_PANES]


# ── Compare: inputs ─────────────────────────────────────────────────────

def _decode_upload(contents):
    import base64 as b64
    _, content_string = contents.split(",", 1)
    text = b64.b64decode(content_string).decode("utf-8", errors="ignore")
    return text.replace("\r\n", "\n").replace("\r", "\n")  # Windows / old Mac files


def _looks_like_genbank(text):
    return text.lstrip().startswith("LOCUS")


def _records_from_upload(text, filename):
    """Parse an uploaded FASTA or GenBank file.

    Returns (records, problems): records are dicts with name, sequence,
    features (CDS list, empty for FASTA) and circular (None for FASTA, which
    does not record it); problems are messages for the user.
    """
    stem = filename.rsplit(".", 1)[0] if filename else "uploaded"
    records, problems = [], []
    if _looks_like_genbank(text):
        for k, rec in enumerate(split_genbank_records(text), 1):
            parsed = parse_genbank_text(rec)
            if not parsed:
                problems.append(f"{filename}: record {k} could not be read "
                                f"(its LOCUS line gives no length).")
                continue
            name = parsed["metadata"].get("accession") or f"{stem}_{k}"
            if not parsed["sequence"]:
                problems.append(
                    f"{filename}: record {name} has no sequence. Export the "
                    f"file as \"GenBank (full)\" so that it includes the ORIGIN "
                    f"section.")
                continue
            records.append({"name": name, "sequence": parsed["sequence"],
                            "features": parsed["features"],
                            "circular": parsed["metadata"].get("topology") == "circular"})
    else:
        for name, seq in _parse_multi_fasta(text):
            # FASTA does not say whether the sequence is circular
            records.append({"name": stem if name in ("", "uploaded") else name,
                            "sequence": seq, "features": [], "circular": None})
    return records, problems


@callback(
    Output("compare-upload-list", "children"),
    Input("compare-upload", "filename"),
)
def show_compare_uploads(filenames):
    if not filenames:
        return ""
    if not isinstance(filenames, list):
        filenames = [filenames]
    return "Uploaded: " + ", ".join(filenames)


# Finished comparisons, kept in memory so the reference of the circular plot
# can be changed and the sequences downloaded without re-running BLAST.
import collections as _collections
import uuid as _uuid

_COMPARE_CACHE = _collections.OrderedDict()
_COMPARE_CACHE_SIZE = 12


def _remember_comparison(result):
    token = _uuid.uuid4().hex
    _COMPARE_CACHE[token] = result
    while len(_COMPARE_CACHE) > _COMPARE_CACHE_SIZE:
        _COMPARE_CACHE.popitem(last=False)
    return token


def _gene_legend(genes):
    present = {g["_cat"] for g in genes}
    return [(label, color) for cat, label, color in GENE_CATEGORIES if cat in present]


def _circular_image(result, reference):
    return plasmid_compare.circular_plot(
        result["sequences"], result["names"], result["hsps"], result["genes"],
        reference=reference, ring_order=result["order"],
        gene_legend=_gene_legend(result["genes"][reference]),
    )


@server.route("/download/compare/<token>/<int:idx>.<fmt>")
def download_compared_plasmid(token, idx, fmt):
    from flask import Response, abort
    result = _COMPARE_CACHE.get(token)
    if not result or not 0 <= idx < len(result["names"]) or fmt not in ("fasta", "gbk"):
        abort(404, "This comparison is no longer in memory. Run it again to "
                   "download the files.")
    name, seq = result["names"][idx], result["sequences"][idx]
    if fmt == "fasta":
        body = plasmid_compare.export_fasta(name, seq)
    else:
        body = plasmid_compare.export_genbank(name, seq, result["genes"][idx])
    safe = "".join(c if c.isalnum() or c in "._-" else "_" for c in name)
    return Response(body, mimetype="text/plain", headers={
        "Content-Disposition": f'attachment; filename="{safe}.{fmt}"'})


# ── Compare: run ────────────────────────────────────────────────────────

@callback(
    Output("compare-results", "children"),
    Input("compare-btn", "n_clicks"),
    State("compare-accessions", "value"),
    State("compare-upload", "contents"),
    State("compare-upload", "filename"),
    State("compare-order", "value"),
    State("compare-options", "value"),
    prevent_initial_call=True,
)
def run_comparison(n_clicks, accessions_text, upload_contents, upload_filenames,
                   order_mode, options):
    options = options or []
    def message(text, cls="text-muted"):
        return html.P(text, className=cls, style={"marginTop": "12px"})

    accessions = []
    for line in (accessions_text or "").replace(",", "\n").split("\n"):
        acc = line.strip()
        if acc and acc not in accessions:
            accessions.append(acc)

    uploaded, problems = [], []
    if upload_contents:
        if not isinstance(upload_contents, list):
            upload_contents, upload_filenames = [upload_contents], [upload_filenames]
        for content, fname in zip(upload_contents, upload_filenames):
            records, issues = _records_from_upload(_decode_upload(content), fname)
            uploaded.extend(records)
            problems.extend(issues)

    total = len(accessions) + len(uploaded)
    if total < 2:
        return html.Div([message(p, "text-danger") for p in problems] + [
            message("Provide at least 2 plasmids (accessions and/or uploads).")])
    if total > plasmid_compare.MAX_PLASMIDS:
        return message(f"{total} plasmids given; the maximum is "
                       f"{plasmid_compare.MAX_PLASMIDS}.")

    names, sequences, features, circular = [], [], [], []
    for acc in accessions:
        gb_text = _fetch_genbank_text(acc)
        parsed = parse_genbank_text(gb_text) if gb_text else None
        if not parsed:
            return message(f"Could not fetch {acc} from NCBI.", "text-danger")
        if len(parsed["sequence"]) < 100:
            return message(f"{acc}: NCBI returned no sequence for this record.",
                           "text-danger")
        names.append(acc)
        sequences.append(parsed["sequence"])
        features.append(parsed["features"])
        circular.append(parsed["metadata"].get("topology") == "circular")
    for rec in uploaded:
        if len(rec["sequence"]) < 100:
            problems.append(f"{rec['name']}: sequence shorter than 100 bp, skipped.")
            continue
        name, k = rec["name"], 2
        while name in names:  # names label tracks, rings and files: keep unique
            name, k = f"{rec['name']}_{k}", k + 1
        names.append(name)
        sequences.append(rec["sequence"])
        features.append(rec["features"])
        circular.append("fasta_circular" in options if rec["circular"] is None
                        else rec["circular"])

    n = len(sequences)
    if n < 2:
        return html.Div([message(p, "text-danger") for p in problems] + [
            message("Need at least 2 valid sequences.")])
    lengths = [len(s) for s in sequences]
    if sum(lengths) > 6_000_000:
        return message("These sequences total more than 6 Mb, which is too "
                       "much for an interactive comparison.", "text-danger")

    genes = [_annotate_genes(f) for f in features]
    hsps, status, detail = plasmid_compare.run_blast_all_vs_all(sequences, names)
    sim = plasmid_compare.similarity(hsps, lengths)
    clustering = plasmid_compare.cluster(sim["similarity"])
    order = clustering["order"] if order_mode == "cluster" and hsps else list(range(n))
    flips = plasmid_compare.auto_orient(order, hsps, n)
    shifts = (plasmid_compare.auto_rotate(order, hsps, lengths, flips, circular)
              if "rotate" in options else [0] * n)
    # pling is keyed by the PLSDB accession, which may be the RefSeq twin
    in_plsdb = {name: (db.find_in_plsdb(name) or (None,))[0] for name in names}
    by_plsdb_acc = db.pling_types([a for a in in_plsdb.values() if a])
    pling = {name: by_plsdb_acc[acc] for name, acc in in_plsdb.items()
             if acc in by_plsdb_acc}

    result = {"names": names, "sequences": sequences, "genes": genes,
              "hsps": hsps, "order": order}
    token = _remember_comparison(result)

    # ── BLAST status, first thing the user reads ───────────────────
    pairs = {(min(h["q"], h["s"]), max(h["q"], h["s"])) for h in hsps}
    if status == plasmid_compare.BLAST_MISSING:
        status_box = html.Div(className="notice notice-warning", children=[
            html.B("BLAST+ is not installed on this server. "),
            "No alignment could be computed, so the views below show the "
            "genes of each plasmid without homology. Install NCBI BLAST+ "
            "(the blastn program) on the server to enable the comparison.",
        ])
    elif status == plasmid_compare.BLAST_FAILED:
        status_box = html.Div(className="notice notice-warning", children=[
            html.B("BLASTn did not finish. "), detail or "Unknown error.",
        ])
    elif not hsps:
        status_box = html.Div(className="notice", children=[
            html.B("BLASTn ran and found no alignment "),
            "(e-value ≤ 1e-10) between these plasmids: they share no "
            "detectable nucleotide homology.",
        ])
    else:
        status_box = html.Div(className="notice notice-ok", children=[
            html.B(f"BLASTn: {len(hsps) // 2:,} alignments "),
            f"between {len(pairs)} of {n * (n - 1) // 2} plasmid pairs "
            f"(all-vs-all, e-value ≤ 1e-10).",
        ])

    badges = []
    for i in range(n):
        label = f"{names[i]}: {lengths[i]:,} bp, "
        label += f"{len(genes[i])} CDS" if genes[i] else "no annotation"
        if names[i] in pling:
            p = pling[names[i]]
            label += (" · pling hub" if p["is_hub"] else
                      f" · pling {p['community']}/{p['subcommunity']}")
        badges.append(html.Span(label, className="badge"))

    tab = dict(className="tab", selected_className="tab--selected")
    graph_config = {"scrollZoom": False, "displaylogo": False,
                    "toImageButtonOptions": {"format": "svg",
                                             "filename": "plasmid_comparison"}}

    # ── Linear ─────────────────────────────────────────────────────
    flipped = [names[i] for i in order if flips[i]]
    rotated = [names[i] for i in order if shifts[i]]
    changes = []
    if flipped:
        changes.append(f"shown reverse-complemented: {', '.join(flipped)}")
    if rotated:
        changes.append("circular plasmids drawn from a different first base: "
                       f"{', '.join(rotated)}")
    linear_children = [
        html.P(
            "Each track is one plasmid; arrows are genes, coloured by function. "
            "Ribbons join BLASTn matches between neighbouring tracks, darker "
            "with higher identity. Drag to zoom, double-click to reset.",
            className="chart-subtitle"),
        html.P(
            "So that neighbours line up, " + "; ".join(changes) + ". Positions "
            "in the hover text are those of the original sequence.",
            className="chart-subtitle") if changes else None,
        dcc.Graph(figure=make_comparison_linear(names, lengths, genes, hsps,
                                                order, flips, shifts),
                  config=graph_config),
    ]

    # ── Circular ───────────────────────────────────────────────────
    circular_children = [
        html.P("Reference-based ring plot: the circle is the reference "
               "plasmid, and each inner ring shows where another plasmid "
               "aligns to it, darker with higher identity.",
               className="chart-subtitle"),
        html.Div(className="filter-row", children=[
            html.Label("Reference plasmid", className="filter-label"),
            dcc.Dropdown(id="compare-ref-select", clearable=False, value=0,
                         options=[{"label": names[i], "value": i} for i in range(n)],
                         style={"width": "320px"}),
        ]),
        dcc.Store(id="compare-token", data=token),
        dcc.Loading(type="circle", color=COLORS["accent"], children=html.Img(
            id="compare-circular-img", src=_circular_image(result, 0),
            className="plasmid-map-img", style={"maxWidth": "900px"})),
    ]

    # ── Homology & clustering ──────────────────────────────────────
    n_clusters = len(set(clustering["labels"]))
    pair_rows = plasmid_compare.pair_table(lengths, names, sim)
    homology_children = [
        html.P(
            "Similarity is the share of the two plasmids that aligns "
            "(aligned bases of both over their summed length) multiplied by "
            "the identity of the aligned regions. Plasmids are clustered by "
            "average linkage; those joined at 80% similarity or more share a "
            f"cluster label (C1, C2, …). These {n} plasmids form "
            f"{n_clusters} cluster{'s' if n_clusters != 1 else ''}.",
            className="chart-subtitle"),
        dcc.Graph(figure=make_similarity_figure(names, sim, clustering),
                  config={"displayModeBar": False}),
        html.Table(className="analytics-table", children=[
            html.Thead(html.Tr([
                html.Th("Plasmid A"), html.Th("Plasmid B"), html.Th("Similarity"),
                html.Th("Identity"), html.Th("A aligned"), html.Th("B aligned"),
                html.Th("Alignments"),
            ])),
            html.Tbody([
                html.Tr([
                    html.Td(r["a"]), html.Td(r["b"]),
                    html.Td(f"{r['similarity'] * 100:.1f}%"),
                    html.Td(f"{r['identity']:.1f}%" if r["n_hsps"] else "–"),
                    html.Td(f"{r['cov_a'] * 100:.1f}%"),
                    html.Td(f"{r['cov_b'] * 100:.1f}%"),
                    html.Td(f"{r['n_hsps'] // 2:,}"),
                ]) for r in pair_rows
            ]),
        ]),
    ]
    if pling:
        homology_children.append(html.P([
            "pling assignment (community/subcommunity) of the plasmids that "
            "are in PLSDB: ",
            ", ".join(
                f"{name} = " + ("hub" if p["is_hub"] else
                                f"{p['community']}/{p['subcommunity']}")
                for name, p in pling.items()),
            ".",
        ], className="chart-subtitle", style={"marginTop": "12px"}))

    # ── Alignments ─────────────────────────────────────────────────
    top = sorted((h for h in hsps if h["q"] < h["s"]),
                 key=lambda h: -h["length"])[:200]
    alignment_children = [
        html.P(f"The {len(top)} longest of {len(hsps) // 2:,} alignments."
               if hsps else "No alignments.", className="chart-subtitle"),
        _data_table([{
            "Query": h["query"], "Subject": h["subject"],
            "Identity (%)": round(h["identity"], 2), "Length (bp)": h["length"],
            "Query start": h["q_start"], "Query end": h["q_end"],
            "Subject start": h["s_start"], "Subject end": h["s_end"],
            "Strand": "inverted" if h["inverted"] else "same",
            "E-value": f"{h['evalue']:.1e}", "Bit score": h["bitscore"],
        } for h in top], page_size=20) if top else None,
    ]

    # ── CDS ────────────────────────────────────────────────────────
    cds_rows = [{"Plasmid": names[i], **row}
                for i in range(n) for row in _cds_rows(genes[i])]
    cds_children = [
        html.P(f"{len(cds_rows):,} CDS in the {n} plasmids. Filter any column; "
               "\"Export\" saves the table as CSV.", className="chart-subtitle"),
        _data_table(cds_rows, page_size=25)
        if cds_rows else message("None of these plasmids carries an annotation "
                                 "(FASTA uploads have no genes)."),
    ]

    # ── Downloads ──────────────────────────────────────────────────
    link_style = {"fontSize": "0.8rem", "marginRight": "6px", "padding": "4px 12px"}
    download_children = [
        html.P("Each plasmid as FASTA or as GenBank with its CDS.",
               className="chart-subtitle"),
    ] + [
        html.Div(style={"marginTop": "8px"}, children=[
            html.Span(f"{names[i]}: ", style={"fontWeight": "600", "marginRight": "8px"}),
            html.A("FASTA", href=f"/download/compare/{token}/{i}.fasta",
                   className="btn-secondary", style=link_style),
            html.A("GenBank", href=f"/download/compare/{token}/{i}.gbk",
                   className="btn-secondary", style=link_style),
        ]) for i in range(n)
    ]

    def pane(children):
        return html.Div(children, style={"paddingTop": "16px"})

    return html.Div(className="chart-card", style={"marginTop": "16px"}, children=[
        status_box,
        *[message(p, "text-danger") for p in problems],
        html.Div(className="feature-badges", children=badges),
        dcc.Tabs(id="compare-result-tabs", value="linear", children=[
            dcc.Tab(label="Linear", value="linear", children=pane(linear_children), **tab),
            dcc.Tab(label="Circular", value="circular",
                    children=pane(circular_children), **tab),
            dcc.Tab(label="Homology & clustering", value="homology",
                    children=pane(homology_children), **tab),
            dcc.Tab(label="Alignments", value="alignments",
                    children=pane(alignment_children), **tab),
            dcc.Tab(label="CDS", value="cds", children=pane(cds_children), **tab),
            dcc.Tab(label="Download", value="download",
                    children=pane(download_children), **tab),
        ]),
    ])


@callback(
    Output("compare-circular-img", "src"),
    Input("compare-ref-select", "value"),
    State("compare-token", "data"),
    prevent_initial_call=True,
)
def change_circular_reference(reference, token):
    result = _COMPARE_CACHE.get(token)
    if result is None or reference is None:
        raise dash.exceptions.PreventUpdate
    return _circular_image(result, int(reference))


@callback(
    Output("api-results", "children"),
    Input("api-run-btn", "n_clicks"),
    State("api-endpoint", "value"),
    State("api-query", "value"),
    prevent_initial_call=True,
)
def run_api_query(n_clicks, endpoint, query):
    if not n_clicks:
        raise dash.exceptions.PreventUpdate

    query = (query or "").strip()
    endpoint_map = {
        "search": ("search", {"q": query}),
        "amr": ("amr", {"gene": query}),
        "amr_class": ("amr", {"class": query}),
        "typing": ("typing", {"inc": query}),
        "taxonomy": ("taxonomy", {"genus": query}),
        "plasmid": (f"plasmid/{query}", {}),
        "stats": ("stats", {}),
    }

    path, params = endpoint_map.get(endpoint, ("", {}))
    if not path:
        return html.P("Invalid endpoint.", className="text-danger")

    # Query the API internally
    import json as json_mod
    if endpoint == "plasmid":
        data = db.plasmid_summary(query)
        if not data:
            return html.P(f"Accession '{query}' not found.", className="text-danger")
    elif endpoint == "stats":
        data = db.overview_stats()
        data["mobility"] = db.mobility_distribution()
    elif endpoint == "search":
        rows = db.q("""
            SELECT n.NUCCORE_ACC, n.NUCCORE_Description, n.NUCCORE_Length,
                   t.TAXONOMY_genus
            FROM nuccore n
            LEFT JOIN taxonomy t ON n.TAXONOMY_UID = t.TAXONOMY_UID
            WHERE n.NUCCORE_ACC LIKE ? OR n.NUCCORE_Description LIKE ?
               OR t.TAXONOMY_genus LIKE ?
            LIMIT 50
        """, (f"%{query}%", f"%{query}%", f"%{query}%"))
        data = {"count": len(rows), "results": rows}
    elif endpoint == "amr":
        rows = db.q("SELECT NUCCORE_ACC, gene_symbol, drug_class FROM amr WHERE gene_symbol LIKE ? LIMIT 50",
                    (f"%{query}%",))
        data = {"count": len(rows), "results": rows}
    elif endpoint == "amr_class":
        rows = db.q("SELECT NUCCORE_ACC, gene_symbol, drug_class FROM amr WHERE UPPER(drug_class) LIKE ? LIMIT 50",
                    (f"%{query.upper()}%",))
        data = {"count": len(rows), "results": rows}
    elif endpoint == "typing":
        rows = db.q("SELECT NUCCORE_ACC, rep_type, predicted_mobility FROM typing WHERE rep_type LIKE ? LIMIT 50",
                    (f"%{query}%",))
        data = {"count": len(rows), "results": rows}
    elif endpoint == "taxonomy":
        rows = db.q("""
            SELECT n.NUCCORE_ACC, n.NUCCORE_Description, t.TAXONOMY_genus
            FROM nuccore n JOIN taxonomy t ON n.TAXONOMY_UID = t.TAXONOMY_UID
            WHERE t.TAXONOMY_genus LIKE ? LIMIT 50
        """, (f"%{query}%",))
        data = {"count": len(rows), "results": rows}
    else:
        data = {}

    # Format as JSON + table
    json_str = json_mod.dumps(data, indent=2, default=str)

    results_children = [
        html.Pre(json_str[:3000], style={
            "background": "#faf7f2", "border": "1px solid #e2ddd5",
            "borderRadius": "8px", "padding": "12px", "fontSize": "0.8rem",
            "maxHeight": "400px", "overflow": "auto", "whiteSpace": "pre-wrap",
        }),
    ]

    # If results have a table, show it
    if isinstance(data, dict) and "results" in data and data["results"]:
        rows = data["results"][:20]
        if isinstance(rows[0], dict):
            headers = list(rows[0].keys())
            results_children.append(
                html.Table(className="analytics-table", style={"marginTop": "12px"}, children=[
                    html.Thead(html.Tr([html.Th(h) for h in headers])),
                    html.Tbody([
                        html.Tr([html.Td(str(r.get(h, ""))[:50]) for h in headers])
                        for r in rows
                    ]),
                ])
            )

    return html.Div(results_children)


@callback(
    Output("seq-input", "value"),
    Input("seq-upload", "contents"),
    State("seq-upload", "filename"),
    prevent_initial_call=True,
)
def load_uploaded_seq(contents, filename):
    """Load uploaded file content into the editable textarea."""
    if not contents:
        raise dash.exceptions.PreventUpdate
    import base64 as b64
    content_type, content_string = contents.split(",")
    decoded = b64.b64decode(content_string).decode("utf-8", errors="ignore")
    return decoded


@callback(
    Output("seq-results", "children"),
    Input("seq-fetch-btn", "n_clicks"),
    Input("seq-paste-btn", "n_clicks"),
    State("seq-accession", "value"),
    State("seq-input", "value"),
    prevent_initial_call=True,
)
def run_seq_analysis(fetch_clicks, paste_clicks, accession, pasted_seq):
    ctx = dash.callback_context
    triggered = ctx.triggered[0]["prop_id"] if ctx.triggered else ""

    seq = ""
    name = "query"

    if "fetch" in triggered and accession:
        accession = accession.strip()
        gb_text = _fetch_genbank_text(accession)
        if not gb_text:
            return html.P(f"Could not fetch {accession} from NCBI.",
                          className="text-danger")
        seq = _parse_genbank_sequence(gb_text)
        name = accession
    elif "paste" in triggered and pasted_seq:
        # Handle FASTA or raw
        text = pasted_seq.strip()
        if _looks_like_genbank(text):
            parsed = parse_genbank_text(text)
            name = (parsed or {}).get("metadata", {}).get("accession") or "uploaded"
            seq = _parse_genbank_sequence(text)
        elif text.startswith(">"):
            lines = text.split("\n")
            name = lines[0][1:].strip() or "pasted"
            seq = "".join(l.strip() for l in lines[1:] if not l.startswith(">"))
        else:
            seq = text
        seq = "".join(c for c in seq.upper() if c in "ACGTN")
    else:
        return html.P("Enter an accession or paste a sequence.", className="text-muted")

    if len(seq) < 100:
        return html.P("Sequence too short (minimum 100 bp).", className="text-danger")

    # Run analysis
    results = seq_analysis.analyze_sequence(seq, name)
    if "error" in results:
        return html.P(results["error"], className="text-danger")

    # Build results display
    eng_score = results["engineering_score"]
    eng_color = "#10b981" if eng_score < 25 else "#f59e0b" if eng_score < 50 else "#ef4444"
    eng_label = results.get("classification", "Unknown")

    # Score card
    score_card = html.Div(className="chart-card", style={"marginTop": "16px"}, children=[
        html.Div(style={"display": "flex", "alignItems": "center", "gap": "20px"}, children=[
            html.Div(style={"textAlign": "center"}, children=[
                html.H2(f"{eng_score}", style={
                    "fontSize": "3rem", "fontWeight": "800", "color": eng_color,
                    "margin": "0", "lineHeight": "1"}),
                html.P("/100", style={"color": COLORS["text_muted"], "margin": "0"}),
                html.P(eng_label, style={
                    "fontWeight": "600", "color": eng_color, "margin": "4px 0 0 0"}),
            ]),
            html.Div([
                html.H3(f"{name} ({results['length']:,} bp, GC {results['gc_content']}%)",
                         className="chart-title"),
                html.Div(className="feature-badges", children=[
                    html.Span(f"{results['restriction_density']['total_sites']} restriction sites "
                              f"({results['restriction_density']['density_per_kb']}/kb)", className="badge"),
                    html.Span(f"{len(results['restriction_density']['hotspots'])} RE hotspots", className="badge"),
                    html.Span(f"{len(results['promoters'])} promoters", className="badge"),
                    html.Span(f"{len(results['rbs_sites'])} RBS sites", className="badge"),
                    html.Span(f"{len(results['vector_signatures'])} vector signatures", className="badge"),
                    html.Span(f"{len(results.get('is_elements',[]))} IS/Tn elements", className="badge"),
                    html.Span(f"{len(results.get('engineering_scars',[]))} eng. scars", className="badge"),
                ]),
            ]),
        ]),
    ])

    # Detail sections
    sections = []

    # Restriction sites
    re_sites = results["restriction_sites"]
    if re_sites:
        re_df = pd.DataFrame(re_sites[:30])
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3(f"Restriction Sites ({len(re_sites)} total)", className="chart-title"),
            html.Table(className="analytics-table", children=[
                html.Thead(html.Tr([html.Th("Enzyme"), html.Th("Position"), html.Th("Sequence")])),
                html.Tbody([
                    html.Tr([html.Td(s["enzyme"]), html.Td(f"{s['position']:,}"),
                             html.Td(s["sequence"], style={"fontFamily": "monospace"})])
                    for s in re_sites[:20]
                ]),
            ]),
        ]))

    # Vector signatures
    if results["vector_signatures"]:
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3("Vector Backbone Signatures Detected", className="chart-title"),
            html.P("These sequences match known cloning vector components.",
                   className="chart-subtitle", style={"color": "#ef4444"}),
            html.Ul([
                html.Li(f"{v['name']} at position {v['position']:,}")
                for v in results["vector_signatures"]
            ]),
        ]))

    # Promoters
    if results["promoters"]:
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3(f"Predicted Promoters ({len(results['promoters'])})", className="chart-title"),
            html.Table(className="analytics-table", children=[
                html.Thead(html.Tr([html.Th("Position"), html.Th("Strand"),
                                     html.Th("-35"), html.Th("-10"),
                                     html.Th("Spacer"), html.Th("Score")])),
                html.Tbody([
                    html.Tr([
                        html.Td(f"{p['position']:,}"), html.Td(p["strand"]),
                        html.Td(p["minus35"], style={"fontFamily": "monospace"}),
                        html.Td(p["minus10"], style={"fontFamily": "monospace"}),
                        html.Td(f"{p['spacer']} bp"), html.Td(f"{p['score']}/100"),
                    ]) for p in results["promoters"][:10]
                ]),
            ]),
        ]))

    # K-mer naturalness
    kmer = results["kmer_score"]
    sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
        html.H3("K-mer Naturalness Analysis", className="chart-title"),
        html.Div(className="detail-grid", children=[
            html.Div(className="detail-item", children=[
                html.Span("4-mer Entropy Ratio", className="detail-label"),
                html.Span(f"{kmer.get('entropy_ratio', 'N/A')}", className="detail-value"),
            ]),
            html.Div(className="detail-item", children=[
                html.Span("Palindrome Fraction", className="detail-label"),
                html.Span(f"{kmer.get('palindrome_fraction', 'N/A')}", className="detail-value"),
            ]),
            html.Div(className="detail-item", children=[
                html.Span("K-mer Score", className="detail-label"),
                html.Span(f"{kmer.get('score', 'N/A')}/100 ({kmer.get('note', '')})",
                          className="detail-value"),
            ]),
        ]),
    ]))

    # IS elements
    is_elements = results.get("is_elements", [])
    if is_elements:
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3(f"IS Elements & Transposons ({len(is_elements)} found)",
                     className="chart-title"),
            html.P("Natural mobile element markers. Their presence near RE hotspots "
                   "indicates natural transposon boundaries, not cloning junctions.",
                   className="chart-subtitle",
                   style={"color": COLORS["accent3"]}),
            html.Ul([html.Li(f"{e['name']} at position {e['position']:,}")
                     for e in is_elements[:10]]),
        ]))

    # Engineering scars
    eng_scars = results.get("engineering_scars", [])
    if eng_scars:
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3(f"Engineering Junction Scars ({len(eng_scars)} found)",
                     className="chart-title"),
            html.P("These patterns are specific to engineered constructs "
                   "(Golden Gate overhangs, Gibson Assembly junctions).",
                   className="chart-subtitle",
                   style={"color": COLORS["danger"]}),
            html.Ul([html.Li(f"{s['name']} at position {s['position']:,}: "
                             f"{s['sequence']}")
                     for s in eng_scars[:10]]),
        ]))

    # Score reasoning
    reasons = results.get("score_reasons", [])
    if reasons:
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3("Score Reasoning", className="chart-title"),
            html.Ul([html.Li(r) for r in reasons]),
        ]))

    # NTEKPC detection
    ntekpc = results.get("ntekpc", [])
    if ntekpc:
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3(f"KPC Transposon Detection ({len(ntekpc)} found)",
                     className="chart-title"),
            html.Ul([
                html.Li([
                    html.Span(n["type"], style={"fontWeight": "700",
                              "color": COLORS["danger"]}),
                    f" at position {n['kpc_position']:,} — {n['note']}",
                ]) for n in ntekpc
            ]),
        ]))

    # Direct repeats (TSDs)
    dr = results.get("direct_repeats", [])
    if dr:
        sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
            html.H3(f"Direct Repeats / Target Site Duplications ({len(dr)} found)",
                     className="chart-title"),
            html.P("Short direct repeats flanking inserted elements — "
                   "hallmark of transposon insertion.",
                   className="chart-subtitle"),
            html.Table(className="analytics-table", children=[
                html.Thead(html.Tr([
                    html.Th("Sequence"), html.Th("Length"),
                    html.Th("Position 1"), html.Th("Position 2"),
                    html.Th("Distance"),
                ])),
                html.Tbody([
                    html.Tr([
                        html.Td(r["sequence"], style={"fontFamily": "monospace"}),
                        html.Td(f"{r['length']} bp"),
                        html.Td(f"{r['pos1']:,}"),
                        html.Td(f"{r['pos2']:,}"),
                        html.Td(f"{r['distance']:,} bp"),
                    ]) for r in dr[:10]
                ]),
            ]),
        ]))

    # Retro-mobilization (needs GenBank features)
    if "fetch" in triggered and accession:
        from data_loader import fetch_genbank_features
        feats = fetch_genbank_features(accession)
        if feats:
            retro = seq_analysis.detect_retromobilization(feats)
            cat_color = {
                "Self-transmissible (conjugative)": COLORS["accent3"],
                "Mobilizable": COLORS["accent"],
                "Retro-mobilizable (oriT only)": COLORS["accent4"],
                "Mobilizable (MOB genes)": COLORS["accent"],
                "Non-mobilizable": COLORS["text_muted"],
            }
            sections.append(html.Div(className="chart-card", style={"marginTop": "12px"}, children=[
                html.H3("Mobilization Assessment", className="chart-title"),
                html.P([
                    html.Span(retro["category"],
                              style={"fontWeight": "700", "fontSize": "1.1rem",
                                     "color": cat_color.get(retro["category"], COLORS["text"])}),
                ]),
                html.P(retro["detail"], className="chart-subtitle"),
                html.Div(className="detail-grid", children=[
                    html.Div(className="detail-item", children=[
                        html.Span("oriT", className="detail-label"),
                        html.Span("Yes" if retro["has_orit"] else "No", className="detail-value"),
                    ]),
                    html.Div(className="detail-item", children=[
                        html.Span("Relaxase", className="detail-label"),
                        html.Span("Yes" if retro["has_relaxase"] else "No", className="detail-value"),
                    ]),
                    html.Div(className="detail-item", children=[
                        html.Span("T4SS", className="detail-label"),
                        html.Span("Yes" if retro["has_t4ss"] else "No", className="detail-value"),
                    ]),
                    html.Div(className="detail-item", children=[
                        html.Span("MOB genes", className="detail-label"),
                        html.Span(", ".join(retro["mob_genes"][:5]) or "None",
                                  className="detail-value"),
                    ]),
                ]),
            ]))

    return html.Div([score_card] + sections)


@callback(
    Output("taxonomy-search-result", "children"),
    Output("taxonomy-genus-input", "value"),
    Output("taxonomy-species-input", "value"),
    Input("taxonomy-search-btn", "n_clicks"),
    Input("taxonomy-genera-chart", "clickData"),
    State("taxonomy-genus-input", "value"),
    State("taxonomy-species-input", "value"),
    prevent_initial_call=True,
)
def search_taxonomy(n_clicks, click_data, genus, species):
    # A click on a genus bar searches that genus; the button searches the inputs.
    if dash.ctx.triggered_id == "taxonomy-genera-chart":
        if not click_data or not click_data.get("points"):
            raise dash.exceptions.PreventUpdate
        genus, species = click_data["points"][0]["y"], ""
    genus = (genus or "").strip()
    species = (species or "").strip()
    if not genus and not species:
        return (html.P("Please enter a genus or species name.", className="text-muted"),
                genus, species)

    search_term = species or genus
    try:
        count = db.taxon_plasmid_count(genus, species)
        if not count:
            return (html.P(f"No plasmids found for {search_term}.", className="text-muted"),
                    genus, species)
        result = html.Div([
            html.P(f"Found {count:,} plasmids for {search_term}",
                   className="result-count"),
            html.Div(className="chart-card", style={"marginTop": "16px"}, children=[
                html.H3(f"Plasmid Length Distribution: {search_term}",
                        className="chart-title"),
                dcc.Graph(figure=make_length_chart(db.length_distribution(genus, species)),
                          config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", style={"marginTop": "16px"}, children=[
                html.H3(f"GC Content Distribution: {search_term}",
                        className="chart-title"),
                dcc.Graph(figure=make_gc_chart(db.gc_distribution(genus, species)),
                          config={"displayModeBar": False}),
            ]),
        ])
        return result, genus, species
    except Exception as e:
        return html.P(f"Error: {str(e)}", className="text-danger"), genus, species


@callback(
    Output("download-csv", "data"),
    Input("download-btn", "n_clicks"),
    State("download-dataset", "value"),
    prevent_initial_call=True,
)
def download_data(n_clicks, dataset):
    if not n_clicks or not dataset:
        raise dash.exceptions.PreventUpdate
    csv_str = db.export_csv(dataset)
    if not csv_str:
        raise dash.exceptions.PreventUpdate
    return dcc.send_string(csv_str, filename=f"plasmidnet_{dataset}.csv")




def _build_integron_section():
    """Build integron & gene cassette section."""
    integ = db.integron_analysis()
    return html.Div(className="correlation-section", children=[
        html.H3(f"7. Class 1 Integrons & Gene Cassettes "
                 f"({integ['class1_total']:,} plasmids)",
                 className="correlation-heading"),
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("Gene Cassettes near qacEdelta1", className="chart-title"),
                html.P("AMR genes within 5 kb of qacEdelta1 (3' conserved segment "
                       "of class 1 integrons). sul1 + aadA + dfrA is the classic pattern.",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_integron_cassette_chart(integ),
                          config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("Integron Mobility", className="chart-title"),
                html.P(f"Mobility of {integ['class1_total']:,} class 1 "
                       f"integron-carrying plasmids (qacEdelta1 + sul1)",
                       className="chart-subtitle"),
                dcc.Graph(figure=make_integron_mobility_chart(integ),
                          config={"displayModeBar": False}),
            ]),
        ]),
    ])


def _build_comob_section():
    """Build co-mobilization section with relaxase-T4SS and ML."""
    comob = db.comobilization_data()
    ml_fig, ml_acc = make_comobilization_ml_chart()

    ml_section = []
    if ml_acc:
        ml_section = [
            html.Div(className="chart-grid-2", style={"marginTop": "16px"}, children=[
                html.Div(className="chart-card", children=[
                    html.H3("Relaxase x T4SS Compatibility", className="chart-title"),
                    html.P("Observed co-location of mobilizable relaxase types with "
                           "conjugative T4SS types. Values marked * are known "
                           "compatible pairs from the literature.",
                           className="chart-subtitle"),
                    dcc.Graph(figure=make_relaxase_t4ss_chart(),
                              config={"displayModeBar": False}),
                ]),
                html.Div(className="chart-card", children=[
                    html.H3("ML: What Predicts Co-mobilization?",
                             className="chart-title"),
                    html.P(f"Random Forest (5-fold CV accuracy: {ml_acc}%) "
                           f"trained to predict whether a mobilizable plasmid "
                           f"shares a host with a conjugative one.",
                           className="chart-subtitle"),
                    dcc.Graph(figure=ml_fig, config={"displayModeBar": False}),
                ]),
            ]),
        ]

    return html.Div(className="correlation-section", children=[
        html.H3(f"8. Co-mobilization Analysis "
                 f"({comob['pct_colocated']}% of mobilizable plasmids "
                 f"share a host with a conjugative plasmid)",
                 className="correlation-heading"),
        html.Div(className="chart-card", children=[
            html.H3("Conjugative x Mobilizable Inc Group Pairs",
                     className="chart-title"),
            html.P("Which conjugative Inc groups co-exist with which mobilizable "
                   "Inc groups in the same bacterial host.",
                   className="chart-subtitle"),
            dcc.Graph(figure=make_comobilization_chart(comob),
                      config={"displayModeBar": False}),
        ]),
    ] + ml_section)


def _build_retromob_section():
    """Build retro-mobilization section (called directly, not via callback)."""
    retro = db.retromobilization_analysis()

    # Transfer routes bar chart
    routes = retro["routes"]
    route_df = pd.DataFrame([
        {"Route": k, "Plasmids": v} for k, v in routes.items()
    ]).sort_values("Plasmids", ascending=True)
    route_fig = px.bar(route_df, x="Plasmids", y="Route", orientation="h",
                       color_discrete_sequence=[COLORS["accent2"]])
    route_fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=300,
        xaxis_title="Non-mobilizable plasmids", yaxis_title="",
    )

    # Retro-mob Inc groups bar
    inc_df = pd.DataFrame(
        sorted(retro["retro_inc"].items(), key=lambda x: -x[1])[:10],
        columns=["Inc Group (conjugative)", "Non-mob partners"],
    )
    inc_fig = px.bar(inc_df, x="Non-mob partners",
                     y="Inc Group (conjugative)", orientation="h",
                     color_discrete_sequence=[COLORS["accent4"]])
    inc_fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=350,
        yaxis=dict(autorange="reversed"),
    )

    pct_retro = retro["retro_mob"] / retro["total_nonmob"] * 100

    return html.Div(className="correlation-section", children=[
        html.H3(f"9. Retro-mobilization & HGT Routes for Non-mobilizable Plasmids",
                 className="correlation-heading"),
        html.P([
            f"{retro['total_nonmob']:,} non-mobilizable plasmids lack autonomous "
            f"transfer machinery, yet ",
            html.B(f"{retro['retro_mob']:,} ({pct_retro:.0f}%)"),
            " share a bacterial host with a conjugative plasmid — enabling "
            "retro-mobilization (reverse transfer), where the conjugative "
            "plasmid's T4SS pulls non-mobilizable DNA back into the donor cell.",
        ], className="chart-subtitle"),
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("Transfer Routes for Non-mobilizable Plasmids",
                         className="chart-title"),
                html.P("Multiple HGT mechanisms can mobilise plasmids "
                       "that lack their own transfer genes.",
                       className="chart-subtitle"),
                dcc.Graph(figure=route_fig, config={"displayModeBar": False}),
                html.Div(className="detail-grid", children=[
                    html.Div(className="detail-item", children=[
                        html.Span("AMR at risk", className="detail-label"),
                        html.Span(f"{retro['retro_mob_amr']:,} non-mob with AMR + conj partner",
                                  className="detail-value",
                                  style={"color": COLORS["danger"]}),
                    ]),
                ]),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("Conjugative Partners in Retro-mobilization",
                         className="chart-title"),
                html.P("Which conjugative Inc groups most frequently co-exist "
                       "with non-mobilizable plasmids.",
                       className="chart-subtitle"),
                dcc.Graph(figure=inc_fig, config={"displayModeBar": False}),
            ]),
        ]),
    ])


def _build_kpc_section():
    """Build KPC transposon context section."""
    kpc = db.kpc_context_analysis()
    if not kpc or kpc["total"] == 0:
        return html.Div()

    # KPC context genes bar chart
    ctx_df = pd.DataFrame(kpc["context"])
    ctx_fig = px.bar(ctx_df, x="gene", y="cnt",
                     color_discrete_sequence=[COLORS["danger"]])
    ctx_fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=380,
        xaxis_tickangle=-45, xaxis_title="", yaxis_title="Plasmids",
    )

    # KPC Inc groups bar
    inc_df = pd.DataFrame(
        sorted(kpc["inc_groups"].items(), key=lambda x: -x[1])[:12],
        columns=["Inc Group", "Plasmids"],
    )
    inc_fig = px.bar(inc_df, x="Plasmids", y="Inc Group", orientation="h",
                     color_discrete_sequence=[COLORS["accent2"]])
    inc_fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=380,
        yaxis=dict(autorange="reversed"), xaxis_title="Plasmids",
    )

    # KPC mobility donut
    mob = kpc["mobility"]
    mob_fig = go.Figure(go.Pie(
        labels=[k.capitalize() for k in mob.keys()],
        values=list(mob.values()), hole=0.55,
        marker_colors=[COLORS["accent3"], COLORS["accent"], COLORS["accent4"]],
        textinfo="label+percent",
    ))
    mob_fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=10, l=10, r=10), height=300, showlegend=False,
    )

    return html.Div(className="correlation-section", children=[
        html.H3(f"10. blaKPC Transposon Context ({kpc['total']:,} plasmids)",
                 className="correlation-heading"),
        html.P("NTEKPC elements — the non-Tn4401 structures carrying blaKPC — "
               "share structural features with classical transposons "
               "(inverted repeats, target site duplications, "
               "association with IS elements). Their consistent genetic context "
               "across diverse plasmid backbones and host species supports "
               "classification as true transposons rather than arbitrary "
               "genetic islands.",
               className="chart-subtitle"),
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("Genes within 5 kb of blaKPC", className="chart-title"),
                html.P("blaTEM co-occurs most frequently — part of the "
                       "NTEKPC-IId element structure.",
                       className="chart-subtitle"),
                dcc.Graph(figure=ctx_fig, config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("blaKPC by Inc Group", className="chart-title"),
                dcc.Graph(figure=inc_fig, config={"displayModeBar": False}),
            ]),
        ]),
        html.Div(className="chart-grid-1", children=[
            html.Div(className="chart-card", children=[
                html.H3("blaKPC by Mobility", className="chart-title"),
                html.P(f"{mob.get('conjugative',0):,} conjugative ({mob.get('conjugative',0)/kpc['total']*100:.0f}%) — "
                       f"most KPC plasmids are self-transmissible.",
                       className="chart-subtitle"),
                dcc.Graph(figure=mob_fig, config={"displayModeBar": False}),
            ]),
        ]),
    ])


def _build_integron_ml_section():
    """Build integron ML + transposon-AMR section."""
    from sklearn.ensemble import RandomForestClassifier
    from sklearn.preprocessing import LabelEncoder
    from sklearn.model_selection import cross_val_score
    import numpy as np

    # Build integron ML model
    rows = db.integron_ml_features()
    if not rows or len(rows) < 100:
        return html.P("Insufficient data for integron ML.", className="text-muted")

    df = pd.DataFrame(rows)
    features = []
    X_data = {}

    for col in ["mobility", "genus"]:
        le = LabelEncoder()
        X_data[col] = le.fit_transform(df[col].fillna("Unknown"))
        features.append(col)

    X_data["log_length"] = np.log1p(df["length"].fillna(0).values.astype(float))
    features.append("log_length")
    X_data["gc"] = df["gc"].fillna(0).values.astype(float)
    features.append("gc")

    for inc in ["IncFIB", "IncFII", "IncFIA", "IncI1", "IncN", "IncHI2", "IncC"]:
        X_data[inc] = df["rep_type"].fillna("").str.contains(inc).astype(int).values
        features.append(inc)

    X = pd.DataFrame(X_data)[features]
    y = df["has_integron"].values

    rf = RandomForestClassifier(n_estimators=100, max_depth=8, random_state=42)
    cv = cross_val_score(rf, X, y, cv=5, scoring="accuracy")
    rf.fit(X, y)

    imp_df = pd.DataFrame({
        "Feature": [f.replace("log_", "Log ").capitalize() for f in features],
        "Importance": rf.feature_importances_,
    }).sort_values("Importance", ascending=True)

    imp_fig = px.bar(imp_df, x="Importance", y="Feature", orientation="h",
                     color="Importance", color_continuous_scale="Viridis")
    imp_fig.update_layout(
        template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
        plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
        margin=dict(t=10, b=30, l=10, r=10), height=400,
        coloraxis_showscale=False,
        xaxis_title="Feature Importance", yaxis_title="",
    )

    # Transposon-AMR co-occurrence heatmap
    cooccur = db.transposon_amr_cooccurrence()
    heatmap = go.Figure()
    if cooccur:
        all_amr = {}
        for fam_data in cooccur.values():
            for amr_cls, cnt in fam_data.items():
                all_amr[amr_cls] = all_amr.get(amr_cls, 0) + cnt
        top_amr = sorted(all_amr, key=all_amr.get, reverse=True)[:10]
        top_is = sorted(cooccur, key=lambda f: sum(cooccur[f].values()),
                        reverse=True)[:10]
        z = [[cooccur[is_f].get(amr_c, 0) for amr_c in top_amr] for is_f in top_is]
        heatmap = go.Figure(go.Heatmap(
            z=z, x=top_amr, y=top_is,
            colorscale="YlOrRd", texttemplate="%{z}", textfont={"size": 8},
            hovertemplate="IS: <b>%{y}</b><br>AMR: <b>%{x}</b><br>Count: %{z:,}<extra></extra>",
        ))
        heatmap.update_layout(
            template=PLOTLY_TEMPLATE, paper_bgcolor="rgba(0,0,0,0)",
            plot_bgcolor="rgba(0,0,0,0)", font_color=COLORS["text"],
            margin=dict(t=10, b=10, l=10, r=10), height=400,
            xaxis=dict(tickangle=-45, tickfont=dict(size=9)),
            yaxis=dict(autorange="reversed"),
        )

    return html.Div(className="correlation-section", children=[
        html.H3("11. Integron ML & Transposon-AMR Correlations",
                 className="correlation-heading"),
        html.Div(className="chart-grid-2", children=[
            html.Div(className="chart-card", children=[
                html.H3("ML: What Predicts Integron Carriage?",
                         className="chart-title"),
                html.P(f"Random Forest (5-fold CV: {cv.mean()*100:.1f}% accuracy) "
                       f"predicting class 1 integron carriage from plasmid features.",
                       className="chart-subtitle"),
                dcc.Graph(figure=imp_fig, config={"displayModeBar": False}),
            ]),
            html.Div(className="chart-card", children=[
                html.H3("IS Families x AMR Drug Classes",
                         className="chart-title"),
                html.P("Which IS element families co-occur with which "
                       "resistance classes on the same plasmid.",
                       className="chart-subtitle"),
                dcc.Graph(figure=heatmap, config={"displayModeBar": False}),
            ]),
        ]),
    ])


@callback(
    Output("geo-inc-animation", "children"),
    Input("geo-inc-dropdown", "value"),
    prevent_initial_call=True,
)
def update_inc_animation(inc_group):
    if not inc_group:
        return html.P("Select an Inc group", className="text-muted")
    data = db.geo_temporal_inc(inc_group)
    if not data:
        return html.P(f"No geographic data for {inc_group}", className="text-muted")
    fig = _build_animated_map(data, color_scale="Tealgrn")
    return dcc.Graph(figure=fig, config={"scrollZoom": True})


@callback(
    Output("geo-mob-animation", "children"),
    Input("geo-mob-dropdown", "value"),
    prevent_initial_call=True,
)
def update_mob_animation(mob_type):
    if not mob_type:
        return html.P("Select a mobility type", className="text-muted")
    data = db.geo_temporal_mobility(mob_type)
    if not data:
        return html.P(f"No geographic data for {mob_type}", className="text-muted")
    fig = _build_animated_map(data, color_scale="Purples")
    return dcc.Graph(figure=fig, config={"scrollZoom": True})


# ── Viewer: plasmid map ─────────────────────────────────────────────────

def _data_table(rows, page_size=25):
    """Sortable, filterable, CSV-exportable table for a list of dict rows."""
    def column_type(name):
        sample = next((r[name] for r in rows if r.get(name) is not None), "")
        numeric = isinstance(sample, (int, float)) and not isinstance(sample, bool)
        return "numeric" if numeric else "text"

    columns = [{"name": name, "id": name, "type": column_type(name)}
               for name in rows[0]]
    return dash_table.DataTable(
        data=rows, columns=columns,
        sort_action="native", filter_action="native",
        filter_options={"case": "insensitive", "placeholder_text": "filter\u2026"},
        page_size=page_size, export_format="csv",
        style_table={"overflowX": "auto"},
        style_header={"backgroundColor": "#f0ebe3", "fontWeight": "600",
                      "color": "#1e293b", "border": "1px solid #e2ddd5"},
        style_cell={"fontFamily": "inherit", "fontSize": "0.85rem",
                    "padding": "6px 10px", "textAlign": "left",
                    "border": "1px solid #eee9e1", "maxWidth": "420px",
                    "overflow": "hidden", "textOverflow": "ellipsis"},
        style_data={"backgroundColor": "#ffffff", "color": "#1e293b"},
    )


def _cds_rows(genes):
    """Table rows for every CDS of a plasmid (genes from _annotate_genes)."""
    rows = []
    for k, g in enumerate(genes, 1):
        start, end = g["start"], g["end"]
        rows.append({
            "#": k,
            "Locus tag": g.get("locus_tag", ""),
            "Gene": g.get("gene", ""),
            "Product": g.get("product", ""),
            "Category": GENE_CAT_LABEL[g["_cat"]],
            "Start": start, "End": end,
            "Strand": "+" if g.get("strand", 1) == 1 else "-",
            "Length (bp)": end - start + 1 if end >= start else None,
            "Protein ID": g.get("protein_id", ""),
        })
    return rows


def _detail_item(label, value):
    return html.Div(className="detail-item", children=[
        html.Span(label, className="detail-label"),
        html.Span(str(value), className="detail-value"),
    ])


def _pling_card(accession, pling, in_plsdb, uploaded=False, length=None):
    """What pling says about this plasmid, with the rest of its subcommunity."""
    cite = html.A("Frolova, Roberts & Iqbal, pling PLSDB clusters (Zenodo)",
                  href="https://doi.org/10.5281/zenodo.23336685", target="_blank",
                  style={"color": COLORS["accent"]})
    title = html.H4("pling Cluster", className="chart-title",
                    style={"marginTop": "24px"})
    if not db.has_pling():
        return []
    if not pling:
        if uploaded and not in_plsdb:
            text = ("pling clusters cover PLSDB plasmids only; the accession "
                    "of this file is not in PLSDB.")
        elif in_plsdb:
            text = "pling has no assignment for this plasmid."
        else:
            text = ("pling clusters cover PLSDB plasmids only; this one is "
                    "not in PLSDB.")
        return [title, html.P(text, className="text-muted")]
    if pling["is_hub"]:
        return [title, html.P([
            html.B("Hub plasmid. "),
            "pling sets hubs aside: they are close to many plasmids that are "
            "otherwise unrelated to each other, so they are not placed in a "
            "community. Source: ", cite, ".",
        ], className="chart-subtitle")]

    # closest in length first: the comparison takes the first nine
    members = db.pling_members(pling["community"], pling["subcommunity"],
                               limit=200, near_length=length)
    others = [m for m in members if m["NUCCORE_ACC"] != accession]
    children = [
        title,
        html.P([
            "pling groups plasmids by the rearrangements and indels that "
            "separate them (DCJ-Indel distance). Source: ", cite, ".",
        ], className="chart-subtitle"),
        html.Div(className="detail-grid", children=[
            _detail_item("Community", pling["community"]),
            _detail_item("Subcommunity", pling["subcommunity"]),
            _detail_item("Plasmids in subcommunity", f"{pling['subcommunity_size']:,}"),
            _detail_item("Plasmids in community", f"{pling['community_size']:,}"),
        ]),
    ]
    if others:
        shown = others[:9]
        children += [
            html.Div(style={"marginTop": "12px"}, children=[
                dcc.Store(id="viewer-pling-accessions",
                          data=[accession] + [m["NUCCORE_ACC"] for m in shown]),
                html.Button(
                    f"Compare with {len(shown)} member{'s' if len(shown) != 1 else ''} "
                    "of this subcommunity",
                    id="viewer-pling-compare-btn", className="btn-secondary"),
            ]),
            html.P(f"Other members of subcommunity {pling['subcommunity']}"
                   + (f" (the {len(others)} closest in length of "
                      f"{pling['subcommunity_size'] - 1:,})"
                      if pling["subcommunity_size"] - 1 > len(others) else "")
                   + ":", className="chart-subtitle", style={"marginTop": "12px"}),
            _data_table([{
                "Accession": m["NUCCORE_ACC"], "Species": m["species"] or "",
                "Length (bp)": m["NUCCORE_Length"],
                "Replicon type": m["rep_type"] or "",
                "Mobility": m["predicted_mobility"] or "",
            } for m in others], page_size=10),
        ]
    else:
        children.append(html.P("It is the only member of its subcommunity.",
                               className="text-muted"))
    return children


def _plsdb_hit(a):
    """One row of the PLSDB ``amr`` table as a viewer feature."""
    classes = amr_harmonize.harmonize_classes(a["drug_class"], a["gene_symbol"] or "")
    return {
        "gene": a["gene_symbol"], "product": a["gene_name"] or "",
        "drug_class": a["drug_class"] or "", "agent": a["antimicrobial_agent"] or "",
        "class_label": ", ".join(classes),
        "category": amr_harmonize.gene_category(classes),
        "start": a["input_gene_start"] or 0, "end": a["input_gene_stop"] or 0,
        "strand": 1 if a.get("strand_orientation", "+") == "+" else -1,
    }


def _plasmid_from_db(accession, plsdb_data):
    """Viewer feature dict for a plasmid found in the PlasmidNet database."""
    nuc, tax, typ = plsdb_data["nuccore"], plsdb_data["taxonomy"], plsdb_data["typing"]
    return {
        "length": nuc.get("NUCCORE_Length", 0),
        "topology": nuc.get("NUCCORE_Topology", "circular"),
        "gc": nuc.get("NUCCORE_GC", 0),
        "description": nuc.get("NUCCORE_Description", ""),
        "organism": tax.get("TAXONOMY_species", ""),
        "accession": accession,
        "amr": [_plsdb_hit(a) for a in plsdb_data["amr"] if a.get("input_gene_start")],
        "mob": [
            {"element": m["element"], "biomarker": m["biomarker"] or m["element"],
             "start": min(m["sstart"] or 0, m["send"] or 0),
             "end": max(m["sstart"] or 0, m["send"] or 0),
             "strand": 1 if m.get("sstrand") == "plus" else -1,
             "identity": m["pident"]}
            for m in plsdb_data["mob"]
            if m.get("sstart")
        ],
        "bgc": [],
        "typing": {
            "rep_type": typ.get("rep_type", ""),
            "relaxase_type": typ.get("relaxase_type", ""),
            "mpf_type": typ.get("mpf_type", ""),
            "orit_type": typ.get("orit_type", ""),
            "predicted_mobility": typ.get("predicted_mobility", ""),
            "host_range": typ.get("predicted_host_range_overall_name", ""),
            "host_range_rank": typ.get("predicted_host_range_overall_rank", ""),
            "pmlst_scheme": typ.get("PMLST_scheme", ""),
            "pmlst_alleles": typ.get("PMLST_alleles", ""),
        },
        "pgap_count": 0,
    }


def _render_plasmid_view(accession, plsdb_data, gb_data, uploaded_name=None,
                         plsdb_acc=None):
    """Maps, typing, pling cluster and CDS table for one plasmid.

    ``plsdb_data`` is db.plasmid_summary() or None; ``gb_data`` is a parsed
    GenBank record (fetched or uploaded) or None.  ``plsdb_acc`` is the
    accession PLSDB uses for this plasmid when it differs from ``accession``
    (its RefSeq/INSDC twin, or the accession with its version).
    """
    in_plsdb = plsdb_data is not None
    plsdb_acc = plsdb_acc or accession
    gb_features = gb_data["features"] if gb_data else []
    gc_profile = gb_data.get("gc_profile", []) if gb_data else []

    if in_plsdb:
        plasmid_feat = _plasmid_from_db(accession, plsdb_data)
    else:
        meta = gb_data["metadata"]
        plasmid_feat = {
            "length": meta.get("length", 0),
            "topology": meta.get("topology", "circular"),
            "gc": meta.get("gc_overall", 0),
            "description": meta.get("description", ""),
            "organism": meta.get("organism", ""),
            "accession": meta.get("accession") or accession,
            "amr": [], "mob": [], "bgc": [], "typing": {}, "pgap_count": 0,
        }
    if not plasmid_feat.get("gc") and gb_data:
        plasmid_feat["gc"] = gb_data["metadata"].get("gc_overall", 0)

    genes = _annotate_genes(gb_features)
    by_cat = {}
    for g in genes:
        if g["_cat"] != "CDS":
            by_cat.setdefault(g["_cat"], []).append(_gene_label(g))

    # ── Summary badges ─────────────────────────────────────────────
    gc = plasmid_feat.get("gc") or 0
    badges = [
        f"{plasmid_feat['length']:,} bp",
        plasmid_feat.get("topology") or "topology unknown",
    ]
    if gc:
        badges.append(f"GC {gc * 100 if gc <= 1 else gc:.1f}%")
    if genes:
        badges.append(f"{len(genes)} CDS")
    for cat, label, _ in GENE_CATEGORIES:
        if cat in by_cat:
            names = by_cat[cat]
            shown = ", ".join(names[:12]) + (" …" if len(names) > 12 else "")
            badges.append(f"{len(names)} {label}: {shown}")
    if plasmid_feat.get("amr"):
        for label, _, hits in _plsdb_hit_groups(plasmid_feat["amr"]):
            hit_genes = list(dict.fromkeys(h["gene"] for h in hits if h.get("gene")))
            badges.append(f"{len(hits)} {label}: {', '.join(hit_genes[:12])}"
                          + (" …" if len(hit_genes) > 12 else ""))
    if plasmid_feat.get("mob"):
        badges.append(f"{len(plasmid_feat['mob'])} MOB markers (PLSDB)")

    # ── Notices ────────────────────────────────────────────────────
    notices = []
    if uploaded_name:
        notices.append(f"Showing the uploaded file {uploaded_name}"
                       + (f"; PLSDB holds {plsdb_acc}, so its typing, "
                          f"resistance and cluster data are included."
                          if in_plsdb else "."))
    elif not in_plsdb:
        notices.append("Not found in PLSDB. Showing GenBank data from NCBI.")
        # the fetched record carries the version the database keys it by
        info = db.curation_info(plasmid_feat["accession"]) or db.curation_info(accession)
        if info and info.get("twin"):
            twin = info["twin"]
            if info.get("twin_set") == "plsdb_sequence":
                how = {
                    "identical": "exactly the same sequence as",
                    "rotation": "the same circular sequence, written from "
                                "another start position, as",
                    "reverse_complement": "the same sequence, written on the "
                                          "other strand, as",
                    "rotation_revcomp": "the same circular sequence, written "
                                        "from another start position on the "
                                        "other strand, as",
                }.get(info.get("twin_evidence"), "the same sequence as")
                what = f"has {how} the PLSDB plasmid {twin}"
            elif info.get("twin_set") == "ncbi_sequence":
                what = f"has the same sequence as {twin}"
            else:
                what = f"is a copy of {twin}"
            counted_as = info.get("counted_as") or twin
            notices.append(f"This record {what}"
                           + (", which is counted in its place."
                              if counted_as == twin else
                              f"; {counted_as} is counted in their place."))
    elif plsdb_acc != accession:
        notices.append(f"PLSDB holds this plasmid as {plsdb_acc}; typing, "
                       "resistance and cluster data come from that record.")
    if not gb_data:
        notices.append("NCBI GenBank could not be reached, so genes and GC "
                       "content are missing from the maps.")
    elif not genes:
        notices.append("This record has no CDS annotation; the maps show GC "
                       "content only.")

    # ── Typing ─────────────────────────────────────────────────────
    typing = plasmid_feat.get("typing", {})
    typing_items = [
        _detail_item(label, value) for label, value in [
            ("Inc Group / Replicon Type", typing.get("rep_type")),
            ("Relaxase Type", typing.get("relaxase_type")),
            ("MPF Type", typing.get("mpf_type")),
            ("OriT Type", typing.get("orit_type")),
            ("Predicted Mobility", typing.get("predicted_mobility")),
            ("Host Range", f"{typing.get('host_range', '')} "
                           f"({typing.get('host_range_rank', '')})"),
            ("pMLST", typing.get("pmlst_alleles")),
        ] if value and str(value).strip() not in ("", "()")
    ]

    shown_acc = plasmid_feat["accession"]
    platform = db.platform_info(shown_acc) or db.platform_info(plsdb_acc)
    sequencing_items = []
    if platform:
        category = platform.get("platform_category") or "unknown"
        families = (platform.get("platform_families") or "").replace("+", " + ")
        sequencing_items = [
            _detail_item(label, value) for label, value in [
                ("Platform", "Not stated in the GenBank record"
                 if category == "unknown"
                 else f"{category} ({families})" if category == "hybrid" and families
                 else category),
                ("Technology (as submitted)", platform.get("seq_tech")),
                ("Assembly Method", platform.get("assembly_method")),
                ("Coverage", platform.get("coverage")),
            ] if value and str(value).strip()
        ]
    links = []
    if in_plsdb:
        links.append(html.A(
            f"View {plsdb_acc} in PLSDB",
            href=f"https://ccb-microbe.cs.uni-saarland.de/plsdb2025/plasmid/{plsdb_acc}",
            target="_blank", className="btn-secondary",
            style={"marginRight": "8px", "display": "inline-block"}))
    if not uploaded_name or in_plsdb:
        links.append(html.A(
            f"View {shown_acc} in NCBI",
            href=f"https://www.ncbi.nlm.nih.gov/nuccore/{shown_acc}",
            target="_blank", className="btn-secondary",
            style={"display": "inline-block"}))

    tab = dict(className="tab", selected_className="tab--selected")
    graph_config = {"scrollZoom": False, "displaylogo": False,
                    "toImageButtonOptions": {"format": "svg",
                                             "filename": f"{shown_acc}_map"}}
    cds_rows = _cds_rows(genes)
    return html.Div([
        *[html.P(n, className="text-muted",
                 style={"fontStyle": "italic", "margin": "12px 0 0 0"})
          for n in notices],
        html.P(plasmid_feat.get("description") or "", className="chart-subtitle",
               style={"marginTop": "12px"}),
        html.Div(className="feature-badges",
                 children=[html.Span(b, className="badge") for b in badges]),
        dcc.Tabs(id="viewer-map-tabs", value="circular", children=[
            dcc.Tab(label="Circular", value="circular", **tab, children=dcc.Graph(
                figure=make_plasmid_map(plasmid_feat, gb_features, gc_profile),
                config={**graph_config, "scrollZoom": True},
                style={"maxWidth": "850px", "margin": "0 auto"})),
            dcc.Tab(label="Linear", value="linear", **tab, children=dcc.Graph(
                figure=make_linear_map(plasmid_feat, gb_features, gc_profile),
                config=graph_config)),
        ]),
        html.H4("MOB Typing & Incompatibility", className="chart-title",
                style={"marginTop": "24px"}),
        html.Div(className="detail-grid", children=typing_items) if typing_items
        else html.P("No MOB typing data available.", className="text-muted"),
        *([html.H4("Sequencing & Assembly", className="chart-title",
                   style={"marginTop": "24px"}),
           html.Div(className="detail-grid", children=sequencing_items)]
          if sequencing_items else []),
        *_pling_card(plsdb_acc if in_plsdb else shown_acc,
                     plsdb_data.get("pling") if in_plsdb else None,
                     in_plsdb, uploaded=bool(uploaded_name),
                     length=plasmid_feat.get("length")),
        html.H4(f"All CDS ({len(cds_rows):,})", className="chart-title",
                style={"marginTop": "24px"}),
        html.P("Every coding sequence annotated in the GenBank record. Filter "
               "any column; \"Export\" saves the table as CSV.",
               className="chart-subtitle"),
        _data_table(cds_rows)
        if cds_rows else html.P("No CDS annotated.", className="text-muted"),
        html.Div(links, style={"marginTop": "18px"}),
    ])


@callback(
    Output("viewer-result", "children"),
    Input("viewer-btn", "n_clicks"),
    Input("viewer-upload", "contents"),
    State("viewer-input", "value"),
    State("viewer-upload", "filename"),
    prevent_initial_call=True,
)
def visualize_plasmid(n_clicks, upload_contents, accession, upload_name):
    try:
        if dash.ctx.triggered_id == "viewer-upload":
            if not upload_contents:
                raise dash.exceptions.PreventUpdate
            text = _decode_upload(upload_contents)
            if not _looks_like_genbank(text):
                return html.P(
                    "This is not a GenBank file. The map needs the annotation "
                    "of a GenBank record (.gb, .gbk, .gbff); a FASTA sequence "
                    "can be used in the Compare and Sequence analysis sub-tabs.",
                    className="text-danger", style={"marginTop": "12px"})
            records = split_genbank_records(text)
            gb_data = parse_genbank_text(records[0]) if records else None
            if not gb_data:
                return html.P("Could not read a GenBank record from this file.",
                              className="text-danger", style={"marginTop": "12px"})
            accession = gb_data["metadata"].get("accession") or upload_name
            found = db.find_in_plsdb(accession)
            plsdb_acc = found[0] if found else None
            view = _render_plasmid_view(
                accession, db.plasmid_summary(plsdb_acc) if plsdb_acc else None,
                gb_data, uploaded_name=upload_name, plsdb_acc=plsdb_acc)
            if len(records) > 1:
                return html.Div([
                    html.P(f"The file holds {len(records)} records; showing "
                           f"the first ({accession}).", className="text-muted",
                           style={"marginTop": "12px"}),
                    view,
                ])
            return view

        accession = (accession or "").strip()
        if not accession:
            return html.P("Please enter an accession number.", className="text-muted",
                          style={"marginTop": "12px"})
        # PLSDB may hold the plasmid under its RefSeq (or INSDC) accession
        found = db.find_in_plsdb(accession)
        plsdb_acc = found[0] if found else None
        plsdb_data = db.plasmid_summary(plsdb_acc) if plsdb_acc else None
        gb_data = fetch_genbank_full(accession)
        if not plsdb_data and not gb_data:
            return html.P(
                f"Accession '{accession}' was not found in PLSDB and no GenBank "
                f"record could be loaded from NCBI (records far larger than a "
                f"plasmid, such as chromosomes, are not loaded).",
                className="text-danger", style={"marginTop": "12px"})
        return _render_plasmid_view(accession, plsdb_data, gb_data,
                                    plsdb_acc=plsdb_acc)
    except dash.exceptions.PreventUpdate:
        raise
    except Exception as e:
        logger.error(f"Viewer error: {e}", exc_info=True)
        return html.P(f"Error: {str(e)}", className="text-danger")


@callback(
    Output("compare-accessions", "value"),
    Output("viewer-subtabs", "value"),
    Input("viewer-pling-compare-btn", "n_clicks"),
    State("viewer-pling-accessions", "data"),
    prevent_initial_call=True,
)
def send_pling_members_to_compare(n_clicks, accessions):
    if not n_clicks or not accessions:
        raise dash.exceptions.PreventUpdate
    return "\n".join(accessions), "compare"


# ---------------------------------------------------------------------------
# Pre-compute ALL expensive charts (runs once at startup, tabs load instantly)
# ---------------------------------------------------------------------------
import time as _time
import concurrent.futures as _futures

# Ensure indexes exist (fast if already present)
logger.info("Ensuring database indexes...")
try:
    conn = db.get_conn()
    for idx_sql in [
        "CREATE INDEX IF NOT EXISTS idx_nuccore_biosample ON nuccore(BIOSAMPLE_UID)",
        "CREATE INDEX IF NOT EXISTS idx_pgap_acc ON pgap_features(NUCCORE_ACC)",
        "CREATE INDEX IF NOT EXISTS idx_pgap_cat ON pgap_features(category)",
        "CREATE INDEX IF NOT EXISTS idx_pgap_acc_cat ON pgap_features(NUCCORE_ACC, category)",
        "CREATE INDEX IF NOT EXISTS idx_amr_acc ON amr(NUCCORE_ACC)",
        "CREATE INDEX IF NOT EXISTS idx_amr_drug ON amr(drug_class)",
    ]:
        conn.execute(idx_sql)
    conn.commit()
except Exception as e:
    logger.warning(f"Index creation: {e}")

logger.info("Pre-computing all charts...")
_shap_fig, _shap_acc = make_xgboost_shap_chart()
logger.info(f"  SHAP done ({_shap_acc}%)")

# Cache all chart figures as module-level variables
_CACHE = {}

def _compute_with_timeout(name, fn, timeout=120):
    """Run fn with a timeout; return None on failure."""
    try:
        with _futures.ThreadPoolExecutor(max_workers=1) as ex:
            future = ex.submit(fn)
            return future.result(timeout=timeout)
    except _futures.TimeoutError:
        logger.warning(f"  {name} TIMED OUT after {timeout}s — will compute on demand")
        return None
    except Exception as e:
        logger.warning(f"  {name} FAILED: {e} — will compute on demand")
        return None

_cache_fns = [
    ("rf", make_feature_importance_chart, 60),
    ("matched", make_matched_comparison, 60),
    ("rarefaction", make_rarefaction_chart, 60),
    ("amr_trends", make_temporal_trends_chart, 60),
    ("inc_trends", make_inc_trends_chart, 60),
    ("amr_cooccur", make_amr_cooccurrence_chart, 120),
    ("umap_mob", lambda: make_umap_chart("mobility"), 120),
    ("umap_genus", lambda: make_umap_chart("genus"), 120),
    ("simpson", make_simpson_paradox_table, 60),
    ("global_map", make_global_map, 60),
    ("country_mob", make_country_mobility_chart, 60),
    ("country_inc", make_country_inc_chart, 60),
    ("temporal_anim", make_temporal_animation, 60),
    ("host_dist", make_host_distribution_chart, 60),
    ("host_mob", make_host_mobility_chart, 60),
    ("host_inc", make_host_inc_heatmap, 60),
    ("host_amr", make_host_amr_heatmap, 120),
    ("is_family", make_is_family_chart, 60),
    ("is_mob", make_is_mobility_chart, 60),
    ("is_inc", make_is_inc_heatmap, 60),
    ("integron_sec", _build_integron_section, 120),
    ("comob_sec", _build_comob_section, 120),
    ("retromob_sec", _build_retromob_section, 120),
    ("kpc_sec", _build_kpc_section, 120),
    ("integron_ml_sec", _build_integron_ml_section, 180),
    # warms db.pling_summary; the section itself is built with the Analytics tab
    ("pling_summary", lambda: (db.pling_summary(PLING_TABLE_MIN), True)[1], 60),
]
for _name, _fn, _timeout in _cache_fns:
    _t0 = _time.time()
    logger.info(f"  {_name}...")
    _CACHE[_name] = _compute_with_timeout(_name, _fn, _timeout)
    logger.info(f"  {_name} done ({_time.time() - _t0:.1f}s)")

# For sections that timed out, show a placeholder
_TIMEOUT_MSG = html.P("This section is still loading. Please refresh in a few minutes.",
                       className="text-muted", style={"padding": "2rem", "textAlign": "center"})

def _cached_or_fallback(key):
    """Return cached value, or a placeholder if it timed out."""
    val = _CACHE.get(key)
    return val if val is not None else _TIMEOUT_MSG

# Override all heavy functions to return cached results
make_feature_importance_chart = lambda: _cached_or_fallback("rf")
make_matched_comparison = lambda: _cached_or_fallback("matched")
make_rarefaction_chart = lambda: _cached_or_fallback("rarefaction")
make_temporal_trends_chart = lambda: _cached_or_fallback("amr_trends")
make_inc_trends_chart = lambda: _cached_or_fallback("inc_trends")
make_amr_cooccurrence_chart = lambda: _cached_or_fallback("amr_cooccur")
make_umap_chart = lambda c="mobility": _cached_or_fallback("umap_mob") if c == "mobility" else _cached_or_fallback("umap_genus")
make_simpson_paradox_table = lambda: _cached_or_fallback("simpson")
make_global_map = lambda: _cached_or_fallback("global_map")
make_country_mobility_chart = lambda: _cached_or_fallback("country_mob")
make_country_inc_chart = lambda: _cached_or_fallback("country_inc")
make_temporal_animation = lambda: _cached_or_fallback("temporal_anim")
make_host_distribution_chart = lambda: _cached_or_fallback("host_dist")
make_host_mobility_chart = lambda: _cached_or_fallback("host_mob")
make_host_inc_heatmap = lambda: _cached_or_fallback("host_inc")
make_host_amr_heatmap = lambda: _cached_or_fallback("host_amr")
make_is_family_chart = lambda: _cached_or_fallback("is_family")
make_is_mobility_chart = lambda: _cached_or_fallback("is_mob")
make_is_inc_heatmap = lambda: _cached_or_fallback("is_inc")
_build_integron_section = lambda: _cached_or_fallback("integron_sec")
_build_comob_section = lambda: _cached_or_fallback("comob_sec")
_build_retromob_section = lambda: _cached_or_fallback("retromob_sec")
_build_kpc_section = lambda: _cached_or_fallback("kpc_sec")
_build_integron_ml_section = lambda: _cached_or_fallback("integron_ml_sec")

_cached_count = sum(1 for v in _CACHE.values() if v is not None)
logger.info(f"Pre-computed {_cached_count}/{len(_CACHE)} charts. Tabs will load instantly.")

# Build the tabs now, so that the first visitor does not wait for them.
for _tab in KEPT_TABS:
    try:
        _kept_tab(_tab)
    except Exception as e:      # the tab is then built when it is first opened
        logger.warning(f"  tab {_tab} not built at startup: {e}")
logger.info(f"Built {len(_kept_tabs)}/{len(KEPT_TABS)} tabs.")

# ---------------------------------------------------------------------------
# Run
# ---------------------------------------------------------------------------
if __name__ == "__main__":
    port = int(os.environ.get("PORT", 8050))
    debug = os.environ.get("DASH_DEBUG", "true").lower() == "true"
    app.run(debug=debug, host="0.0.0.0", port=port)
