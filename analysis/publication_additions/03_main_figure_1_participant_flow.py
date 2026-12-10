"""Publication participant-flow diagram for the frozen FULL14 analysis.

The figure uses the audited, outcome-blind sample counts already produced by the
analysis pipeline. It does not recalculate eligibility, outcomes, or models.
"""

from pathlib import Path
import sys

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch, FancyBboxPatch


SKILL = Path("external_dependencies/nature_figure_scripts")
sys.path.insert(0, str(SKILL))
from audit_panel_alignment import require_matplotlib_panel_alignment


ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "figures/manuscript_locked"
QA = ROOT / "metadata/manuscript_format/figure_qa/locked"
OUT.mkdir(parents=True, exist_ok=True)
QA.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": 8.0,
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "svg.fonttype": "none",
        "savefig.facecolor": "white",
    }
)


# Frozen counts. These values are deliberately explicit so a visual revision
# cannot silently alter the analytic cohort.
FLOW = [
    {
        "included": ("NHANES 2005–2014", "n = 50,965"),
        "excluded": ("Excluded", "Age outside 30–79 years", "n = 29,433"),
    },
    {
        "included": ("Age 30–79 years", "n = 21,532"),
        "excluded": ("Excluded", "Unreliable or missing day-1 recall", "n = 2,075"),
    },
    {
        "included": ("Reliable day-1 dietary recall", "n = 19,457"),
        "excluded": (
            "Excluded",
            "Mortality linkage ineligible or",
            "follow-up ≤0 months",
            "n = 28",
        ),
    },
    {
        "included": ("Mortality linkage and follow-up >0 months", "n = 19,429"),
        "excluded": ("Excluded", "Incomplete core dietary-score inputs", "n = 2"),
    },
    {
        "included": ("Core dietary-score inputs available", "n = 19,427"),
        "excluded": ("Excluded", "CKM stage unavailable", "n = 3,552"),
    },
    {
        "included": ("Official CKM stage 0–4 available", "n = 15,875"),
        "excluded": ("Excluded", "At least one formal index unavailable", "n = 346"),
    },
    {
        "included": ("All 14 dietary indices available", "n = 15,529"),
        "excluded": None,
    },
]

BRANCHES = [
    {
        "line_x": 0.250,
        "excluded_x": 0.025,
        "excluded": ("Excluded", "Incomplete association", "covariates", "n = 1,838"),
        "final": (
            "Final association common sample",
            "n = 13,691",
            "All-cause deaths = 1,609; CVD deaths = 462",
        ),
    },
    {
        "line_x": 0.750,
        "excluded_x": 0.785,
        "excluded": ("Excluded", "Incomplete prediction", "covariates", "n = 315"),
        "final": (
            "Final prediction common sample",
            "n = 15,214",
            "All-cause deaths = 1,652; CVD deaths = 470",
        ),
    },
]


fig, ax = plt.subplots(figsize=(7.20, 7.65))  # approximately 183 mm wide
ax.set_xlim(0, 1)
ax.set_ylim(0, 1)
ax.axis("off")

COLORS = {
    "included_face": "#F5F6F7",
    "excluded_face": "#FFF4E6",
    "final_face": "#EAF4EA",
    "edge": "#4A4F53",
    "arrow": "#7B8389",
    "text": "#16191B",
}


def draw_box(x, y, w, h, lines, face, fontsize=7.8, bold_first=False, linewidth=0.8):
    """Draw a restrained rounded box with evenly spaced text lines."""
    patch = FancyBboxPatch(
        (x, y - h / 2),
        w,
        h,
        boxstyle="round,pad=0.006,rounding_size=0.009",
        facecolor=face,
        edgecolor=COLORS["edge"],
        linewidth=linewidth,
    )
    ax.add_patch(patch)

    n_lines = len(lines)
    if n_lines == 2:
        offsets = (0.012, -0.016)
    elif n_lines == 3:
        offsets = (0.022, 0.000, -0.024)
    elif n_lines == 4:
        offsets = (0.024, 0.008, -0.008, -0.026)
    else:
        offsets = tuple((n_lines - 1 - 2 * i) * 0.012 for i in range(n_lines))

    for i, (line, dy) in enumerate(zip(lines, offsets)):
        ax.text(
            x + w / 2,
            y + dy,
            line,
            ha="center",
            va="center",
            fontsize=fontsize,
            fontweight="semibold" if (bold_first and i == 0) else "normal",
            color=COLORS["text"],
        )
    return patch


def draw_arrow(start, end, linewidth=0.72):
    """Draw the open, low-salience arrow style used throughout the flow."""
    arrow = FancyArrowPatch(
        start,
        end,
        arrowstyle="-|>",
        mutation_scale=10,
        linewidth=linewidth,
        edgecolor=COLORS["arrow"],
        facecolor="white",
        shrinkA=0,
        shrinkB=0,
        joinstyle="miter",
    )
    ax.add_patch(arrow)
    return arrow


# Main eligibility pathway. Every exclusion is aligned with the sample from
# which it is removed, following the user-provided and STROBE-style reading order.
main_x, main_w, box_h = 0.105, 0.49, 0.064
excluded_x, excluded_w = 0.665, 0.295
main_y = [0.950, 0.852, 0.754, 0.656, 0.558, 0.460, 0.362]

for i, (step, y) in enumerate(zip(FLOW, main_y)):
    draw_box(
        main_x,
        y,
        main_w,
        box_h,
        step["included"],
        COLORS["included_face"],
        fontsize=8.0,
        bold_first=(i == 0),
    )
    if i:
        draw_arrow(
            (main_x + main_w / 2, main_y[i - 1] - box_h / 2 - 0.004),
            (main_x + main_w / 2, y + box_h / 2 + 0.004),
        )
    if step["excluded"] is not None:
        draw_box(
            excluded_x,
            y,
            excluded_w,
            box_h,
            step["excluded"],
            COLORS["excluded_face"],
            fontsize=7.0,
            bold_first=True,
            linewidth=0.72,
        )
        draw_arrow(
            (main_x + main_w + 0.006, y),
            (excluded_x - 0.008, y),
            linewidth=0.68,
        )


# The cohort with all 14 indices is shared. The two terminal branches then show
# the distinct complete-case exclusions for association and prediction. The
# exclusion boxes sit outside their respective branches, leaving the centre
# visually open and aligning each vertical branch with its final sample box.
source_x = main_x + main_w / 2
source_y = main_y[-1] - box_h / 2 - 0.004
junction_y = 0.252
branch_line_x = [branch["line_x"] for branch in BRANCHES]

draw_arrow((source_x, source_y), (source_x, junction_y))
ax.plot(
    [branch_line_x[0], branch_line_x[1]],
    [junction_y, junction_y],
    color=COLORS["arrow"],
    linewidth=0.72,
    solid_capstyle="butt",
)

branch_box_y = 0.180
branch_box_h = 0.070
branch_excl_w = 0.190
final_y = 0.070
final_h = 0.082

for i, branch in enumerate(BRANCHES):
    line_x = branch["line_x"]
    excluded_branch_x = branch["excluded_x"]
    final_x = 0.035 if i == 0 else 0.535
    final_w = 0.430
    draw_arrow((line_x, junction_y), (line_x, final_y + final_h / 2 + 0.004))
    draw_box(
        excluded_branch_x,
        branch_box_y,
        branch_excl_w,
        branch_box_h,
        branch["excluded"],
        COLORS["excluded_face"],
        fontsize=6.4,
        bold_first=True,
        linewidth=0.72,
    )
    if i == 0:
        draw_arrow(
            (line_x - 0.004, branch_box_y),
            (excluded_branch_x + branch_excl_w + 0.006, branch_box_y),
            linewidth=0.68,
        )
    else:
        draw_arrow(
            (line_x + 0.004, branch_box_y),
            (excluded_branch_x - 0.006, branch_box_y),
            linewidth=0.68,
        )
    draw_box(
        final_x,
        final_y,
        final_w,
        final_h,
        branch["final"],
        COLORS["final_face"],
        fontsize=7.2,
        bold_first=True,
        linewidth=0.86,
    )


fig.subplots_adjust(left=0.015, right=0.985, top=0.992, bottom=0.012)
require_matplotlib_panel_alignment(
    fig,
    json_out=QA / "Main_Figure_1_Participant_Flow.alignment.json",
    overlay_svg=QA / "Main_Figure_1_Participant_Flow.alignment.svg",
    strict=True,
)
fig.savefig(OUT / "Main_Figure_1_Participant_Flow.pdf", bbox_inches="tight")
fig.savefig(
    OUT / "Main_Figure_1_Participant_Flow.tiff",
    dpi=600,
    bbox_inches="tight",
    pil_kwargs={"compression": "tiff_lzw"},
)
plt.close(fig)
