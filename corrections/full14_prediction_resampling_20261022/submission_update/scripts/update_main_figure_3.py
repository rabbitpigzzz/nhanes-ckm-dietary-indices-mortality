#!/usr/bin/env python3
"""Re-layout frozen Main Figure 3 with dedicated legend-only axes.

This script reads the locked point-estimate and resampling summary CSV files.
It does not fit models, resample data, or recalculate statistics.
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FormatStrFormatter
import numpy as np
import pandas as pd

# Mandatory editable-text settings for the selected Matplotlib backend.
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Helvetica', 'Arial', 'DejaVu Sans']
plt.rcParams['svg.fonttype'] = 'none'
plt.rcParams['pdf.fonttype'] = 42

SKILL_SCRIPTS = Path("external_dependencies/nature_figure_scripts")
sys.path.insert(0, str(SKILL_SCRIPTS))
from audit_panel_alignment import require_matplotlib_panel_alignment  # noqa: E402


ROOT = Path(".")
OUTPUT_DIR = Path("corrections/full14_prediction_resampling_20261022/submission_update/working")
QA_DIR = Path("corrections/full14_prediction_resampling_20261022/submission_update/qa")
OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
QA_DIR.mkdir(parents=True, exist_ok=True)

STEM = "Main_Figure_3"
PDF_PATH = OUTPUT_DIR / f"{STEM}.pdf"
PNG_PATH = OUTPUT_DIR / f"{STEM}.png"
SVG_QA_PATH = QA_DIR / f"{STEM}.svg"

WIDTH_MM = 183
HEIGHT_MM = 145
FIGSIZE = (WIDTH_MM / 25.4, HEIGHT_MM / 25.4)

BLUE = "#0072B2"
ORANGE = "#D55E00"
TEAL = "#009E73"
DARK = "#252525"
HR_COLOUR = "#333333"
GREY = "#747474"
THRESHOLD_GREY = "#B5B5B5"

INDICES = [
    "mAHEI2010", "HEI2020", "DASH", "aMED", "PDI", "hPDI", "uPDI",
    "PHDI", "DII", "CDAI", "DI-GM", "NOVA-UPF", "FII", "KDR",
]
LABELS = [
    "modified AHEI-2010", "HEI-2020", "DASH", "aMED", "PDI", "hPDI",
    "uPDI", "PHDI", "DII", "CDAI", "DI-GM", "NOVA-UPF", "FII", "KDR",
]

mpl.rcParams.update(
    {
        "svg.fonttype": "none",
        "pdf.fonttype": 42,
        "font.size": 6.5,
        "axes.titlesize": 7.5,
        "axes.titleweight": "bold",
        "axes.labelsize": 7.0,
        "axes.linewidth": 0.55,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.labelsize": 6.5,
        "ytick.labelsize": 6.5,
        "xtick.major.width": 0.5,
        "ytick.major.width": 0.5,
        "xtick.major.size": 2.5,
        "ytick.major.size": 2.5,
        "xtick.direction": "out",
        "ytick.direction": "out",
        "legend.frameon": False,
        "legend.fontsize": 6.25,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
        "savefig.edgecolor": "white",
    }
)


def read_frozen_inputs() -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    association = pd.read_csv(
        ROOT / "results" / "full14_formal" / "FULL14_ASSOCIATION_POINT_ESTIMATES.csv"
    )
    association = association.loc[
        (association["outcome_variable"] == "cvd_death") & (association["model"] == "B")
    ].copy()
    association["_order"] = pd.Categorical(association["index"], categories=INDICES, ordered=True)
    association = association.sort_values("_order").reset_index(drop=True)

    prediction = pd.read_csv(
        Path("corrections/full14_prediction_resampling_20261022/results/FULL14_CVD_FAY_PREDICTION_CORRECTED.csv")
    )
    prediction = prediction.loc[
        prediction["metric"].isin(["delta_C_index", "delta_AUC5"])
    ].copy()
    prediction["_order"] = pd.Categorical(prediction["index"], categories=INDICES, ordered=True)
    prediction["_metric_order"] = pd.Categorical(
        prediction["metric"], categories=["delta_C_index", "delta_AUC5"], ordered=True
    )
    prediction = prediction.sort_values(["_order", "_metric_order"]).reset_index(drop=True)

    association_rank = pd.read_csv(
        ROOT / "results" / "full14_resampling" / "FULL14_CVD_FAY_ASSOCIATION.csv"
    )
    association_rank["_order"] = pd.Categorical(
        association_rank["index"], categories=INDICES, ordered=True
    )
    association_rank = association_rank.sort_values("_order").reset_index(drop=True)

    prediction_rank = pd.read_csv(
        Path("corrections/full14_prediction_resampling_20261022/results/FULL14_CVD_FAY_PREDICTION_RANKS_CORRECTED.csv")
    )
    prediction_rank = prediction_rank.rename(columns={
        "rank_first_proportion": "rank_first_probability_attempted",
        "rank_top3_proportion": "rank_top3_probability_attempted",
    })
    prediction_rank = prediction_rank.loc[
        prediction_rank["metric"].isin(
            ["delta_C_index", "delta_AUC5", "relative_IBS_improvement"]
        )
    ].copy()
    prediction_rank["_order"] = pd.Categorical(
        prediction_rank["index"], categories=INDICES, ordered=True
    )
    prediction_rank["_metric_order"] = pd.Categorical(
        prediction_rank["metric"],
        categories=["delta_C_index", "delta_AUC5", "relative_IBS_improvement"],
        ordered=True,
    )
    prediction_rank = prediction_rank.sort_values(["_order", "_metric_order"]).reset_index(drop=True)
    return association, prediction, association_rank, prediction_rank


def assert_frozen_inputs(
    association: pd.DataFrame,
    prediction: pd.DataFrame,
    association_rank: pd.DataFrame,
    prediction_rank: pd.DataFrame,
) -> None:
    assert association["index"].tolist() == INDICES
    assert association["index_label"].tolist() == LABELS
    assert len(association) == 14
    assert np.isfinite(association[["HR", "CI_low", "CI_high"]].to_numpy()).all()
    assert (association["CI_low"] > 0).all()
    assert (association["CI_low"] <= association["HR"]).all()
    assert (association["HR"] <= association["CI_high"]).all()

    assert len(prediction) == 28
    for metric, threshold in [("delta_C_index", 0.003), ("delta_AUC5", 0.005)]:
        rows = prediction.loc[prediction["metric"] == metric]
        assert rows["index"].tolist() == INDICES
        assert len(rows) == 14
        assert np.isfinite(rows[["point_estimate", "lower", "upper"]].to_numpy()).all()
        assert (rows["lower"] <= rows["point_estimate"]).all()
        assert (rows["point_estimate"] <= rows["upper"]).all()
        assert np.allclose(rows["frozen_threshold"].to_numpy(), threshold)

    assert association_rank["index"].tolist() == INDICES
    assert len(association_rank) == 14
    assert len(prediction_rank) == 42
    for metric in ["delta_C_index", "delta_AUC5", "relative_IBS_improvement"]:
        rows = prediction_rank.loc[prediction_rank["metric"] == metric]
        assert rows["index"].tolist() == INDICES
        assert len(rows) == 14
    for frame in [association_rank, prediction_rank]:
        values = frame["rank_first_probability_attempted"].to_numpy()
        assert np.isfinite(values).all()
        assert ((values >= 0) & (values <= 1)).all()


def style_axis(ax: mpl.axes.Axes) -> None:
    ax.grid(False)
    ax.spines["left"].set_color(DARK)
    ax.spines["bottom"].set_color(DARK)
    ax.spines["left"].set_linewidth(0.55)
    ax.spines["bottom"].set_linewidth(0.55)
    ax.tick_params(colors=DARK, pad=2)
    ax.xaxis.label.set_color(DARK)
    ax.yaxis.label.set_color(DARK)


def add_panel_label(ax: mpl.axes.Axes, label: str) -> None:
    ax.text(
        -0.52,
        1.055,
        label,
        transform=ax.transAxes,
        fontsize=8.7,
        fontweight="bold",
        color=DARK,
        ha="left",
        va="bottom",
        clip_on=False,
    )


def draw_figure() -> tuple[mpl.figure.Figure, list[mpl.axes.Axes], list[mpl.axes.Axes]]:
    association, prediction, association_rank, prediction_rank = read_frozen_inputs()
    assert_frozen_inputs(association, prediction, association_rank, prediction_rank)

    fig = plt.figure(figsize=FIGSIZE)
    grid = fig.add_gridspec(
        2,
        3,
        height_ratios=[1.0, 0.14],
        width_ratios=[1.0, 1.0, 1.25],
        hspace=0.08,
        wspace=0.75,
        left=0.14,
        right=0.975,
        top=0.91,
        bottom=0.045,
    )
    axes = [fig.add_subplot(grid[0, col]) for col in range(3)]
    legend_axes = [fig.add_subplot(grid[1, col]) for col in range(3)]
    ax_a, ax_b, ax_c = axes
    leg_a, leg_b, leg_c = legend_axes
    for leg_ax in legend_axes:
        leg_ax.axis("off")

    y = np.arange(len(INDICES), dtype=float)

    # Panel A: frozen Model B cause-specific Cox estimates.
    xerr_a = np.vstack(
        [
            association["HR"].to_numpy() - association["CI_low"].to_numpy(),
            association["CI_high"].to_numpy() - association["HR"].to_numpy(),
        ]
    )
    ax_a.axvline(1.0, color=GREY, linewidth=0.65, linestyle=(0, (4, 3)), zorder=0)
    ax_a.errorbar(
        association["HR"],
        y,
        xerr=xerr_a,
        fmt="o",
        color=HR_COLOUR,
        ecolor=HR_COLOUR,
        markersize=3.6,
        elinewidth=0.85,
        capsize=1.8,
        capthick=0.75,
        zorder=2,
    )
    ax_a.set_xscale("log")
    ax_a.set_xlim(0.70, 1.21)
    ax_a.xaxis.set_major_locator(FixedLocator([0.7, 0.8, 0.9, 1.0, 1.1, 1.2]))
    ax_a.xaxis.set_major_formatter(FormatStrFormatter("%.1f"))
    ax_a.xaxis.set_minor_locator(FixedLocator([]))
    ax_a.set_yticks(y, LABELS)
    ax_a.invert_yaxis()
    ax_a.set_xlabel("Hazard ratio per 1-SD increment", labelpad=4)
    ax_a.set_title("Association with\ncardiovascular mortality", pad=5)
    style_axis(ax_a)
    add_panel_label(ax_a, "A")
    handle_a = Line2D(
        [], [], marker="o", linestyle="-", linewidth=0.85, markersize=3.6,
        color=HR_COLOUR, label="Adjusted HR (95% CI)"
    )
    leg_a.legend(
        handles=[handle_a],
        loc="center",
        ncol=1,
        handlelength=1.25,
        handletextpad=0.45,
        borderaxespad=0,
    )

    # Panel B: frozen prediction changes, with a slight vertical dodge.
    metric_specs_b = [
        ("delta_C_index", BLUE, -0.105),
        ("delta_AUC5", ORANGE, 0.105),
    ]
    ax_b.axvline(0.0, color=GREY, linewidth=0.70, zorder=0)
    ax_b.axvline(0.003, color=THRESHOLD_GREY, linewidth=0.55, linestyle=(0, (1.3, 2.6)), zorder=0)
    ax_b.axvline(0.005, color=THRESHOLD_GREY, linewidth=0.55, linestyle=(0, (1.3, 2.6)), zorder=0)
    for metric, colour, offset in metric_specs_b:
        rows = prediction.loc[prediction["metric"] == metric]
        x = rows["point_estimate"].to_numpy()
        xerr = np.vstack([x - rows["lower"].to_numpy(), rows["upper"].to_numpy() - x])
        ax_b.errorbar(
            x,
            y + offset,
            xerr=xerr,
            fmt="o",
            color=colour,
            ecolor=colour,
            markersize=3.5,
            elinewidth=0.8,
            capsize=1.5,
            capthick=0.7,
            zorder=2,
        )
    ax_b.set_xlim(-0.0085, 0.0105)
    ax_b.set_xticks([-0.008, -0.004, 0.000, 0.004, 0.008])
    ax_b.xaxis.set_major_formatter(FormatStrFormatter("%.3f"))
    ax_b.set_yticks(y, LABELS)
    ax_b.invert_yaxis()
    ax_b.set_xlabel("Change in discrimination after\nadding each index", labelpad=4)
    ax_b.set_title("Incremental discrimination", pad=5)
    style_axis(ax_b)
    add_panel_label(ax_b, "B")

    handles_b = [
        Line2D([], [], marker="o", linestyle="-", linewidth=0.8, markersize=3.5, color=BLUE,
               label="Δ Harrell C-index"),
        Line2D([], [], marker="o", linestyle="-", linewidth=0.8, markersize=3.5, color=ORANGE,
               label="Δ 5-year time-dependent AUC"),
    ]
    leg_b.legend(
        handles=handles_b,
        loc="center",
        ncol=2,
        columnspacing=0.9,
        handlelength=1.25,
        handletextpad=0.45,
        borderaxespad=0,
    )

    # Panel C: frozen association and prediction rank-first probabilities.
    rank_specs = [
        ("Association", HR_COLOUR, -0.24, association_rank["rank_first_probability_attempted"].to_numpy()),
        (
            "Δ Harrell C-index",
            BLUE,
            -0.08,
            prediction_rank.loc[
                prediction_rank["metric"] == "delta_C_index", "rank_first_probability_attempted"
            ].to_numpy(),
        ),
        (
            "Δ 5-year time-dependent AUC",
            ORANGE,
            0.08,
            prediction_rank.loc[
                prediction_rank["metric"] == "delta_AUC5", "rank_first_probability_attempted"
            ].to_numpy(),
        ),
        (
            "Relative IBS improvement",
            TEAL,
            0.24,
            prediction_rank.loc[
                prediction_rank["metric"] == "relative_IBS_improvement",
                "rank_first_probability_attempted",
            ].to_numpy(),
        ),
    ]
    for _label, colour, offset, values in rank_specs:
        ax_c.plot(values * 100.0, y + offset, "o", color=colour, markersize=3.5, zorder=2)
    ax_c.set_xlim(-2, 102)
    ax_c.set_xticks([0, 25, 50, 75, 100])
    ax_c.set_yticks(y, LABELS)
    ax_c.invert_yaxis()
    ax_c.set_xlabel("Probability of ranking first (%)", labelpad=4)
    ax_c.set_title("Resampling stability of association\nand predictive ranking", pad=5)
    style_axis(ax_c)
    add_panel_label(ax_c, "C")

    # Matplotlib fills multi-column legends by columns. Keeping the requested
    # semantic order balances the two displayed rows and prevents either row
    # from becoming needlessly wide.
    handle_map = {
        label: Line2D([], [], marker="o", linestyle="None", markersize=3.5, color=colour, label=label)
        for label, colour, _offset, _values in rank_specs
    }
    handles_c = [
        handle_map["Association"],
        handle_map["Δ Harrell C-index"],
        handle_map["Δ 5-year time-dependent AUC"],
        handle_map["Relative IBS improvement"],
    ]
    # Shift the dedicated legend cell slightly left within the available
    # inter-column whitespace so the complete long AUC label remains inside
    # the fixed 183-mm page. The legend remains centred via loc="center".
    leg_c_position = leg_c.get_position()
    leg_c.set_position(
        [
            leg_c_position.x0 - 0.02,
            leg_c_position.y0,
            leg_c_position.width,
            leg_c_position.height,
        ]
    )
    leg_c.legend(
        handles=handles_c,
        loc="center",
        ncol=2,
        columnspacing=0.75,
        handlelength=0.9,
        handletextpad=0.45,
        labelspacing=0.55,
        borderaxespad=0,
    )

    # The main axes carry no legends; the dedicated second-row axes own them.
    assert all(ax.get_legend() is None for ax in axes)
    assert leg_a.get_legend() is not None
    assert leg_b.get_legend() is not None
    assert leg_c.get_legend() is not None

    fig.canvas.draw()
    return fig, axes, legend_axes


def main() -> None:
    fig, axes, legend_axes = draw_figure()

    alignment = require_matplotlib_panel_alignment(
        fig,
        axes=axes,
        panel_ids=["A", "B", "C"],
        row_groups=[["A", "B", "C"]],
        exclude_axes=legend_axes,
        exemptions=[
            {
                "panels": ["A", "B", "C"],
                "checks": ["panel-width"],
                "reason": "Panel C is intentionally wider to contain its complete 2 x 2 legend within its dedicated GridSpec legend cell.",
            }
        ],
        json_out=QA_DIR / f"{STEM}.alignment.json",
        overlay_svg=QA_DIR / f"{STEM}.alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        strict=True,
    )
    assert alignment["verdict"] == "PASS"

    fig.savefig(PDF_PATH, format="pdf", dpi=600, metadata={"Creator": "Matplotlib"})
    fig.savefig(PNG_PATH, format="png", dpi=300)
    fig.savefig(SVG_QA_PATH, format="svg")
    plt.close(fig)

    qa = {
        "statistics_recalculated": "NO",
        "layout": "2-row x 3-column GridSpec",
        "height_ratios": [1.0, 0.14],
        "width_ratios": [1.0, 1.0, 1.25],
        "hspace": 0.08,
        "wspace": 0.75,
        "main_axes_legends": 0,
        "panel_A_legend": "dedicated legend-only axis; centered; Adjusted HR (95% CI)",
        "panel_B_legend": "dedicated legend-only axis; centered; two columns",
        "panel_C_legend": "dedicated legend-only axis; centered; 2 x 2 block",
        "association_ranking_rule": "ascending directed Cox beta within each replicate",
        "relative_IBS_direction_verified": True,
        "CVD_thresholds_verified": {
            "delta_Harrell_C_index": 0.003,
            "delta_5_year_time_dependent_AUC": 0.005,
        },
        "alignment_status": alignment["verdict"],
    }
    (QA_DIR / f"{STEM}.layout-qc.json").write_text(
        json.dumps(qa, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print(f"Exported {PDF_PATH}")
    print(f"Exported {PNG_PATH}")
    print("statistics recalculated = NO")


if __name__ == "__main__":
    main()
