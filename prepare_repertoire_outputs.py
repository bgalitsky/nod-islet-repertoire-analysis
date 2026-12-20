from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, MaxNLocator
import numpy as np
import pandas as pd

LIBRARIES = ["lib4", "lib3", "lib2"]
MOUSE_LABELS = ["lib4 · 9 weeks", "lib3 · 11 weeks", "lib2 · 14 weeks"]
COLORS = {"TCR": "#216770", "BCR": "#A54F27"}
INK = "#162937"
FADED = "#4E6472"
GRID = "#DDE6EB"


def write_tables(work_dir, output_dir):
    islets = pd.read_csv(work_dir / "islet_metrics.csv")
    keys = ["rna_islet_id", "library", "age_weeks", "islet", "islet_barcode"]
    qc = ["bcr_detected", "tcr_detected", "bcr_depth_ge100", "tcr_depth_ge100"]
    islets = islets[keys + qc + [c for c in islets.columns if c not in keys + qc]]
    for chain in ["bcr", "tcr"]:
        for field in ("total_umis", "detected_clones", "top_clone_umis", "top_clone_islets",
                      "top_clone_total_umis"):
            col = f"{field}_{chain}"
            islets[col] = islets[col].astype("Int64")
    assert len(islets) == 231 and islets.rna_islet_id.is_unique
    assert (islets.library + "_" + islets.islet_barcode).eq(islets.rna_islet_id).all()
    islets.to_csv(output_dir / "NOD_islet_repertoire_metrics.csv", index=False, float_format="%.8g")

    lineage = pd.read_csv(work_dir / "lineage_metrics.csv")
    lineage["eligible_for_test"] = lineage.permutation_p.notna()
    lineage["clustered_at_q_lt_0_05"] = lineage.bh_q_by_tree_version.lt(.05).astype("boolean")
    lineage.loc[~lineage.eligible_for_test, "clustered_at_q_lt_0_05"] = pd.NA
    sensitivity = pd.read_csv(work_dir / "lineage_support_sensitivity.csv").query(
        "min_group_umis == 20"
    ).assign(variant="trim").rename(columns={
        "groups": "private_groups_ge20_umis",
        "ratio": "within_over_expected_ge20_umis",
        "p": "permutation_p_ge20_umis",
        "q": "bh_q_ge20_umis",
    })
    sensitivity_fields = ["private_groups_ge20_umis", "within_over_expected_ge20_umis",
                          "permutation_p_ge20_umis", "bh_q_ge20_umis"]
    lineage = lineage.merge(
        sensitivity[["clone_id", "variant"] + sensitivity_fields],
        on=["clone_id", "variant"], how="left", validate="one_to_one"
    )
    lineage["private_groups_ge20_umis"] = lineage.private_groups_ge20_umis.astype("Int64")
    position = ["clone_id", "library", "age_weeks", "variant", "clone_islets", "total_clone_umis",
                "observed_tree_tips", "tree_islets", "distinct_mutation_groups",
                "shared_mutation_groups", "private_mutation_groups",
                "islets_with_repeated_private_groups", "aln_len", "parsimony_score",
                "eligible_for_test", "within_islet_mean_mutations", "label_shuffle_expected_mutations",
                "within_over_expected", "permutation_p", "bh_q_by_tree_version",
                "clustered_at_q_lt_0_05"]
    lineage = lineage[position + sensitivity_fields].sort_values(
        ["variant", "eligible_for_test", "bh_q_by_tree_version", "age_weeks", "clone_id"],
        ascending=[False, False, True, True, True]
    )
    assert len(lineage) == 574 and not lineage.duplicated(["clone_id", "variant"]).any()
    lineage.to_csv(output_dir / "NOD_BCR_lineage_tests.csv", index=False, float_format="%.8g")
    return islets, lineage


def format_axis(ax):
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0, pad=5, labelcolor=INK)
    ax.set_axisbelow(True)


def plot_spread(ax, spread):
    high = spread.loc[spread.min_clone_umis.eq(100)]
    centers = np.arange(len(LIBRARIES))
    for receptor, offset in [("TCR", -.19), ("BCR", .19)]:
        rows = high.loc[high.receptor.eq(receptor)].set_index("library").loc[LIBRARIES]
        ax.bar(centers + offset, rows.shared_clone_fraction, width=.33,
               color=COLORS[receptor], label=receptor)
        for x, row in zip(centers + offset, rows.itertuples()):
            ax.text(x, row.shared_clone_fraction + .035, f"{row.shared_clones}/{row.clones}",
                    ha="center", va="bottom", color=INK, fontsize=9, fontweight="medium")
    ax.set_ylim(0, 1.16)
    ax.set_yticks(np.linspace(0, 1, 5))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_xticks(centers, MOUSE_LABELS)
    ax.set_title("A   Clone sharing across islets", loc="left", fontweight="bold", pad=15)
    ax.set_ylabel("Clones detected in two or more islets")
    ax.grid(axis="y", color=GRID, lw=.7)
    ax.legend(loc="upper left", bbox_to_anchor=(0, 1.025), ncols=2, frameon=False,
              handlelength=1.1, handletextpad=.45, borderaxespad=0, fontsize=9)
    format_axis(ax)


def plot_dominance(ax, islets):
    rng = np.random.default_rng(20261210)
    for pos, library in enumerate(LIBRARIES):
        for receptor, offset in [("TCR", -.18), ("BCR", .18)]:
            chain = receptor.lower()
            keep = islets.library.eq(library) & islets[f"{chain}_depth_ge100"]
            values = islets.loc[keep, f"top_clone_share_{chain}"]
            center = pos + offset
            xs = center + rng.uniform(-.12, .12, len(values))
            ax.scatter(xs, values, s=24, color=COLORS[receptor], alpha=.58,
                       linewidth=.35, edgecolor="white", zorder=3)
            ax.hlines(values.median(), center - .13, center + .13, color=INK, lw=2.1, zorder=4)
    ax.axhline(.5, linestyle=(0, (4, 3)), color=FADED, lw=1.05, zorder=2)
    ax.set_ylim(0, 1.035)
    ax.set_xlim(-.48, 2.48)
    ax.set_yticks(np.linspace(0, 1, 5))
    ax.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    ax.set_xticks(np.arange(len(LIBRARIES)), MOUSE_LABELS)
    ax.set_title("B   Dominant clones within individual islets", loc="left", fontweight="bold", pad=15)
    ax.set_ylabel("Share of islet UMIs in its largest clone")
    ax.grid(axis="y", color=GRID, lw=.7)
    format_axis(ax)


def plot_tree(ax, inputs, lineage):
    example = "BCR3_494"
    nodes = inputs["nodes.tsv"].query("clone_id == @example and variant == 'trim'")
    leaves = inputs["leaves.tsv"].query("clone_id == @example and variant == 'trim'")
    metrics = lineage.query("clone_id == @example and variant == 'trim'").iloc[0]
    children = defaultdict(list)
    for row in nodes.itertuples(index=False):
        if pd.notna(row.parent_id):
            children[int(row.parent_id)].append(row.node_id)
    root = nodes.loc[nodes.is_germline.eq(1), "node_id"].item()
    distance = nodes.set_index("node_id").n_mut_from_germline_path.to_dict()
    tip_islet = leaves.set_index("node_id").islet.to_dict()
    tick = 0
    height = {}

    def arrange(node):
        nonlocal tick
        if node in children:
            for child in sorted(children[node]):
                arrange(child)
            child_positions = [height[child] for child in children[node]]
            height[node] = (min(child_positions) + max(child_positions)) / 2
        else:
            height[node] = tick
            tick += 1

    arrange(root)
    for parent, kids in children.items():
        ys = [height[child] for child in kids]
        ax.vlines(distance[parent], min(ys), max(ys), color="#8497A4", lw=1.15)
        for child in kids:
            ax.hlines(height[child], distance[parent], distance[child], color="#8497A4", lw=1.15)
    ax.scatter([0], [height[root]], s=36, color=INK, zorder=3, marker="D")
    colored_islets = sorted(set(tip_islet.values()), key=lambda x: int(x.split("islet")[-1]))
    palette = ["#4674B5", "#8B52A0", "#249478", "#C88D1E", "#AD402D"]
    legend = []
    for islet, color in zip(colored_islets, palette):
        tips = [n for n, label in tip_islet.items() if label == islet]
        ax.scatter([distance[n] for n in tips], [height[n] for n in tips],
                   color=color, s=26, zorder=4, edgecolor="white", linewidth=.45)
        number = islet.split("islet")[-1]
        legend.append(Line2D([], [], marker="o", markersize=6, lw=0, color=color,
                             label=f"Islet {number}   ({len(tips)} {'tip' if len(tips) == 1 else 'tips'})"))
    ax.legend(handles=legend, loc="center left", bbox_to_anchor=(1.03, .57),
              title="lib3 islets", frameon=False, handletextpad=.5, labelspacing=.65)
    ax.set_title("C   BCR variants cluster by islet within a shared clone", loc="left",
                 fontweight="bold", pad=24)
    ax.text(0, 1.025, (
        f"{example} appeared in {metrics.tree_islets} islets. Same-islet variants averaged "
        f"{metrics.within_islet_mean_mutations:.2f} mutations apart, versus "
        f"{metrics.label_shuffle_expected_mutations:.2f} under shuffled islet labels."
    ), transform=ax.transAxes, ha="left", va="bottom", color=FADED, fontsize=10)
    ax.text(.013, height[root] + 1.1, "Germline", color=FADED, fontsize=8.5)
    ax.set_xlim(-.15, max(distance.values()) + .7)
    ax.set_ylim(-1.3, tick + .2)
    ax.set_yticks([])
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=12))
    ax.set_xlabel("Mutations along the reconstructed path from germline")
    ax.grid(axis="x", color=GRID, lw=.65, alpha=.7)
    format_axis(ax)


def make_figure(islets, lineage, spread, inputs, output_dir):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
        "axes.labelcolor": INK, "axes.titlesize": 13, "figure.facecolor": "white",
        "savefig.facecolor": "white",
    })
    fig = plt.figure(figsize=(12.1, 9.0), dpi=190)
    grid = fig.add_gridspec(2, 2, left=.08, right=.965, bottom=.13, top=.835,
                            hspace=.65, wspace=.28, height_ratios=[1, 1.13])
    plot_spread(fig.add_subplot(grid[0, 0]), spread)
    plot_dominance(fig.add_subplot(grid[0, 1]), islets)
    tree_grid = grid[1, :].subgridspec(1, 6, wspace=0)
    plot_tree(fig.add_subplot(tree_grid[0, :5]), inputs, lineage)
    fig.text(.08, .95, "Immune repertoires across individual NOD islets",
             fontsize=21, fontweight="bold", ha="left", va="center")
    fig.text(.08, .908, "Receptor profiles from three mice. Each library comes from one mouse.",
             color=FADED, fontsize=11, ha="left")
    fig.text(.08, .057, "A includes clones with ≥100 UMIs in a mouse. B includes islets with ≥100 UMIs "
             "for that receptor. Each dot is an islet and each bar marks its group median.",
             color=FADED, fontsize=8.5)
    fig.text(.08, .035, "C uses the trimmed lineage tree. UMIs count captured receptor RNA molecules.",
             color=FADED, fontsize=8.5)
    fig.savefig(output_dir / "NOD_islet_repertoire.png")
    plt.close(fig)


def write_repertoire_outputs(inputs, work_dir, output_dir):
    output_dir.mkdir(parents=True, exist_ok=True)
    islets, lineage = write_tables(work_dir, output_dir)
    spread = pd.read_csv(work_dir / "clone_spread.csv")
    make_figure(islets, lineage, spread, inputs, output_dir)
