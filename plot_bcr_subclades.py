import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.colors import LinearSegmentedColormap, ListedColormap, Normalize, to_rgba
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import MaxNLocator
import numpy as np
import pandas as pd

from analyze_repertoire import AGES


INK = "#162B39"
MUTED = "#4A606E"
GRID = "#DCE6EC"
NO_CLONE = "#EEF1F4"
TOO_FEW = "#B7BFCB"
COLORS = ["#067C74", "#B95D26", "#75509E"]
LIBS = ["lib4", "lib3", "lib2"]
PROXIMITY = LinearSegmentedColormap.from_list(
    "mutational distance", ["#205966", "#79C5AF", "#F8E3A4", "#B95D26"]
)
DISTANCE_LIMIT = 12


def number(islet):
    return int(islet.rsplit("islet", 1)[1])


def headline(fig, title, subtitle):
    fig.text(.064, .942, title, size=23, weight="bold", color=INK, va="top")
    fig.text(.064, .879, subtitle, size=11, color=MUTED, va="top")


def footer(fig, lines, page):
    fig.add_artist(Line2D([.064, .936], [.079, .079], transform=fig.transFigure, color=GRID, lw=.8))
    for y, line in zip([.059, .039], lines):
        fig.text(.064, y, line, size=8.5, color=MUTED, va="center")
    fig.text(.936, .039, str(page), size=9, color=MUTED, va="center", ha="right")


def tidy_axis(ax, horizontal_grid=False):
    ax.spines[["top", "left", "right"]].set_visible(False)
    ax.spines["bottom"].set_color(GRID)
    ax.tick_params(length=0, pad=5, labelcolor=INK)
    ax.set_axisbelow(True)
    ax.grid(axis="y" if horizontal_grid else "x", color=GRID, lw=.75)


def draw_founders(ax, tree, clades, pair_rows, support):
    clades = clades.sort_values(["founder_mutations_from_root", "founder_node"])
    nodes = list(clades.founder_node)
    mrca = pair_rows.mrca_node.unique().item()
    base_depth = tree.depth[mrca]
    plotted = {mrca}
    color_by_group = {}
    sampled = set()
    for node, color, branch in zip(nodes, COLORS, clades.itertuples(index=False)):
        groups = {
            n for n in tree.desc_groups[node]
            if tree.groups[n][branch.islet]["umis"] >= support
        }
        sampled |= groups
        for observed in groups:
            written_path = tree.path[observed] - tree.path[mrca]
            plotted |= written_path
            for subnode in written_path - (tree.path[node] - {node}):
                color_by_group[subnode] = color
        assert node in plotted
    children = {
        node: [n for n in tree.group_children[node] if n in plotted]
        for node in plotted
    }
    y = {}
    row = 0

    def position(node):
        nonlocal row
        kids = children[node]
        for child in kids:
            position(child)
        if kids:
            y[node] = (min(y[k] for k in kids) + max(y[k] for k in kids)) / 2
        else:
            y[node] = row
            row += 1

    position(mrca)
    x = {node: tree.depth[node] - base_depth for node in plotted}
    for node, kids in children.items():
        if not kids:
            continue
        ax.vlines(x[node], min(y[k] for k in kids), max(y[k] for k in kids),
                  color=color_by_group.get(node, "#8397A4"), lw=1.15)
        for child in kids:
            ax.hlines(y[child], x[node], x[child], color=color_by_group.get(child, "#8397A4"), lw=1.3)
    for node in sampled - set(nodes):
        ax.scatter(x[node], y[node], color=color_by_group[node], marker="o",
                   facecolor="white", s=24, linewidth=1.05, zorder=3)
    ax.scatter(x[mrca], y[mrca], color=INK, marker="D", s=55, zorder=5)
    for node, color, letter in zip(nodes, COLORS, "ABC"):
        ax.scatter(x[node], y[node], color=color, marker="s", s=90, zorder=7,
                   edgecolor="white", linewidth=.7)
        ax.text(x[node], y[node], letter, size=6.2, color="white", ha="center",
                va="center", weight="bold", zorder=8)
    ax.set_xlim(-.35, max(x.values()) + .45)
    ax.set_ylim(-.9, row - .05)
    ax.set_yticks([])
    ax.set_xlabel("Mutation steps from the shared ancestor", fontsize=9.5)
    ax.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=8))
    tidy_axis(ax)
    return clades


def founder_page(trees, branches, pairs):
    fig = plt.figure(figsize=(14.5, 8.5))
    headline(fig, "Distinct BCR founder variants coexist in the same islet",
             "Two examples show how founder sequences can diverge from a shared ancestral genotype.")
    grid = fig.add_gridspec(1, 2, left=.064, right=.936, bottom=.33, top=.758, wspace=.23)
    examples = [
        ("BCR3_225", "Exp3_islet29", 10, "Three closely related founders"),
        ("BCR3_8", "Exp3_islet41", 20, "Two more divergent founders"),
    ]
    for panel, (clone, islet, support, title) in enumerate(examples):
        ax = fig.add_subplot(grid[0, panel])
        tree = trees[clone, "trim"]
        selected = branches.query("clone_id == @clone and islet == @islet and confirmed_in_full_tree")
        selected_pairs = pairs.query("clone_id == @clone and islet_a == @islet and same_islet")
        clades = draw_founders(ax, tree, selected, selected_pairs, support)
        key = clades.rna_islet_id.iloc[0]
        ax.set_title(title, loc="left", fontsize=14, fontweight="bold", pad=29)
        ax.text(0, 1.025, f"{clone}   |   Islet {number(islet)}   |   {key}",
                transform=ax.transAxes, ha="left", va="bottom", color=MUTED, size=9.5)
        left = ax.get_position().x0
        if panel == 0:
            desc = [
                "Each founder adds one substitution after the shared ancestor.",
                "Any two founders are two substitutions apart in the tree.",
            ]
        else:
            a, b = selected_pairs.iloc[0][["mutations_from_mrca_a", "mutations_from_mrca_b"]]
            desc = [
                f"The founders are {a} and {b} substitutions from the shared ancestor.",
                f"Their reconstructed sequences differ at {selected_pairs.founder_different_bases.item()} called bases.",
            ]
        for idx, line in enumerate(desc):
            fig.text(left, .239 - idx * .027, line, color=INK, size=9.5)
        group_column = f"groups_ge{support}_umis"
        counts = "   |   ".join(
            f"{letter}  {n} variants" for letter, n in zip("ABC", clades[group_column])
        )
        fig.text(left, .16, f"{counts}   (≥{support} UMIs per variant group)", color=MUTED, size=9)
    legend = [
        Line2D([], [], marker="D", color=INK, lw=0, markersize=6, label="Shared ancestor"),
        Line2D([], [], marker="s", color=COLORS[0], lw=0, markersize=7, label="Observed founder genotype"),
        Line2D([], [], marker="o", markerfacecolor="white", markeredgecolor=COLORS[0], lw=0,
               markersize=5, label="Other observed variant"),
    ]
    fig.legend(handles=legend, loc="lower left", bbox_to_anchor=(.06, .096), ncols=3, frameon=False,
               fontsize=9, handletextpad=.45, borderaxespad=0)
    footer(fig, ["Pruned views of trimmed trees. Shown branches have ≥0.80 overlap in descendant sequence IDs across tree versions.",
                 "Variant groups merge tree nodes separated by zero scored mutations. Barcodes name islets within a single mouse."], 1)
    return fig


def heatmap_matrix(profiles, islets, library):
    eligible = profiles.query("library == @library and clone_islets > 1")
    row_order = eligible.groupby("clone_id").agg(
        plotted=("mean_within_islet_mutation_distance", "count"), matched=("cross_version_clades", "sum"),
    ).query("plotted > 0").sort_values(["matched", "plotted"], ascending=False)
    clones = list(row_order.index)
    islet_names = sorted(islets.loc[islets.library.eq(library) & islets.bcr_detected, "islet"], key=number)
    cells = eligible.set_index(["clone_id", "islet"])
    assert cells.index.is_unique
    complete = pd.MultiIndex.from_product([clones, islet_names], names=cells.index.names)
    cells = cells.reindex(complete)
    shape = (len(clones), len(islet_names))
    raw = cells.mean_within_islet_mutation_distance.to_numpy().reshape(shape)
    detected = cells.n_observed_groups.notna().to_numpy().reshape(shape)
    branches = cells.cross_version_clades.fillna(0).to_numpy().reshape(shape)
    return clones, islet_names, raw, detected, branches


def heatmap_page(profiles, islets, library, page):
    clones, islet_names, distances, detected, branches = heatmap_matrix(profiles, islets, library)
    fig = plt.figure(figsize=(14.5, 8.5))
    headline(
        fig, f"BCR variant proximity in {library}  |  {AGES[library]} weeks",
        f"Rows show {len(clones)} shared BCR clones with a measurable variant pair. "
        f"Columns show all {len(islet_names)} BCR-detected islets in this mouse.",
    )
    ax = fig.add_axes([.107, .215, .828, .594])
    ax.imshow(detected.astype(int), cmap=ListedColormap([NO_CLONE, TOO_FEW]),
              vmin=0, vmax=1, aspect="auto", interpolation="nearest")
    image = ax.imshow(np.ma.masked_invalid(distances), cmap=PROXIMITY,
                      norm=Normalize(0, DISTANCE_LIMIT, clip=True), aspect="auto", interpolation="nearest")
    for marker, keep in [("o", branches == 1), ("D", branches >= 2)]:
        ys, xs = np.nonzero(keep)
        ax.scatter(xs, ys, s=12 if len(islet_names) > 40 else 22, c=INK, marker=marker,
                   edgecolors="white", linewidth=.5)
    ax.set_xticks(np.arange(len(islet_names)), [str(number(iso)) for iso in islet_names], rotation=90)
    ax.set_yticks(np.arange(len(clones)), clones)
    ax.tick_params(axis="x", labelsize=7.6, pad=2, length=0)
    ax.tick_params(axis="y", labelsize=7.7 if len(clones) >= 30 else 9, pad=4, length=0)
    ax.set_xlabel("Islet number", fontsize=9.5, labelpad=5)
    ax.set_ylabel("BCR clone", fontsize=9.5, labelpad=7)
    for spine in ax.spines.values():
        spine.set_visible(False)
    scale_ax = fig.add_axes([.619, .125, .316, .015])
    bar = fig.colorbar(image, cax=scale_ax, orientation="horizontal", ticks=[0, 3, 6, 9, 12])
    bar.outline.set_visible(False)
    bar.ax.tick_params(labelsize=8, length=0, pad=1)
    bar.ax.set_xticklabels(["0", "3", "6", "9", "12+"])
    scale_ax.xaxis.set_label_position("top")
    scale_ax.set_xlabel("Mean pairwise mutation steps within islet", size=9, labelpad=4)
    legend_items = [
        Patch(facecolor=NO_CLONE, label="Clone absent from tree tips"),
        Patch(facecolor=TOO_FEW, label="Fewer than two supported variants"),
        Line2D([], [], marker="o", lw=0, c=INK, markersize=4, label="One confirmed branch"),
        Line2D([], [], marker="D", lw=0, c=INK, markersize=4, label="Two or more confirmed branches"),
    ]
    fig.legend(handles=legend_items, ncols=2, loc="lower left", bbox_to_anchor=(.102, .096),
               frameon=False, handlelength=1, handletextpad=.55, columnspacing=1.3, fontsize=8.5)
    footer(fig, ["Distances count mutations on the trimmed tree between distinct variant groups with ≥10 UMIs each.",
                 "A confirmed branch contains only tips from the indicated islet and is recovered in both tree versions."], page)
    return fig


def grouping_page(islets):
    hit = islets.loc[islets.shared_clones_with_cross_version_clades.ge(2)].sort_values(
        ["shared_clones_with_cross_version_clades", "shared_clones_with_high_support_clades",
         "age_weeks", "islet"],
        ascending=[False, False, True, True],
    )
    group_size = len(hit)
    eligible = islets.loc[islets.multi_clone_comparison_eligible.eq(True)]
    control_count = eligible.shared_clones_with_cross_version_clades.eq(0).sum()
    one_count = eligible.shared_clones_with_cross_version_clades.eq(1).sum()
    fig = plt.figure(figsize=(14.5, 8.5))
    headline(
        fig, f"{group_size} islets carry confirmed branches from multiple BCR clones",
        f"Across {len(eligible)} islets with at least two eligible shared clones, "
        f"{group_size} had branches from several clones, {one_count} from one, and {control_count} from none.",
    )
    left = fig.add_axes([.263, .251, .27, .518])
    right = fig.add_axes([.624, .251, .303, .518])
    ys = np.arange(group_size)
    base = hit.shared_clones_with_cross_version_clades.astype(int).to_numpy()
    strict = hit.shared_clones_with_high_support_clades.astype(int).to_numpy()
    possible = hit.shared_clones_with_two_supported_groups.astype(int).to_numpy()
    left.barh(ys, base, height=.54, color="#93CBC1")
    left.barh(ys, strict, height=.54, color="#206D66")
    left.set_xlim(0, 3.46)
    left.set_title("Distinct clones with confirmed branches", loc="left", size=12, weight="bold", pad=14)
    left.set_xticks([0, 1, 2, 3])
    left.set_yticks(
        ys, [f"{r.library}   |   Islet {number(r.islet):02d}   |   {r.islet_barcode}"
             for r in hit.itertuples(index=False)]
    )
    left.set_ylim(group_size - .5, -.5)
    for y, count in zip(ys, base):
        left.text(count + .07, y, str(count), color=INK, va="center", size=9)
    right.barh(ys, possible, height=.54, color="#CDD7E2")
    right.set_ylim(group_size - .5, -.5)
    right.set_xlim(0, max(possible) + .5)
    right.set_title("Shared clones with enough variants to assess", loc="left", size=12, weight="bold", pad=14)
    right.set_yticks([])
    right.xaxis.set_major_locator(MaxNLocator(integer=True, nbins=8))
    tidy_axis(left)
    tidy_axis(right)
    legend = [
        Patch(facecolor="#206D66", label="Also confirmed at ≥20 UMIs per variant group"),
        Patch(facecolor="#93CBC1", label="Confirmed at ≥10 UMIs per variant group"),
    ]
    fig.legend(handles=legend, loc="lower left", bbox_to_anchor=(.258, .132),
               frameon=False, ncols=2, handlelength=1.15, fontsize=9)
    fig.text(.263, .112, "Each confirmed branch has at least two supported variant groups from the same clone.",
             color=MUTED, size=9, va="center")
    footer(fig, ["Group labels are descriptive. Islets with more usable receptor molecules have more opportunities to reveal a branch.",
                 "RNA-seq joins use library_barcode and keep each islet's RNA quality-control status."], 5)
    return fig


def write_branch_figures(trees, work_dir, output_dir):
    plt.rcParams.update({
        "font.family": "DejaVu Sans", "font.size": 10, "text.color": INK,
        "axes.labelcolor": INK, "axes.edgecolor": GRID, "pdf.fonttype": 42,
        "figure.facecolor": "white", "savefig.facecolor": "white",
    })
    profiles = pd.read_csv(work_dir / "clone_islet_proximity.csv")
    branches = pd.read_csv(work_dir / "islet_restricted_clades.csv")
    pairs = pd.read_csv(work_dir / "bcr_founder_relationships.csv")
    islets = pd.read_csv(work_dir / "islet_branch_groups.csv")
    output_dir.mkdir(parents=True, exist_ok=True)
    with PdfPages(
        output_dir / "NOD_BCR_branch_figures.pdf",
        metadata={"Title": "B-cell receptor founder variants and islet groups",
                  "Subject": "Mutation trees and islet-resolved receptor profiles in NOD mice"},
    ) as pdf:
        pages = [founder_page(trees, branches, pairs)]
        pages.extend(heatmap_page(profiles, islets, lib, index) for index, lib in enumerate(LIBS, 2))
        pages.append(grouping_page(islets))
        for fig in pages:
            pdf.savefig(fig, dpi=240)
            plt.close(fig)
