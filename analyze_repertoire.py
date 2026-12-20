from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from scipy.stats import false_discovery_control, spearmanr


AGES = {"lib2": 14, "lib3": 11, "lib4": 9}
CLONE_CUTOFFS = [0, 20, 50, 100, 200, 500]
ISLET_CUTOFFS = [0, 20, 100, 500]
PERMUTATIONS = 4999
REQUIRED_TABLES = {
    "bcr_airr_for_trees.tsv", "bcr_counts_per_clone_per_islet.tsv",
    "heatmap_data_all_mice.csv", "islet_barcode_map.tsv", "leaves.tsv",
    "mutations.tsv", "nodes.tsv", "tcr_counts_per_clone_per_islet.tsv", "tree_meta.tsv",
}


def load_archive(archive_path):
    with ZipFile(archive_path) as archive:
        files = {
            Path(name).name: name
            for name in archive.namelist()
            if name.endswith((".tsv", ".csv"))
        }
        missing = REQUIRED_TABLES - files.keys()
        if missing:
            raise ValueError(f"Missing input tables in the archive: {', '.join(sorted(missing))}")
        return {
            name: pd.read_csv(archive.open(member), sep="," if name.endswith(".csv") else "\t")
            for name, member in files.items()
            if name in REQUIRED_TABLES
        }


def clone_and_islet_metrics(counts, receptor):
    rows = counts.copy()
    rows["library"] = "lib" + rows.mouse.str[-1]
    rows["age_weeks"] = rows.library.map(AGES)
    rows["receptor"] = receptor
    rows["rna_islet_id"] = rows.library + "_" + rows.islet_barcode
    rows["library_islet_umis"] = rows.groupby("rna_islet_id").n_umis.transform("sum")
    group = rows.groupby(["library", "clone_id"])
    rows["total_clone_umis"] = group.n_umis.transform("sum")
    rows["clone_islets"] = group.rna_islet_id.transform("size")
    assert rows.total_clone_umis.eq(rows.clone_umis).all()
    assert rows.clone_islets.eq(rows.islets_occupied).all()
    rows["islet_share_of_clone"] = rows.n_umis / rows.total_clone_umis
    rows["clone_share_of_islet"] = rows.n_umis / rows.library_islet_umis
    rows["shared_umis"] = rows.n_umis.where(rows.clone_islets > 1, 0)
    rows["single_islet_umis"] = rows.n_umis.where(rows.clone_islets == 1, 0)
    rows["within_clone_pairs"] = rows.n_umis * (rows.n_umis - 1)
    rows["mouse_umis"] = rows.groupby("library").n_umis.transform("sum")
    rows["outside_clone_islet_share"] = (
        (rows.library_islet_umis - rows.n_umis) / (rows.mouse_umis - rows.total_clone_umis)
    )
    order = rows.sort_values(
        ["n_umis", "islet", "clone_id"], ascending=[False, True, True], kind="stable"
    )
    clone = order.drop_duplicates(["library", "clone_id"]).set_index(["library", "clone_id"])
    clone_metrics = clone[
        [
            "age_weeks", "receptor", "clone_islets", "total_clone_umis", "rna_islet_id",
            "n_umis", "islet_share_of_clone", "clone_share_of_islet", "library_islet_umis",
            "outside_clone_islet_share",
        ]
    ].rename(
        columns={
            "rna_islet_id": "peak_rna_islet_id",
            "n_umis": "peak_umis",
            "islet_share_of_clone": "peak_share_of_clone",
            "clone_share_of_islet": "peak_clone_share_of_islet",
            "library_islet_umis": "peak_islet_total_umis",
            "outside_clone_islet_share": "peak_share_of_other_umis",
        }
    )
    islet = order.groupby("rna_islet_id", sort=False).agg(
        library=("library", "first"),
        age_weeks=("age_weeks", "first"),
        islet=("islet", "first"),
        islet_barcode=("islet_barcode", "first"),
        total_umis=("n_umis", "sum"),
        detected_clones=("clone_id", "size"),
        top_clone_id=("clone_id", "first"),
        top_clone_umis=("n_umis", "first"),
        top_clone_islets=("clone_islets", "first"),
        top_clone_total_umis=("total_clone_umis", "first"),
        shared_umis=("shared_umis", "sum"),
        top_shared_umis=("shared_umis", "max"),
        top_single_islet_umis=("single_islet_umis", "max"),
        within_clone_pairs=("within_clone_pairs", "sum"),
    )
    islet["top_clone_share"] = islet.top_clone_umis / islet.total_umis
    islet["shared_umi_share"] = islet.shared_umis / islet.total_umis
    islet["top_shared_clone_share"] = islet.top_shared_umis / islet.total_umis
    islet["top_single_islet_clone_share"] = islet.top_single_islet_umis / islet.total_umis
    islet["simpson_concentration"] = islet.within_clone_pairs / (
        islet.total_umis * (islet.total_umis - 1)
    )
    islet["receptor"] = receptor
    return rows, clone_metrics.reset_index(), islet.reset_index()


def summary_metrics(clones, islets, all_counts, rng):
    spread = []
    dominance = []
    equal_depth = []
    for (library, receptor), group in clones.groupby(["library", "receptor"], sort=False):
        mouse_islets = islets.query("library == @library and receptor == @receptor")
        for cutoff in CLONE_CUTOFFS:
            eligible = group.loc[group.total_clone_umis.ge(cutoff)]
            shared = eligible.loc[eligible.clone_islets.gt(1)]
            spread.append(
                dict(
                    library=library, age_weeks=AGES[library], receptor=receptor,
                    min_clone_umis=cutoff, clones=len(eligible), shared_clones=len(shared),
                    shared_clone_fraction=len(shared) / len(eligible) if len(eligible) else np.nan,
                    single_islet_clones=len(eligible) - len(shared),
                    max_islets_per_clone=eligible.clone_islets.max(),
                    clone_umis=eligible.total_clone_umis.sum(),
                    shared_clone_umis=shared.total_clone_umis.sum(),
                    shared_umi_fraction=shared.total_clone_umis.sum() / eligible.total_clone_umis.sum()
                    if len(eligible) else np.nan,
                    shared_median_peak_fraction=shared.peak_share_of_clone.median() if len(shared) else np.nan,
                    shared_median_background_fraction=shared.peak_share_of_other_umis.median()
                    if len(shared) else np.nan,
                )
            )
        for cutoff in ISLET_CUTOFFS:
            eligible = mouse_islets.loc[mouse_islets.total_umis.ge(cutoff)]
            top_half = eligible.loc[eligible.top_clone_share.ge(0.5)]
            dominance.append(
                dict(
                    library=library, age_weeks=AGES[library], receptor=receptor,
                    min_islet_umis=cutoff, islets=len(eligible), top_clone_at_least_half=len(top_half),
                    majority_fraction=len(top_half) / len(eligible) if len(eligible) else np.nan,
                    majority_shared=top_half.top_clone_islets.gt(1).sum(),
                    majority_single_islet=top_half.top_clone_islets.eq(1).sum(),
                    median_top_clone_share=eligible.top_clone_share.median() if len(eligible) else np.nan,
                    median_islet_umis=eligible.total_umis.median() if len(eligible) else np.nan,
                )
            )
        for depth in (100, 500):
            high_depth = all_counts.loc[
                (all_counts.library == library)
                & (all_counts.receptor == receptor)
                & all_counts.library_islet_umis.ge(depth)
            ]
            fractions = []
            raw_dominant = 0
            for _, islet_rows in high_depth.groupby("rna_islet_id"):
                abundance = islet_rows.n_umis.to_numpy(dtype=np.int64)
                raw_dominant += abundance.max() * 2 >= abundance.sum()
                draws = rng.multivariate_hypergeometric(abundance, depth, size=1000)
                fractions.append((draws.max(axis=1) * 2 >= depth).mean())
            equal_depth.append(
                dict(
                    library=library, age_weeks=AGES[library], receptor=receptor,
                    rarefied_umis=depth, islets=len(fractions), original_dominant_islets=raw_dominant,
                    rarefied_mean_dominant_islets=sum(fractions),
                    rarefied_expected_fraction=np.mean(fractions) if fractions else np.nan,
                )
            )
    return pd.DataFrame(spread), pd.DataFrame(dominance), pd.DataFrame(equal_depth)


def distance_matrix(nodes, leaves):
    parents = {
        row.node_id: int(row.parent_id)
        for row in nodes.itertuples(index=False) if pd.notna(row.parent_id)
    }
    mutation_lengths = nodes.set_index("node_id").n_mut_from_parent.to_dict()
    root = nodes.loc[nodes.is_germline.eq(1), "node_id"].item()
    assert nodes.set_index("node_id").n_mut_from_germline_path[root] == 0
    depth = {root: 0}
    rep = {root: root}
    paths = {root: {root: 0}}
    for node in mutation_lengths:
        unvisited = []
        cursor = node
        while cursor not in depth:
            unvisited.append(cursor)
            cursor = parents[cursor]
        for child in reversed(unvisited):
            parent = parents[child]
            length = mutation_lengths[child]
            depth[child] = depth[parent] + length
            rep[child] = child if length else rep[parent]
            paths[child] = paths[parent] | {child: depth[child]}
    np.testing.assert_array_equal(
        nodes.node_id.map(depth).to_numpy(), nodes.n_mut_from_germline_path.to_numpy()
    )
    samples = leaves.assign(mutation_group=leaves.node_id.map(rep)).groupby(
        ["mutation_group", "islet"], as_index=False
    ).umi_count.sum()
    occupied = samples.groupby("mutation_group").islet.transform("size")
    private = samples.loc[occupied.eq(1)].sort_values("mutation_group")
    return samples, private, depth, paths


def private_tip_test(private, depth, paths, rng):
    if len(private) < 5 or private.islet.value_counts().ge(2).sum() < 2:
        return np.nan, np.nan, np.nan, np.nan
    tips = private.mutation_group.to_numpy()
    labels = pd.factorize(private.islet, sort=True)[0]
    left, right = np.triu_indices(len(tips), k=1)
    distances = np.array(
        [
            depth[a] + depth[b] - 2 * max(paths[a][common] for common in paths[a].keys() & paths[b].keys())
            for a, b in zip(tips[left], tips[right])
        ], dtype=np.int64
    )
    same = labels[left] == labels[right]
    within_sum = distances[same].sum()
    within_mean = within_sum / same.sum()
    null_expected = distances.mean()
    at_least_as_clustered = 0
    for batch_start in range(0, PERMUTATIONS, 128):
        batch_size = min(128, PERMUTATIONS - batch_start)
        permutation = np.stack([rng.permutation(labels) for _ in range(batch_size)])
        masks = permutation[:, left] == permutation[:, right]
        at_least_as_clustered += (masks @ distances <= within_sum).sum()
    p = (1 + at_least_as_clustered) / (PERMUTATIONS + 1)
    return within_mean, null_expected, within_mean / null_expected, p


def lineage_metrics(inputs, bcr_clones, rng):
    leaves = {
        key: frame for key, frame in inputs["leaves.tsv"].groupby(["clone_id", "variant"])
    }
    results = []
    for (clone_id, variant), nodes in inputs["nodes.tsv"].groupby(["clone_id", "variant"]):
        tips = leaves[(clone_id, variant)]
        assert set(nodes.loc[nodes.is_leaf.eq(1), "node_id"]) == set(tips.node_id)
        groups, private, depth, paths = distance_matrix(nodes, tips)
        within, null, ratio, p = private_tip_test(private, depth, paths, rng)
        results.append(
            dict(
                clone_id=clone_id, variant=variant, observed_tree_tips=tips.node_id.nunique(),
                tree_islets=tips.islet.nunique(), distinct_mutation_groups=groups.mutation_group.nunique(),
                shared_observed_tips=tips.groupby("node_id").islet.nunique().gt(1).sum(),
                shared_mutation_groups=groups.groupby("mutation_group").islet.nunique().gt(1).sum(),
                private_mutation_groups=len(private),
                islets_with_repeated_private_groups=private.islet.value_counts().ge(2).sum(),
                within_islet_mean_mutations=within, label_shuffle_expected_mutations=null,
                within_over_expected=ratio, permutation_p=p,
            )
        )
    out = pd.DataFrame(results)
    out["bh_q_by_tree_version"] = np.nan
    for _, subset in out.loc[out.permutation_p.notna()].groupby("variant"):
        out.loc[subset.index, "bh_q_by_tree_version"] = false_discovery_control(
            subset.permutation_p
        )
    return out.merge(
        bcr_clones[["library", "age_weeks", "clone_id", "clone_islets", "total_clone_umis"]],
        on="clone_id", validate="many_to_one"
    ).merge(
        inputs["tree_meta.tsv"][["clone_id", "variant", "aln_len", "parsimony_score"]],
        on=["clone_id", "variant"], validate="one_to_one"
    )


def alternate_bcr(paris):
    count_islets = paris.loc[paris.n_umi.gt(0)].groupby(
        ["subject_id", "clone_id_unique"]
    ).agg(n_islets=("islet", "size"), umis=("n_umi", "sum")).reset_index()
    islet_dom = paris.groupby(["subject_id", "islet"]).n_umi.agg(["sum", "max"]).reset_index()
    results = []
    for subject_id, part in count_islets.groupby("subject_id"):
        over_100 = part.loc[part.umis.ge(100)]
        eligible = islet_dom.loc[islet_dom.subject_id.eq(subject_id) & islet_dom["sum"].ge(100)]
        results.append(
            dict(
                library="lib" + subject_id[-1], clones=len(part),
                shared_clones=part.n_islets.gt(1).sum(), clones_over_100=len(over_100),
                shared_clones_over_100=over_100.n_islets.gt(1).sum(),
                islets_over_100=len(eligible), dominant_islets=(eligible["max"] * 2 >= eligible["sum"]).sum(),
            )
        )
    return pd.DataFrame(results)


def lineage_support_sensitivity(inputs):
    """Repeat the trimmed-tree clustering test after stricter UMI filtering."""
    nodes = inputs["nodes.tsv"].loc[inputs["nodes.tsv"].variant.eq("trim")]
    leaves = inputs["leaves.tsv"].loc[inputs["leaves.tsv"].variant.eq("trim")]
    leaves_by_clone = dict(iter(leaves.groupby("clone_id")))
    results = []
    for clone_id, clone_nodes in nodes.groupby("clone_id"):
        _, private, depth, paths = distance_matrix(clone_nodes, leaves_by_clone[clone_id])
        for cutoff in (10, 20, 50):
            supported = private.loc[private.umi_count.ge(cutoff)]
            within, expected, ratio, p = private_tip_test(
                supported, depth, paths, np.random.default_rng(20261212 + cutoff),
            )
            results.append((clone_id, cutoff, len(supported), within, expected, ratio, p))
    out = pd.DataFrame(
        results, columns=["clone_id", "min_group_umis", "groups", "within_mut", "null", "ratio", "p"],
    )
    out["q"] = np.nan
    for _, subset in out.loc[out.p.notna()].groupby("min_group_umis"):
        out.loc[subset.index, "q"] = false_discovery_control(subset.p)
    return out


def analyze_repertoires(inputs, work_dir):
    work_dir.mkdir(parents=True, exist_ok=True)
    mapping = inputs["islet_barcode_map.tsv"]
    assert not mapping.islet.duplicated().any()
    assert not mapping.islet_barcode.duplicated().any()
    compiled = []
    for receptor in ["BCR", "TCR"]:
        counts = inputs[f"{receptor.lower()}_counts_per_clone_per_islet.tsv"]
        keys = ["mouse", "clone_id", "islet"]
        assert not counts.duplicated(keys).any()
        assert counts.islet.map(mapping.set_index("islet").islet_barcode).eq(counts.islet_barcode).all()
        if receptor == "BCR":
            airr_counts = inputs["bcr_airr_for_trees.tsv"].groupby(keys).collapse_count.sum()
            pd.testing.assert_series_equal(
                counts.set_index(keys).n_umis.sort_index(), airr_counts, check_names=False
            )
        compiled.append(clone_and_islet_metrics(counts, receptor))
    count_rows, clones, islets_long = (
        pd.concat(tables, ignore_index=True) for tables in zip(*compiled)
    )
    spread, dominance, rarefaction = summary_metrics(
        clones, islets_long, count_rows, np.random.default_rng(20261210)
    )
    islet_keys = ["rna_islet_id", "library", "age_weeks", "islet", "islet_barcode"]
    metrics = [
        "total_umis", "detected_clones", "top_clone_id", "top_clone_umis", "top_clone_share",
        "top_clone_islets", "top_clone_total_umis", "shared_umi_share", "top_shared_clone_share",
        "top_single_islet_clone_share", "simpson_concentration",
    ]
    islet = islets_long.query("receptor == 'BCR'")[islet_keys + metrics].merge(
        islets_long.query("receptor == 'TCR'")[islet_keys + metrics],
        how="outer", on=islet_keys, suffixes=("_bcr", "_tcr"), validate="one_to_one"
    )
    islet["bcr_detected"] = islet.total_umis_bcr.notna()
    islet["tcr_detected"] = islet.total_umis_tcr.notna()
    islet["bcr_depth_ge100"] = islet.total_umis_bcr.ge(100)
    islet["tcr_depth_ge100"] = islet.total_umis_tcr.ge(100)
    islet["islet_number"] = islet.islet.str.extract(r"(\d+)$").astype(int)
    islet = islet.sort_values(["age_weeks", "islet_number"]).drop(columns="islet_number")
    lineage = lineage_metrics(inputs, clones.loc[clones.receptor.eq("BCR")], np.random.default_rng(20261211))
    alt_bcr = alternate_bcr(inputs["heatmap_data_all_mice.csv"])
    for name, data in dict(
        clone_spread=spread, islet_dominance=dominance, depth_rarefaction=rarefaction,
        islet_metrics=islet, clone_metrics=clones, lineage_metrics=lineage,
        paris_bcr_sensitivity=alt_bcr,
    ).items():
        data.to_csv(work_dir / f"{name}.csv", index=False)
        data.to_json(work_dir / f"{name}.json", orient="records", double_precision=12)
    lineage_support_sensitivity(inputs).to_csv(work_dir / "lineage_support_sensitivity.csv", index=False)

    column_names = ["library", "receptor", "clones", "shared_clones", "max_islets_per_clone",
                    "shared_umi_fraction", "shared_median_peak_fraction", "shared_median_background_fraction"]
    for cutoff in (0, 50, 100, 200, 500):
        print(f"Clone cutoff {cutoff}")
        print(spread.loc[spread.min_clone_umis.eq(cutoff), column_names].to_string(index=False))
    print("\nLocal dominance")
    print(dominance.loc[dominance.min_islet_umis.isin([100, 500])].to_string(index=False))
    print("\nRarefaction")
    print(rarefaction.to_string(index=False))
    print("\nIndependent BCR calls")
    print(alt_bcr.to_string(index=False))
    print("\nTree counts")
    print(lineage.assign(
        testable=lineage.permutation_p.notna(), q_under_05=lineage.bh_q_by_tree_version.lt(.05),
        shared_tip=lineage.shared_observed_tips.gt(0), shared_tree=lineage.tree_islets.gt(1),
    ).groupby(["variant", "library"]).agg(
        trees=("clone_id", "size"), shared_trees=("shared_tree", "sum"), testable=("testable", "sum"),
        q_under_05=("q_under_05", "sum"), shared_tips=("shared_tip", "sum"),
    ).to_string())
    print("\nMost strongly clustered lineages")
    print(lineage.loc[lineage.permutation_p.notna()].sort_values(
        ["variant", "bh_q_by_tree_version", "within_over_expected"]
    ).groupby("variant").head(12).to_string(index=False))
    print("\nLargest single-islet and widely distributed clones")
    example_keys = [
        "library", "clone_id", "clone_islets", "total_clone_umis", "peak_rna_islet_id",
        "peak_umis", "peak_clone_share_of_islet", "peak_share_of_clone", "peak_share_of_other_umis",
    ]
    for (library, receptor), group in clones.groupby(["library", "receptor"]):
        private = group.loc[group.clone_islets.eq(1)].nlargest(2, "total_clone_umis")
        shared = group.sort_values(["clone_islets", "total_clone_umis"], ascending=False).head(2)
        print(receptor, library, "\n", pd.concat([private, shared])[example_keys].to_string(index=False))
    print("\nIslets matching across chains")
    for library, block in islet.groupby("library"):
        matched = block.bcr_detected & block.tcr_detected
        deep = block.bcr_depth_ge100 & block.tcr_depth_ge100
        paired = block.loc[deep]
        rho = spearmanr(paired.top_clone_share_bcr, paired.top_clone_share_tcr).statistic
        print(library, len(block), matched.sum(), deep.sum(), round(rho, 3))
