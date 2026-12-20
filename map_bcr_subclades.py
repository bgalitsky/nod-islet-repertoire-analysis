from collections import defaultdict
from itertools import combinations

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import squareform

PRIMARY_UMIS = 10
HIGH_UMIS = 20
MIN_JACCARD = 0.8
BASES = set("ACGT")


class MutationTree:
    def __init__(self, nodes, leaves, mutations):
        self.root = nodes.loc[nodes.is_germline.eq(1), "node_id"].item()
        self.branch_length = nodes.set_index("node_id").n_mut_from_parent.to_dict()
        self.depth = nodes.set_index("node_id").n_mut_from_germline_path.to_dict()
        self.parents = {
            int(row.node_id): int(row.parent_id)
            for row in nodes.itertuples(index=False) if pd.notna(row.parent_id)
        }
        children = defaultdict(list)
        for node, parent in self.parents.items():
            children[parent].append(node)
        self.changes = {
            node: list(rows[["position", "from_base", "to_base"]].itertuples(index=False, name=None))
            for node, rows in mutations.groupby("node_id")
        }
        self.order = [self.root]
        self.rep = {self.root: self.root}
        self.group_parents = {}
        self.group_children = defaultdict(list)
        self.group_order = [self.root]
        for parent in self.order:
            for child in children[parent]:
                self.order.append(child)
                self.rep[child] = child if self.branch_length[child] else self.rep[parent]
                if self.rep[child] == child:
                    self.group_order.append(child)
                    self.group_parents[child] = self.rep[parent]
                    self.group_children[self.rep[parent]].append(child)
                assert self.depth[child] - self.depth[parent] == len(self.changes.get(child, []))
        assert len(self.order) == len(nodes)
        self.leaves = leaves
        self.groups = defaultdict(dict)
        for leaf in leaves.itertuples(index=False):
            samples = self.groups[self.rep[leaf.node_id]]
            if leaf.islet not in samples:
                samples[leaf.islet] = {"umis": 0, "source_ids": set()}
            samples[leaf.islet]["umis"] += leaf.umi_count
            samples[leaf.islet]["source_ids"].update(leaf.sequence_ids.split(";"))
        self.desc_groups = {}
        self.desc_islets = {}
        for node in reversed(self.group_order):
            sampled_group = {node} if node in self.groups else set()
            descendants = [self.desc_groups[child] for child in self.group_children[node]]
            self.desc_groups[node] = sampled_group.union(*descendants)
            self.desc_islets[node] = {
                islet for group in self.desc_groups[node] for islet in self.groups[group]
            }
        self.path = {self.root: {self.root}}
        self.mutation_path = {self.root: []}
        for node in self.group_order[1:]:
            parent = self.group_parents[node]
            self.path[node] = self.path[parent] | {node}
            self.mutation_path[node] = self.mutation_path[parent] + self.changes[node]

    def common_ancestor(self, a, b):
        return max(self.path[a] & self.path[b], key=self.depth.__getitem__)

    def distance(self, a, b):
        return self.depth[a] + self.depth[b] - 2 * self.depth[self.common_ancestor(a, b)]

    def source_ids(self, node):
        return {
            seq_id for group in self.desc_groups[node] for sample in self.groups[group].values()
            for seq_id in sample["source_ids"]
        }

    def samples_by_islet(self, node, islet):
        return [
            self.groups[group][islet]["umis"]
            for group in self.desc_groups[node] if islet in self.groups[group]
        ]


def stringify_mutations(changes):
    return " ".join(f"{before}{position}{after}" for position, before, after in changes)


def parse_trees(inputs):
    keys = ["clone_id", "variant"]
    leaves = dict(iter(inputs["leaves.tsv"].groupby(keys)))
    changes = dict(iter(inputs["mutations.tsv"].groupby(keys)))
    return {
        key: MutationTree(nodes, leaves[key], changes.get(key, inputs["mutations.tsv"].iloc[:0]))
        for key, nodes in inputs["nodes.tsv"].groupby(keys)
    }


def exclusive_clades(tree):
    candidates = defaultdict(list)
    for node in tree.group_order[1:]:
        labels = tree.desc_islets[node]
        parent = tree.group_parents[node]
        if len(labels) != 1 or len(tree.desc_islets[parent]) < 2:
            continue
        islet = next(iter(labels))
        counts = tree.samples_by_islet(node, islet)
        supported = sum(n >= PRIMARY_UMIS for n in counts)
        if supported < 2:
            continue
        elsewhere = {
            group: set(trace) - {islet} for group, trace in tree.groups.items() if set(trace) - {islet}
        }
        nearest = min(tree.distance(node, group) for group in elsewhere)
        nearest_islets = set().union(*[
            names for group, names in elsewhere.items() if tree.distance(node, group) == nearest
        ])
        candidates[islet].append({
            "founder_node": node,
            "parent_node": parent,
            "parent_islets": len(tree.desc_islets[parent]),
            "founder_mutations_from_root": tree.depth[node],
            "founder_incoming_mutations": stringify_mutations(tree.changes[node]),
            "founder_mutation_path": stringify_mutations(tree.mutation_path[node]),
            "founder_observed_umis": tree.groups.get(node, {}).get(islet, {}).get("umis", 0),
            "clade_umis": sum(counts),
            "descendant_variant_groups": len(counts),
            "groups_ge10_umis": supported,
            "groups_ge20_umis": sum(n >= HIGH_UMIS for n in counts),
            "nearest_other_islet_variant_distance": nearest,
            "islets_with_nearest_other_variant": " ".join(sorted(nearest_islets)),
            "source_ids": tree.source_ids(node),
        })
    return candidates


def match_clades(trimmed, full):
    matched = {}
    if not trimmed or not full:
        return matched
    jaccard = np.asarray([
        [len(a["source_ids"] & b["source_ids"]) / len(a["source_ids"] | b["source_ids"]) for b in full]
        for a in trimmed
    ])
    # Prefer the largest number of passing matches, then the best summed overlap.
    scores = (jaccard >= MIN_JACCARD) * (1 + min(jaccard.shape)) + jaccard
    trim_indices, full_indices = linear_sum_assignment(scores, maximize=True)
    for i, j in zip(trim_indices, full_indices):
        if jaccard[i, j] >= MIN_JACCARD:
            matched[trimmed[i]["founder_node"]] = (full[j], jaccard[i, j])
    return matched


def matrix_rows(tree):
    supported = {
        node for node, islets in tree.groups.items() if any(
            sample["umis"] >= PRIMARY_UMIS for sample in islets.values()
        )
    }
    support_order = sorted(supported)
    condensed = np.array([tree.distance(a, b) for a, b in combinations(support_order, 2)])
    supported_islets = {
        islet for node in supported for islet, sample in tree.groups[node].items()
        if sample["umis"] >= PRIMARY_UMIS
    }
    pooled = condensed.mean() if len(condensed) and len(supported_islets) >= 2 else np.nan
    positions = {node: i for i, node in enumerate(support_order)}
    distances = squareform(condensed)
    for islet in sorted(tree.desc_islets[tree.root]):
        samples = {node: v[islet]["umis"] for node, v in tree.groups.items() if islet in v}
        sample_ids = [positions[node] for node, count in samples.items() if count >= PRIMARY_UMIS]
        n = len(sample_ids)
        within = (
            distances[np.ix_(sample_ids, sample_ids)].sum() / (n * (n - 1))
            if n >= 2 else np.nan
        )
        yield dict(
            islet=islet, clone_umis_in_islet=sum(samples.values()), n_observed_groups=len(samples),
            n_groups_ge10_umis=n, n_groups_ge20_umis=sum(u >= HIGH_UMIS for u in samples.values()),
            clone_islets_with_group_ge10_umis=len(supported_islets),
            mean_within_islet_mutation_distance=within, mean_clone_wide_mutation_distance=pooled,
            within_over_clone_distance=within / pooled if pooled > 0 else np.nan,
        )


def tree_tables(trees, alignments):
    matrix, clades, pairs = [], [], []
    for clone_id in sorted({clone for clone, _ in trees}):
        variant = "trim" if (clone_id, "trim") in trees else "full"
        tree = trees[clone_id, variant]
        library = "lib" + clone_id.split("_")[0][-1]
        metadata = dict(
            clone_id=clone_id, library=library, tree_version=variant,
            clone_islets=len(tree.desc_islets[tree.root]),
        )
        candidates = exclusive_clades(tree)
        full = exclusive_clades(trees[clone_id, "full"]) if variant == "trim" else {}
        signatures = alignments[clone_id, variant]
        confirmed_for_clone = []
        for stats in matrix_rows(tree):
            islet = stats["islet"]
            local = candidates.get(islet, [])
            matches = match_clades(local, full.get(islet, []))
            robust = []
            for branch in local:
                node = branch["founder_node"]
                match, jaccard = matches.get(node, ({}, np.nan))
                row = dict(
                    **metadata, islet=islet, **{k: v for k, v in branch.items() if k != "source_ids"},
                    full_tree_matched_node=match.get("founder_node"),
                    full_tree_jaccard=jaccard,
                    confirmed_in_full_tree=bool(match),
                    high_support_in_both_trees=(
                        branch["groups_ge20_umis"] >= 2 and match.get("groups_ge20_umis", 0) >= 2
                    ),
                )
                clades.append(row)
                if match:
                    robust.append(row)
            confirmed_for_clone.extend(robust)
            matrix.append(dict(
                **metadata, **stats,
                restricted_clades=len(local), cross_version_clades=len(robust),
                high_support_cross_version_clades=sum(x["high_support_in_both_trees"] for x in robust),
            ))
        for a, b in combinations(confirmed_for_clone, 2):
            node_a, node_b = a["founder_node"], b["founder_node"]
            ancestor = tree.common_ancestor(node_a, node_b)
            seq_a, seq_b = signatures["sequences"][node_a], signatures["sequences"][node_b]
            comparable = [(x, y) for x, y in zip(seq_a, seq_b) if x in BASES and y in BASES]
            pairs.append(dict(
                **metadata, islet_a=a["islet"], islet_b=b["islet"], same_islet=a["islet"] == b["islet"],
                founder_node_a=node_a, founder_node_b=node_b, mrca_node=ancestor,
                mrca_islets_observed=" ".join(sorted(tree.groups.get(ancestor, {}))),
                mrca_descendant_islets=len(tree.desc_islets[ancestor]),
                mrca_mutations_from_root=tree.depth[ancestor],
                founders_share_immediate_parent=tree.group_parents[node_a] == tree.group_parents[node_b],
                mutations_from_mrca_a=tree.depth[node_a] - tree.depth[ancestor],
                mutations_from_mrca_b=tree.depth[node_b] - tree.depth[ancestor],
                founder_distance=tree.distance(node_a, node_b),
                founder_compared_bases=len(comparable),
                founder_different_bases=sum(x != y for x, y in comparable),
                both_above_stricter_support=a["high_support_in_both_trees"] and b["high_support_in_both_trees"],
            ))
    return pd.DataFrame(matrix), pd.DataFrame(clades), pd.DataFrame(pairs)


def reconstruct_sequences(tree, airr, meta):
    ids = list(tree.source_ids(tree.root))
    records = airr.loc[ids]
    all_alignments = records.sequence_alignment
    sequence_width = max(all_alignments.str.len())
    from_position = max(1, int(meta.coord_offset) + 1)
    to_position = int(meta.trim_end) if pd.notna(meta.trim_end) else sequence_width
    if pd.notna(meta.trim_start):
        from_position = max(from_position, int(meta.trim_start))
    reference = []
    for pos in range(sequence_width):
        states = {char for char in records.germline_alignment_d_mask.str[pos].dropna() if char in BASES}
        gaps = records.germline_alignment_d_mask.str[pos].isin((".", "-")).all()
        reference.append(states.pop() if len(states) == 1 else "-" if gaps else "N")
    problem_sites = set()
    genotypes = {tree.root: reference}
    for node in tree.group_order[1:]:
        state = genotypes[tree.group_parents[node]].copy()
        for position, before, after in tree.changes[node]:
            assert from_position <= position <= to_position
            if state[position - 1] in BASES and state[position - 1] != before:
                problem_sites.add(position - 1)
            state[position - 1] = after
        genotypes[node] = state
    assessed = 0
    disagreements = 0
    for node, samples in tree.groups.items():
        state = genotypes[node]
        for sample in samples.values():
            for sid in sample["source_ids"]:
                for pos, (observed, inferred) in enumerate(zip(all_alignments[sid], state)):
                    if from_position - 1 <= pos < to_position and observed in BASES and inferred in BASES:
                        assessed += 1
                        if observed != inferred:
                            disagreements += 1
                            problem_sites.add(pos)
    sequences = {
        node: "".join(
            "N" if pos in problem_sites else sequence[pos] for pos in range(from_position - 1, to_position)
        )
        for node, sequence in genotypes.items()
    }
    return dict(from_position=from_position, to_position=to_position, sequences=sequences,
                masked_sites=len(problem_sites), assessed_bases=assessed, disagreements=disagreements)


def reconstruction_tables(trees, inputs):
    meta = inputs["tree_meta.tsv"].set_index(["clone_id", "variant"])
    airr = inputs["bcr_airr_for_trees.tsv"].set_index("sequence_id")
    reconstruction = {}
    founders = []
    for (clone_id, variant), tree in trees.items():
        if variant == "full" and (clone_id, "trim") in trees:
            continue
        estimate = reconstruct_sequences(tree, airr, meta.loc[clone_id, variant])
        reconstruction[clone_id, variant] = estimate
        for node in tree.group_order:
            if node != tree.root and len(tree.desc_groups[node]) < 2:
                continue
            sequence = estimate["sequences"][node]
            founders.append(dict(
                clone_id=clone_id, tree_version=variant, node_id=node,
                parent_node=tree.group_parents.get(node), is_germline_root=node == tree.root,
                mutations_from_root=tree.depth[node],
                incoming_changes=stringify_mutations(tree.changes.get(node, [])),
                changes_along_root_path=stringify_mutations(tree.mutation_path[node]),
                descendant_islets=len(tree.desc_islets[node]), descendant_groups=len(tree.desc_groups[node]),
                islets_with_zero_distance_observation=" ".join(sorted(tree.groups.get(node, {}))),
                aligned_start=estimate["from_position"], aligned_end=estimate["to_position"],
                bases_called=sum(base in BASES for base in sequence),
                sites_masked_for_disagreement=estimate["masked_sites"],
                reconstructed_ancestor_alignment=sequence,
            ))
    return pd.DataFrame(founders), reconstruction


def islet_table(matrix, pairs, inputs, repertoire_work_dir):
    previous = pd.read_csv(repertoire_work_dir / "islet_metrics.csv")
    frames = []
    for (library, islet), rows in matrix.groupby(["library", "islet"]):
        shared = rows.loc[rows.clone_islets.gt(1)]
        single = rows.loc[rows.clone_islets.eq(1)]
        related_pairs = pairs.loc[pairs.library.eq(library) & pairs.same_islet & pairs.islet_a.eq(islet)]
        replicated = shared.loc[shared.cross_version_clades.gt(0)]
        frames.append(dict(
            library=library, islet=islet,
            tree_clones_detected=len(rows),
            shared_tree_clones_detected=len(shared),
            shared_clones_with_two_supported_groups=shared.n_groups_ge10_umis.ge(2).sum(),
            shared_clones_with_restricted_clades=shared.restricted_clades.gt(0).sum(),
            shared_clones_with_cross_version_clades=len(replicated),
            shared_clones_with_high_support_clades=shared.high_support_cross_version_clades.gt(0).sum(),
            shared_clones_with_two_distinct_founders=related_pairs.loc[related_pairs.founder_different_bases.gt(0), "clone_id"].nunique(),
            single_islet_clones_with_two_supported_groups=single.n_groups_ge10_umis.ge(2).sum(),
            cross_version_restricted_clades=shared.cross_version_clades.sum(),
            clone_ids_with_cross_version_clades=" ".join(sorted(replicated.clone_id)),
        ))
    counts = pd.DataFrame(frames)
    fields = ["library", "age_weeks", "islet", "islet_barcode", "rna_islet_id",
              "bcr_detected", "tcr_detected", "total_umis_bcr", "detected_clones_bcr",
              "top_clone_share_bcr", "total_umis_tcr"]
    out = previous[fields].merge(counts, on=["library", "islet"], how="left", validate="one_to_one")
    assert set(counts.library + "_" + counts.islet) <= set(out.library + "_" + out.islet)
    barcode = inputs["islet_barcode_map.tsv"].set_index("islet").islet_barcode
    assert out.rna_islet_id.eq(out.library + "_" + out.islet.map(barcode)).all()
    count_fields = list(counts.columns.difference(["library", "islet", "clone_ids_with_cross_version_clades"]))
    positives = out.bcr_detected
    for field in count_fields:
        out[field] = out[field].where(out[field].notna() | ~positives, 0).astype("Int64")
    for field in ["total_umis_bcr", "detected_clones_bcr", "total_umis_tcr"]:
        out[field] = out[field].astype("Int64")
    supported = out.shared_clones_with_cross_version_clades
    opportunity = out.shared_clones_with_two_supported_groups
    out["multi_clone_comparison_eligible"] = (opportunity.ge(2) & positives).astype("boolean")
    out["islet_branch_group"] = np.select(
        [~positives, supported.ge(2).fillna(False).to_numpy(dtype=bool),
         supported.eq(1).fillna(False).to_numpy(dtype=bool),
         opportunity.ge(2).fillna(False).to_numpy(dtype=bool)],
        ["BCR undetected", "Branches from multiple clones", "Branches from one clone",
         "No confirmed branch with two eligible clones"],
        default="Fewer than two eligible clones and no confirmed branch",
    )
    return out.sort_values(["age_weeks", "islet"]).reset_index(drop=True)


def attach_barcodes(frame, mapping):
    with_key = frame.assign(
        rna_islet_id=frame.library + "_" + frame.islet.map(mapping)
    )
    assert with_key.rna_islet_id.notna().all()
    columns = ["rna_islet_id"] + list(frame.columns)
    return with_key[columns]


def analyze_branches(inputs, trees, repertoire_work_dir, branch_work_dir):
    branch_work_dir.mkdir(parents=True, exist_ok=True)
    founders, recon = reconstruction_tables(trees, inputs)
    matrix, clades, pairs = tree_tables(trees, recon)
    islets = islet_table(matrix, pairs, inputs, repertoire_work_dir)
    barcode = inputs["islet_barcode_map.tsv"].set_index("islet").islet_barcode
    for name, df in {"clone_islet_proximity": matrix, "islet_restricted_clades": clades,
                     "bcr_founder_relationships": pairs, "islet_branch_groups": islets,
                     "reconstructed_bcr_founders": founders}.items():
        if name in {"clone_islet_proximity", "islet_restricted_clades"}:
            df = attach_barcodes(df, barcode)
        if name == "bcr_founder_relationships":
            df = df.assign(
                rna_islet_id_a=df.library + "_" + df.islet_a.map(barcode),
                rna_islet_id_b=df.library + "_" + df.islet_b.map(barcode),
            )
        df.to_csv(branch_work_dir / f"{name}.csv", index=False, float_format="%.8g")
        print(name, df.shape)
    print("Reconstruction QC")
    print("Trees:", len(recon))
    for key in ["assessed_bases", "disagreements", "masked_sites"]:
        print(key, sum(r[key] for r in recon.values()))
    print("Confirmed clades by mouse")
    print(clades.groupby("library").agg(
        total=("founder_node", "size"), confirmed=("confirmed_in_full_tree", "sum"),
        high_support=("high_support_in_both_trees", "sum"),
    ).to_string())
    print("Heatmap coverage")
    print(matrix.query("clone_islets > 1 and n_groups_ge10_umis >= 2").groupby("library").agg(
        clones=("clone_id", "nunique"), islets=("islet", "nunique"), cells=("clone_id", "size")
    ).to_string())
    print("Strongest branch islets")
    print(islets.loc[islets.shared_clones_with_cross_version_clades.ge(2), [
        "rna_islet_id", "islet", "total_umis_bcr", "shared_clones_with_two_supported_groups",
        "shared_clones_with_cross_version_clades", "shared_clones_with_high_support_clades",
        "shared_clones_with_two_distinct_founders", "clone_ids_with_cross_version_clades"
    ]].sort_values("shared_clones_with_cross_version_clades", ascending=False).to_string(index=False))
    print("Grouped islet counts")
    print(islets.groupby(["library", "islet_branch_group"]).size().unstack(fill_value=0).T.to_string())
    pair_cols = [c for c in pairs.columns if c not in {"tree_version", "mrca_islets_observed"}]
    print("Founder pairs:", len(pairs), "in one islet:", pairs.same_islet.sum())
    print(pairs.loc[pairs.same_islet, pair_cols].to_string(index=False))
