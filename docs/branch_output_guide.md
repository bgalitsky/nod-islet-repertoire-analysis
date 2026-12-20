# BCR branch analysis in individual NOD islets

The analysis uses the three mice in BCR_TCR_data_071226.zip. The main inputs
are the supplied Ayelet BCR nodes, mutations, tree metadata, observed tips, and AIRR
alignments. BCR clone counts and barcode keys were reconciled to the supplied
clone tables. The trees describe the sequenced heavy chain.

## Joining to RNA-seq

Use the exact rna_islet_id key in NOD_islet_branch_groups.csv, for example
lib3_CGGGTTTT for Exp3_islet41 in library 3. The barcode for an islet number
recurs in the other libraries, and the library prefix identifies the mouse.
Join to the islets retained after RNA-seq QC and audit unmatched identifiers.
An unmatched expression sample or a missing receptor profile represents
missing information. The archive used here contains the barcode map and
receptor files. It contains no gene expression matrix.

## Files

| File | Content |
|---|---|
| NOD_islet_branch_groups.csv | One row per islet represented in either repertoire. Includes the RNA-seq key, coverage, opportunities to detect a branch, branch group, and clone IDs. Missing BCR profiles have blank branch counts. |
| clone_islet_proximity.csv | One row per observed clone and islet in the analyzed trees. Contains variant support, within-islet pairwise distance, optional normalization to the clone-wide mean, and branch counts. |
| islet_restricted_clades.csv | Each candidate clade, its inferred founder, variant support, full-tree counterpart and overlap when confirmed, and nearest sampled variants in other islets. |
| bcr_founder_relationships.csv | Pairs of confirmed clade founders within a clone. Both RNA-seq keys, their most recent common ancestor, distance along the tree, and sequence differences at positions resolved in both reconstructions. The same_islet field identifies coexisting clades. |
| reconstructed_bcr_founders.csv | Estimated aligned heavy-chain sequences of 475 internal branch ancestors and 288 germline reference roots. The triple of clone ID, tree version, and node ID is the join key to the supplied tree and mutation files. |

## Reconstruction and distance

The main tree for each lineage is the trimmed version. The two lineages without
a trimmed version are retained with their full trees and have no cross-version
confirmation. Roots use the consistent called bases of the supplied germline
alignments. The recorded substitutions were replayed on each root-to-node path
within the analyzed interval and checked against called AIRR tip positions.
Positions are one-based in the gapped AIRR alignment. N is unresolved and
a hyphen denotes a gap. The alignment coordinates accompany every reconstructed sequence.

Zero-mutation edges were collapsed. The resulting variant groups are
tree-defined and may contain several observed records. A group can also match
an internal ancestor at zero scored distance. Counts of differing bases use
positions where both reconstructed sequences carry a called nucleotide.
A tree distance counts each mutation event on the intervening edges, so it
can exceed the number of differing bases when a site changes more than once.

Each heatmap cell is the unweighted mean tree distance between variant groups
in that islet with at least 10 UMIs each. The CSV also provides the within-islet
distance divided by the clone-wide mean across distinct groups with at least
10 UMIs in at least one islet. The clone-wide comparison is available when
two or more islets contribute supported groups. A cell with fewer than two
supported groups has no pairwise distance. UMIs measure receptor RNA molecules.

## Clades and islet groups

A candidate branch is the largest clade reached through one or more scored
mutations whose observed tips are exclusive to one islet in a shared clone.
It must contain at least two variant groups with at least 10 UMIs each.
All observed tips, including low-abundance records, count when evaluating
whether a clade was exclusive to the islet. Full and trimmed candidates were
matched one-to-one within the same clone and islet by the Jaccard overlap of
descendant source sequence IDs, with a threshold of 0.80. Both trees use the
same underlying biological samples. The stricter support check requires
two groups with at least 20 UMIs in the clade in both trees.

The branch group counts independently called BCR clones with at least one
confirmed branch. The shared_clones_with_two_supported_groups field counts the
opportunities to observe branches in a given islet. The multi_clone_comparison_eligible
field flags islets where at least two shared clones could be evaluated. Single-islet
clones with multiple supported variant groups appear in the islet table and give
no comparison with samples of the same clone from other islets.

The main analysis found 55 candidates and 46 cross-version clades, of which
44 had identical membership in both trees. Four islets contained two or more
confirmed clades with distinct founder sequences within one clone. Nine
islets contained confirmed clades from multiple BCR clones. Two of those
nine still met the multiple-clone criterion at the stricter support cutoff.
These are descriptive categories for the three mice. The clone assignments,
ancestral genotypes, and tree branch membership are estimates. The
observations leave the timing and location of cell division and the direction
of migration unresolved.
