# NOD islet repertoire analysis

Reproduce the B-cell receptor (BCR) and T-cell receptor (TCR) analyses for individual pancreatic islets from three NOD mice. The pipeline builds the clone-sharing summary, BCR lineage tests, reconstructed branch ancestors, mutation-distance heatmaps, and the per-islet table for joining to RNA-seq.

## Run the analysis

Use Python 3.12 and a local copy of `BCR_TCR_data_071226.zip`. Keep the archive and generated results local. Pass the original ZIP without extracting it.

```sh
python -m pip install -r requirements.txt
python run_analysis.py "/path/to/BCR_TCR_data_071226.zip" --output-dir outputs
```

The archive supplies BCR and TCR clone counts, the islet barcode map, BCR AIRR sequence alignments, and the full and trimmed BCR trees with their leaf and mutation tables. The analysis uses the supplied clone calls and tree topologies.

## Results

| Output | Contents |
|---|---|
| `nod_islet_repertoire/NOD_islet_repertoire_metrics.csv` | Per-islet BCR and TCR counts, dominance, and clone sharing |
| `nod_islet_repertoire/NOD_BCR_lineage_tests.csv` | Islet-label permutation tests and the stricter variant-support check |
| `nod_islet_repertoire/NOD_islet_repertoire.png` | Repertoire overview with a BCR lineage example |
| `nod_bcr_branches/NOD_islet_branch_groups.csv` | Islet groups, barcode join keys, and opportunities to detect a branch |
| `nod_bcr_branches/NOD_BCR_branch_figures.pdf` | Founder trees, three mouse-specific heatmaps, and the islet-group chart |
| `nod_bcr_branches/NOD_BCR_branch_analysis.zip` | Ancestral sequences, clades, founder relationships, proximity values, and the islet table |

Intermediate tables are written under `intermediate/` inside the output directory. With the original archive, the pipeline produces 231 islet rows, 475 reconstructed internal heavy-chain ancestors, and nine islets with confirmed branches from multiple BCR clones.

## Methods

- `analyze_repertoire.py` summarizes clone sharing and dominance, resamples receptor molecules to equal depths, and runs seeded permutation tests on BCR lineages.
- `map_bcr_subclades.py` reconstructs ancestor sequences from germline alignments and recorded substitutions, measures distances between variants, and matches islet-restricted clades across the trimmed and full trees.
- `prepare_repertoire_outputs.py` and `plot_bcr_subclades.py` produce the summary tables and figures. The branch-output guide defines the fields and support thresholds. [Branch-output guide](docs/branch_output_guide.md)

The RNA-seq join key is `libX_BARCODE`, with the library prefix identifying the mouse. Apply the RNA-seq quality-control filter when joining expression measurements. The repository code builds the join table from the receptor archive. Gene expression measurements are a separate input for downstream analysis.
