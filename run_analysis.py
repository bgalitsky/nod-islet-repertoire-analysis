import argparse
from pathlib import Path
from shutil import copyfile
from zipfile import BadZipFile, ZIP_DEFLATED, ZipFile

from analyze_repertoire import analyze_repertoires, load_archive
from map_bcr_subclades import analyze_branches, parse_trees
from plot_bcr_subclades import write_branch_figures
from prepare_repertoire_outputs import write_repertoire_outputs


def package_branch_tables(work_dir, output_dir):
    islet_groups = output_dir / "NOD_islet_branch_groups.csv"
    copyfile(work_dir / "islet_branch_groups.csv", islet_groups)
    guide = Path(__file__).resolve().parent / "docs" / "branch_output_guide.md"
    with ZipFile(output_dir / "NOD_BCR_branch_analysis.zip", "w", ZIP_DEFLATED, compresslevel=8) as archive:
        archive.write(guide, "README.md")
        archive.write(islet_groups, islet_groups.name)
        for name in (
            "clone_islet_proximity.csv", "islet_restricted_clades.csv",
            "bcr_founder_relationships.csv", "reconstructed_bcr_founders.csv",
        ):
            archive.write(work_dir / name, name)


def main():
    parser = argparse.ArgumentParser(description="Reproduce the NOD islet repertoire analyses.")
    parser.add_argument("archive", type=Path, help="Path to the BCR_TCR_data_071226.zip input archive")
    parser.add_argument("--output-dir", type=Path, default=Path("outputs"), help="Output directory")
    args = parser.parse_args()
    try:
        inputs = load_archive(args.archive)
    except (OSError, BadZipFile, ValueError) as error:
        parser.error(str(error))

    output = args.output_dir.resolve()
    repertoire_work = output / "intermediate" / "repertoire"
    branch_work = output / "intermediate" / "branches"
    repertoire_results = output / "nod_islet_repertoire"
    branch_results = output / "nod_bcr_branches"

    analyze_repertoires(inputs, repertoire_work)
    write_repertoire_outputs(inputs, repertoire_work, repertoire_results)

    trees = parse_trees(inputs)
    analyze_branches(inputs, trees, repertoire_work, branch_work)
    write_branch_figures(trees, branch_work, branch_results)
    package_branch_tables(branch_work, branch_results)
    print(f"Results written to {output}")


if __name__ == "__main__":
    main()
