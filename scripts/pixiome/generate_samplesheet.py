#!/usr/bin/env python3
import argparse
import csv
import glob
import os
import re
import sys
from collections import defaultdict
from pathlib import Path


def csv_value(row, *names, default=""):
    for name in names:
        value = (row.get(name) or "").strip()
        if value:
            return value
    return default


def all_fastqs(fastq_paths):
    paths = []
    for fastq_path in fastq_paths:
        paths.extend(glob.glob(os.path.join(fastq_path, "**", "*.fastq.gz"), recursive=True))
    return {os.path.abspath(path) for path in paths}


def fastq_matches_sample(path, sample, sample_alias):
    name = os.path.basename(path)
    parts = set(os.path.normpath(path).split(os.sep))
    return (
        name.startswith(f"{sample}_")
        or f"_{sample}_" in name
        or f"Sample_{sample}" in parts
        or (sample_alias and (name.startswith(f"{sample_alias}_") or f"_{sample_alias}_" in name))
    )


def paired_fastqs(fastq_set):
    for r1 in sorted(fastq_set):
        folder, name = os.path.split(r1)
        if "_R1_" in name:
            r2 = os.path.join(folder, name.replace("_R1_", "_R2_", 1))
            if r2 in fastq_set:
                yield r1, r2


def physical_fastq_source(path, roots):
    """Identify the sequenced library and its configured run for a pooled read."""
    path = Path(path).absolute()
    for index, root in enumerate(roots):
        root = Path(root).absolute()
        if root not in path.parents:
            continue
        for parent in path.parents:
            if parent.name.startswith("Sample_"):
                return index, parent.name[7:], parent.name
            if parent == root:
                break
        library = re.split(r"(?:_S[0-9]+)?(?:_L[0-9]{3})?_R[12]_", path.name, maxsplit=1)[0]
        return index, re.sub(r"^Sample_", "", library), None
    sys.exit(f"Pixelator FASTQ is outside the configured FASTQ roots: {path}")


def pooled_fastq_pairs(libraries, fastq_set, roots):
    by_library = defaultdict(set)
    for path in fastq_set:
        name = os.path.basename(path)
        if re.search(r"_R[12]_", name) and not name.startswith("Undetermined_"):
            _, library, _ = physical_fastq_source(path, roots)
            if library != "Undetermined":
                by_library[library].add(path)

    pool_libraries = {}
    pool_pairs = {}
    pool_panels = {}
    pool_hashes = set()
    samples = set()
    pools = {csv_value(row, "pool") for row in libraries}
    for row in libraries:
        sample = csv_value(row, "sample", "Name")
        pool = csv_value(row, "pool")
        hash_index = csv_value(row, "hash_index")
        if not pool or not re.fullmatch(r"[0-9]+", hash_index) or int(hash_index) < 1:
            sys.exit(f"proxiome-v2 sample '{sample}' requires a pool and a positive integer hash_index.")
        if pool == sample:
            sys.exit(f"Pool and biological sample IDs must differ: {sample}")
        key = (pool, int(hash_index))
        if key in pool_hashes or sample in samples:
            sys.exit(f"Duplicate sample or pool/hash assignment in libraries.csv: {sample}, {pool}, {hash_index}")
        pool_hashes.add(key)
        samples.add(sample)

        library = csv_value(row, "fastq_library")
        if not library:
            library = next(iter(by_library)) if len(pools) == len(by_library) == 1 else pool
        panel = (csv_value(row, "panel", "Panel"), csv_value(row, "panel_file"))
        if pool in pool_libraries:
            if pool_panels[pool] != panel:
                sys.exit(f"Samples in pool '{pool}' must use the same panel.")
            if pool_libraries[pool] != library:
                sys.exit(f"Pool '{pool}' maps to multiple FASTQ libraries.")
            continue
        if library not in by_library:
            sys.exit(f"No FASTQ library matches '{library}' for pool '{pool}'. Set fastq_library in libraries.csv.")
        if library in pool_libraries.values():
            sys.exit(f"FASTQ library '{library}' is assigned to multiple pools.")
        files = by_library[library]
        pairs = list(paired_fastqs(files))
        if len(pairs) * 2 != len(files):
            sys.exit(f"Unpaired FASTQ in pooled library '{library}'.")
        pool_pairs[pool] = pairs
        pool_libraries[pool] = library
        pool_panels[pool] = panel
    return pool_pairs


def warn_unused_fastqs(fastq_set, used_fastqs):
    unused = sorted(fastq_set - used_fastqs)
    if unused:
        print("WARNING: FASTQ files were found but not included in pixelator_samplesheet.csv:", file=sys.stderr)
        for path in unused:
            print(f"WARNING: {path}", file=sys.stderr)


def write_pixelator_samplesheet_from_libraries(libraries_csv, fastq_paths, output_csv):
    if not os.path.isfile(libraries_csv):
        sys.exit(f"\nlibraries.csv is required for pixiome when --pixelator-samplesheet is not provided: {libraries_csv}\n")
    rows = []
    fastq_set = all_fastqs(fastq_paths)
    used_fastqs = set()
    with open(libraries_csv, newline="") as handle:
        reader = csv.DictReader(handle)
        libraries = list(reader)
    pooled = any(csv_value(row, "design") == "proxiome-v2" for row in libraries)
    if pooled:
        if any(csv_value(row, "design") != "proxiome-v2" for row in libraries):
            sys.exit("Pixelator requires one design per run.")
        pool_pairs = pooled_fastq_pairs(libraries, fastq_set, fastq_paths)
    else:
        if any(csv_value(row, "pool", "hash_index") for row in libraries):
            sys.exit("Pixelator pool and hash_index require design proxiome-v2.")
        all_pairs = list(paired_fastqs(fastq_set))
    for row in libraries:
        sample = csv_value(row, "sample", "Name")
        sample_alias = csv_value(row, "sample_alias")
        condition = csv_value(row, "condition", "Condition")
        design = csv_value(row, "design")
        panel = csv_value(row, "panel", "Panel")
        panel_file = csv_value(row, "panel_file")
        missing = []
        for column, value in {
            "sample": sample,
            "sample_alias": sample_alias,
            "condition": condition,
            "design": design,
        }.items():
            if not value:
                missing.append(column)
        if not panel and not panel_file:
            missing.append("panel or panel_file")
        if missing:
            sys.exit("\nlibraries.csv is missing required pixiome values: " + ", ".join(missing) + ".\n")
        pool_metadata = {}
        if pooled:
            pool = csv_value(row, "pool")
            pool_metadata = {"pool": pool, "hash_index": int(csv_value(row, "hash_index"))}
            pairs = pool_pairs[pool]
        else:
            pairs = [pair for pair in all_pairs if fastq_matches_sample(pair[0], sample, sample_alias)]
        if not pairs:
            sys.exit(f"\nNo paired FASTQs found for pixiome library '{sample}'.\n")
        for fastq_1, fastq_2 in pairs:
            duplicates = sorted({path for path in (fastq_1, fastq_2) if path in used_fastqs})
            if duplicates and not pooled:
                sys.exit(f"\nFASTQ assigned to multiple pixiome rows for library '{sample}': {', '.join(duplicates)}\n")
            used_fastqs.update([fastq_1, fastq_2])
            rows.append({
                **pool_metadata,
                "sample": sample,
                "sample_alias": sample_alias,
                "condition": condition,
                "design": design,
                "panel": panel,
                "panel_file": os.path.abspath(panel_file) if panel_file else "",
                "fastq_1": fastq_1,
                "fastq_2": fastq_2,
            })
    warn_unused_fastqs(fastq_set, used_fastqs)
    with open(output_csv, "w", newline="") as handle:
        panel_columns = []
        if any(row["panel"] for row in rows):
            panel_columns.append("panel")
        if any(row["panel_file"] for row in rows):
            panel_columns.append("panel_file")
        fieldnames = ["sample", "sample_alias", "condition", "design"] + panel_columns + ["fastq_1", "fastq_2"]
        if pooled:
            fieldnames = ["pool", "hash_index"] + fieldnames
        writer = csv.DictWriter(handle, fieldnames=fieldnames, extrasaction="ignore", lineterminator="\n" if pooled else "\r\n")
        writer.writeheader()
        writer.writerows(rows)
    return sorted({row["sample"] for row in rows})


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--libraries", required=True)
    parser.add_argument("--fastq-paths", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()
    fastq_paths = [path for path in args.fastq_paths.split(",") if path]
    write_pixelator_samplesheet_from_libraries(args.libraries, fastq_paths, args.output)


if __name__ == "__main__":
    main()
