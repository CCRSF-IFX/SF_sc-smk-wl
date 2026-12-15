import csv
import shutil
import subprocess
from pathlib import Path

import pytest


FB_LIBRARIES = [
    ("GEX_A", "GEX_A", 1, "Gene Expression"),
    ("DONOR_B", "AB_B", 2, "Antibody Capture"),
]


@pytest.mark.parametrize("pipeline,runs", [
    ("fb", [("HF2GLDMXY", "001", FB_LIBRARIES), ("HFJVHDRX2", "002", FB_LIBRARIES)]),
    ("multiome", [
        ("HCKFGDRX2", "001", [
            ("cornell_121", "4_cornell_121_GEX", 4, "Gene Expression"),
            ("cornell_122", "5_cornell_122_GEX", 5, "Gene Expression"),
            ("cornell_143", "7_cornell_143_GEX", 7, "Gene Expression"),
        ]),
        ("HCKFLDRX2", "001", [
            ("cornell_121", "20_cornell_121_ATAC", 4, "Chromatin Accessibility"),
            ("cornell_122", "21_cornell_122_ATAC", 5, "Chromatin Accessibility"),
            ("cornell_143", "23_cornell_143_ATAC", 7, "Chromatin Accessibility"),
        ]),
    ]),
], ids=["feature-barcode-mixed-names", "louis-staudt-multiome"])
def test_manifest_uses_physical_libraries(tmp_path, pipeline, runs):
    workflow = Path(__file__).resolve().parents[1]
    (tmp_path / "workflow").symlink_to(workflow, target_is_directory=True)
    for filename in ("program.py", "reference.py"):
        shutil.copyfile(workflow / "config" / filename, tmp_path / filename)

    roots = []
    expected = []
    with (tmp_path / "libraries.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["Name", "Flowcell", "Sample", "Type"])
        for index, (flowcell, lane, libraries) in enumerate(runs, 1):
            root = tmp_path / f"source{index}" / flowcell / "Unaligned"
            roots.append(str(root))
            for name, library, number, assay in libraries:
                writer.writerow([name, flowcell, library, assay])
                folder = root if lane == "002" else root / library
                folder.mkdir(parents=True, exist_ok=True)
                reads = ("I1", "R1", "R2", "R3") if assay == "Chromatin Accessibility" else ("I1", "I2", "R1", "R2")
                for read in reads:
                    path = folder / f"{library}_S{number}_L{lane}_{read}_001.fastq.gz"
                    path.touch()
                    expected.append((library, read, lane, str(index), str(path)))

    (tmp_path / "config.py").write_text(
        f"analysis={str(tmp_path)!r}\npipeline={pipeline!r}\nunaligned={roots!r}\n"
        "ref='hg38'\nlibraries='libraries.csv'\naggregate=False\n"
    )
    manifest = Path("fastq/fastq_manifest.tsv")
    subprocess.run(
        ["snakemake", "-s", f"workflow/Snakefile_{pipeline}", "--cores", "1", "--no-hooks", str(manifest)],
        cwd=tmp_path, check=True,
    )
    with (tmp_path / manifest).open(newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    actual = [(r["sample"], r["read"], r["lane"], r["fastq_root_index"], r["source_path"]) for r in rows]
    assert sorted(actual) == sorted(expected)
    for row in rows:
        assert Path(row["staged_path"]).parent == tmp_path / "fastq" / row["sample"]
