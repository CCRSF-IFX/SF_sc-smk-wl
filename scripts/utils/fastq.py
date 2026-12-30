import re
from pathlib import Path


def parse_fastq_filename(fastq_file, fallback_sample=None):
    basename = Path(fastq_file).name
    match = re.fullmatch(r"(.+)_S(\d+)(?:_L(\d{3}))?_([RI]\d?)_\d{3}\.fastq\.gz", basename)
    if match:
        sample, sample_number, lane, read = match.groups()
    else:
        sample = fallback_sample or basename.replace(".fastq.gz", "")
        sample_number = lane = read = ""
    return {
        "sample": sample[7:] if sample.startswith("Sample_") else sample,
        "sample_number": sample_number,
        "lane": lane or "",
        "read": read,
    }


def discover_fastq_samples(roots):
    """Use sample directory names or the Illumina prefix for loose FASTQs."""
    samples = set()
    for root in roots:
        for entry in Path(root).glob("*"):
            if entry.name.startswith("."):
                continue
            if entry.is_dir():
                name = entry.name
                samples.add(name[7:] if name.startswith("Sample_") else name)
            elif entry.name.endswith(".fastq.gz"):
                samples.add(parse_fastq_filename(entry)["sample"])
    return sorted(samples)
