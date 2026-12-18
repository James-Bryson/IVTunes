"""Reading the mapped reads: which reads are IVT reads, of which barcode, and which are sample reads."""
from __future__ import annotations

from dataclasses import dataclass

import pysam

MIN_MAPQ = 60
MIN_ALIGNED = 0.8           # aligned query length as a share of the read length


@dataclass
class ReadClasses:
    classes: dict             # read ID -> design index of its IVT's barcode, or -1 for a sample read; reads failing the filter absent
    primary: int              # primary records in the BAM
    found: int                # of those, reads also in the WarpDemuX predictions


def classify_reads(bam_path: str, ivt_index: dict, wanted: set | None = None, ivt_optional: bool = False) -> ReadClasses:
    """Primary alignments with MAPQ >= 60 and at least 80% of the read aligned. Reads aligned to a contig in ivt_index are IVT
    reads of that barcode; the others are sample reads. wanted (the WarpDemuX read IDs) only counts how many are found.
    ivt_optional (rates from another run): a BAM mapped without any of the IVT sequences is accepted."""
    classes, primary, found = {}, 0, 0
    with pysam.AlignmentFile(bam_path, check_sq=False) as bam:
        references = set(bam.references)
        missing = [c for c in ivt_index if c not in references]
        if missing and not (ivt_optional and len(missing) == len(ivt_index)):
            raise ValueError(f"IVT sequences {missing} are not in the BAM's reference ({len(bam.references)} sequences). The IVT "
                             f"sequences must be part of the reference the reads are mapped to (e.g. awk 1 genome.fa ivt_sequences.fa > "
                             f"reference.fa, then map again); if they are, check that the design table uses the names in the FASTA "
                             f"headers")
        for r in bam.fetch(until_eof=True):
            if r.is_secondary or r.is_supplementary:
                continue
            primary += 1
            if wanted is not None and r.query_name in wanted:
                found += 1
            if r.is_unmapped or r.mapping_quality < MIN_MAPQ:
                continue
            length = r.infer_read_length()
            if not length or r.query_alignment_length / length < MIN_ALIGNED:
                continue
            classes[r.query_name] = ivt_index.get(r.reference_name, -1)
    return ReadClasses(classes, primary, found)
