"""Discover profiling outputs and prepare data for the coverage browser."""

import gzip
import re
import shutil
import logging
from dataclasses import dataclass
from pathlib import Path
from typing import List, Optional
import pysam
import pandas as pd
from pysam import bcftools

from .process_bam import write_taxid_network
from .sig_archive import FileArchive, quick_concat_to_bgzip

@dataclass
class BrowserInputs:
    full: Path
    output: Path
    bam: Optional[Path]
    coverage: Optional[Path]
    reference: Optional[Path]
    vcfs: List[Path]
    node_file: Optional[Path]
    edge_file: Optional[Path]


def _input_file(value, label):
    path = Path(value).expanduser().resolve()
    if not path.is_file():
        raise ValueError(f"{label} file not found: {path}")
    return path


def _sample_prefix(bam):
    return re.sub(r"\.gottcha_[^.]+$", "", bam.stem)


def resolve_inputs(*, results=None, prefix=None, bam=None, coverage=None,
                   full=None, reference=None, vcfs=(), output=None,
                   call_variants=False, node_file=None, edge_file=None, g2_archive=None):
    """Match files by sample prefix; never choose arbitrarily among samples."""
    directory = Path(results).expanduser().resolve() if results else None
    if directory is not None and not directory.is_dir():
        raise ValueError(f"Result directory not found: {directory}")
    if prefix and directory is None:
        raise ValueError("--prefix requires --results")
    if prefix and Path(prefix).name != prefix:
        raise ValueError("--prefix must be a sample name, not a path")

    bam = _input_file(bam, "BAM") if bam else None
    coverage = _input_file(coverage, "Coverage") if coverage else None
    full = _input_file(full, "Full taxonomy") if full else None
    reference = _input_file(reference, "Reference") if reference else None
    vcfs = [_input_file(vcf, "VCF") for vcf in vcfs]

    if directory is not None:
        prefix = prefix or (
            full.name.removesuffix(".full.tsv") if full else
            _sample_prefix(bam) if bam else
            re.sub(r"\.gottcha_[^.]+\.coverage\.tsv$", "", coverage.name) if coverage else None
        )
        if prefix is None:
            candidates = sorted(directory.glob("*.gottcha_*.bam"))
            if len(candidates) != 1:
                raise ValueError(
                    f"Expected one GOTTCHA2 BAM in {directory}; found {len(candidates)}. "
                    "Use --prefix to select a sample or --bam to specify its BAM."
                )
            bam = candidates[0]
            prefix = _sample_prefix(bam)
        if bam is None and coverage is None:
            candidates = sorted(
                path for path in directory.glob("*.bam")
                if _sample_prefix(path) == prefix
            )
            if len(candidates) != 1:
                raise ValueError(
                    f"Expected one BAM for sample '{prefix}'; found {len(candidates)}. "
                    "Specify --bam explicitly."
                )
            bam = candidates[0]
        
        if full is None:
            full = _input_file(directory / f"{prefix}.full.tsv", "Full taxonomy")
            logging.debug(f"Using full taxonomy candidate: {full}")
        
        if not vcfs and bam is not None:
            candidate = directory / f"{bam.stem}.vcf.gz"
            if candidate.is_file():
                vcfs = [candidate]
            logging.debug(f"Using VCF candidate: {vcfs}")

        if call_variants:
            if reference is None and not vcfs:
                logging.info("No VCFs found; attempting to locate reference.")
                # Prefer an already prepared reference over the original gzip.
                for suffix in ("fa.bgz", "fna.bgz", "fna.gz"):
                    candidate = directory / f"{prefix}.sig_extracted.{suffix}"
                    if candidate.exists():
                        reference = candidate
                        logging.debug(f"Using reference candidate: {reference}")
                        break
                if reference is None:
                    # if g2_archive is provided, attempt to extract reference from it
                    g2_archive = Path(g2_archive)
                    if g2_archive.exists():
                        logging.debug(f"Attempting to extract reference from archive: {g2_archive}")
                        df_profile = pd.read_csv(
                            full, sep="\t", usecols=["LEVEL", "TAXID"], dtype=str,
                        )
                        df_profile['pattern'] = "*" + df_profile['TAXID'] + "*.gz"

                        patterns = list(df_profile.loc[
                            df_profile["LEVEL"] == "strain", "pattern"
                        ].dropna().str.strip())

                        with FileArchive(g2_archive) as archive:
                            filenames = archive.search_files(patterns)

                            extracted_reference = directory / f"{prefix}.sig_extracted.fa.bgz"

                            # Extract those signatures from the archive to create a smaller reference for read mapping
                            extracted_content, processed_files, skipped_files = quick_concat_to_bgzip(
                                                                                    g2_archive,
                                                                                    separator=str('\n').encode('utf-8'),
                                                                                    skip_missing=False, 
                                                                                    filenames=filenames)

                            extracted_reference.write_bytes(extracted_content)
                            if extracted_reference.stat().st_size == 0:
                                logging.error(
                                    f"ERROR: no queried signatures could be extracted from {g2_archive}; {extracted_reference} is empty."
                                )

                            reference = extracted_reference

        if node_file is None:
            candidate = directory / f"{bam.stem}.nodes.tsv"
            if candidate.is_file():
                node_file = _input_file(candidate, "Nodes file")
                logging.debug(f"Using node file candidate: {node_file}")
            else:
                node_file = None
            
        if edge_file is None:
            candidate = directory / f"{bam.stem}.edges.tsv"
            if candidate.is_file():
                edge_file = _input_file(candidate, "Edges file")
                logging.debug(f"Using edge file candidate: {edge_file}")
            else:
                edge_file = None

        if coverage is None:
            candidate = directory / f"{bam.stem}.coverage.tsv"
            if candidate.is_file():
                coverage = _input_file(candidate, "Coverage")
                logging.debug(f"Using coverage candidate: {coverage}")
            else:
                coverage = None


    if bam is None and coverage is None:
        raise ValueError("Provide --results, --bam, or an existing --coverage file")
    if full is None:
        raise ValueError("--full is required when not using --results")
    if not call_variants:
        if reference is not None and not vcfs:
            logging.warning('--reference is ignored without --call-variants; generating coverage-only HTML.')
        reference = None
    if reference is not None and bam is None and not vcfs:
        raise ValueError("--reference requires --bam to call variants")

    if output:
        output = Path(output).expanduser().resolve()
    elif directory is not None:
        output = directory / f"{prefix}.coverage.html"
    elif bam is not None:
        output = bam.parent / f"{_sample_prefix(bam)}.coverage.html"
    else:
        output = Path("coverage_visualization.html").resolve()
    if output.is_dir():
        raise ValueError(f"Output must be an HTML file, not a directory: {output}")
    if output in [full, bam, coverage, reference, *vcfs]:
        raise ValueError("Output HTML must not overwrite an input file")

    return BrowserInputs(full, output, bam, coverage, reference, vcfs, node_file, edge_file)


def _prepare_reference(reference, destination):
    """Stream plain or gzip FASTA into an indexed BGZF copy, leaving input intact."""
    with reference.open("rb") as source:
        compressed = source.read(2) == b"\x1f\x8b"
    opener = gzip.open if compressed else open
    with opener(reference, "rb") as source, pysam.BGZFile(str(destination), "wb") as target:
        shutil.copyfileobj(source, target)
    pysam.faidx(str(destination))


def prepare_inputs(inputs, workdir, *, threads=1, call_variants=False):
    """Run bundled samtools/bcftools with the same filters as the shell workflow.

    Large intermediates stay on disk in the caller's temporary directory.
    pysam raises SamtoolsError for a failed step, so subsequent steps cannot
    silently consume partial coverage, pileup, or variant files.
    """
    workdir = Path(workdir)
    coverage = inputs.coverage
    if coverage is None:
        coverage = workdir / f"{inputs.bam.stem}.coverage.tsv"
        pysam.coverage("-o", str(coverage), str(inputs.bam), catch_stdout=False)
        logging.debug(f"Coverage file generated: {coverage}")

    vcfs = list(inputs.vcfs)

    if inputs.bam and (inputs.node_file is None or inputs.edge_file is None):
        node_file = workdir / f"{inputs.bam.stem}.nodes.tsv"
        edge_file = workdir / f"{inputs.bam.stem}.edges.tsv"
        write_taxid_network(str(inputs.bam), str(node_file), str(edge_file))
        logging.debug(f"Taxa network files generated: {node_file}, {edge_file}")
    else:
        node_file = inputs.node_file
        edge_file = inputs.edge_file

    if vcfs or not call_variants or inputs.reference is None:
        return coverage, vcfs, node_file, edge_file

    # Prepare a reference FASTA for variant calling, if not already provided.
    reference = workdir / "reference.fa.bgz"
    if inputs.reference.suffix in (".bgz"):
        reference = inputs.reference
    else:
        _prepare_reference(inputs.reference, reference)
    
    # with pysam.AlignmentFile(str(inputs.bam), "rb") as bam, pysam.FastaFile(str(reference)) as fasta:
    #     lengths = dict(zip(fasta.references, fasta.lengths))
    #     mismatched = [name for name, length in zip(bam.references, bam.lengths)
    #                   if lengths.get(name) != length]
    #     if mismatched:
    #         logging.info(
    #             f"missing or mismatched: {', '.join(mismatched[:5])}"
    #         )

    pileup = workdir / f"{inputs.bam.stem}.pileup.bcf"
    vcf = workdir / f"{inputs.bam.stem}.vcf.gz"
    if len(inputs.vcfs) == 0:
        bcftools.mpileup(
            "-Ob", "-o", str(pileup), "-f", str(reference), "-q", "20", "-Q", "20",
            "-a", "FORMAT/DP,FORMAT/AD", "--threads", str(threads), str(inputs.bam),
            catch_stdout=False,
        )
        bcftools.call(
            "-mv", "--ploidy", "1", "-Oz", "--threads", str(threads),
            "-o", str(vcf), str(pileup), catch_stdout=False,
        )
        bcftools.index("-t", str(vcf), catch_stdout=False)
        vcfs = [vcf]

    return coverage, vcfs, node_file, edge_file
