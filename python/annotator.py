#!/usr/bin/env python3
"""Annotate MACS3 peaks with off-target hits, gRNA matches, and nearby exons."""

from __future__ import annotations

import argparse
import bisect
import os
import re
import sys
from dataclasses import dataclass
from typing import BinaryIO, Iterable
import sys
sys.path.append('/Volumes/Analysis/tkscripts')
import fasta

DEFAULT_GENOME_DIR = "/Volumes/Analysis/references/genomes/hg38"
DEFAULT_GTF = "/Volumes/Analysis/references/gtf/GRCh38.gtf"
DEFAULT_PEAKS = "macs3/SpCas9_APOB2_minus_S19_peaks.xls"
DEFAULT_OFFTARGETS = "filtered/spcas9.out"
DEFAULT_GRNAS = ["TTCACTTCCGAGATCTCTTC", "TTCACTTCAGAGATCTCCTC"]

DEFAULT_GRNAS = ['TACATCGTCTAACATAGC', 
'TATTGGTCTTCCACGGTC',
'GTCCATAAGACGAAGGGC',
'AGGACGCGGCTGTACCCA',
'ATCCGCCCGGTACCGTGG',
'GTGAGGTATCCCCGGCGG']


DEFAULT_OUTPUT_DIR = "annotated"




@dataclass(frozen=True)
class Peak:
    index: int
    chrom: str
    start: int
    end: int
    pvalue: str
    qvalue: str


@dataclass(frozen=True)
class OffTarget:
    label: str
    position: int
    mismatches: str


@dataclass(frozen=True)
class Exon:
    gene: str
    number: str
    start: int
    end: int


@dataclass
class FastaIndex:
    handle: BinaryIO
    offset: int
    line_bases: int
    line_bytes: int


def parse_args(argv: list[str] | None = None) -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Annotate peak intervals using Cas-OFFinder hits, gRNA similarity, and GTF exons."
    )
    parser.add_argument(
        "--peak",
        nargs="+",
        action="append",
        dest="peak_groups",
        metavar="FILE",
        help="one or more MACS3 peak TSV/XLS files",
    )
    parser.add_argument("--offtarget", default=DEFAULT_OFFTARGETS, help="Cas-OFFinder TSV file")
    parser.add_argument("--fasta", default=DEFAULT_GENOME_DIR, help="directory containing per-chromosome FASTA files")
    # parser.add_argument("--genome-dir", default=DEFAULT_GENOME_DIR, help="directory containing per-chromosome FASTA files")
    parser.add_argument("--gtf", default=DEFAULT_GTF, help="GTF annotation file")
    parser.add_argument("--distance", type=int, default=1000, help="maximum annotation distance in bases")
    parser.add_argument("--grna", nargs="+", default=DEFAULT_GRNAS, help="one or more gRNA sequences")
    parser.add_argument("--flen", type=int, default=250, help="fragment length centered on each peak")
    parser.add_argument(
        "-o",
        "--output-dir",
        default=DEFAULT_OUTPUT_DIR,
        help="directory for *.annotated.tsv output files",
    )
    parser.add_argument("--verbose", action="store_true", help="report progress to stderr")
    args = parser.parse_args(argv)
    if args.distance < 0:
        parser.error("--distance must be non-negative")
    if args.flen < 1:
        parser.error("--flen must be positive")
    if not args.grna or any(not re.fullmatch(r"[ACGTNacgtn]+", seq) for seq in args.grna):
        parser.error("--grna values must contain only A, C, G, T, or N")
    args.peak = (
        [path for group in args.peak_groups for path in group]
        if args.peak_groups
        else [DEFAULT_PEAKS]
    )
    del args.peak_groups
    args.grna = [seq.upper() for seq in args.grna]
    return args


def probability_from_log10(value: str) -> str:
    try:
        return f"{10 ** (-float(value)):.6g}"
    except ValueError as exc:
        raise ValueError(f"invalid -log10 probability value: {value!r}") from exc


def read_peaks(path: str, index_offset: int = 0) -> list[Peak]:
    peaks: list[Peak] = []
    p_col, q_col = 7, 8
    with open(path) as source:
        for line_number, line in enumerate(source, start=1):
            fields = line.rstrip("\n").split("\t")
            if not fields or fields[0].startswith("#") or not fields[0]:
                continue
            if fields[0].lower() in {"chr", "chrom", "chromosome"}:
                lowered = [field.lower().replace(" ", "") for field in fields]
                for index, name in enumerate(lowered):
                    if name in {"-log10(pvalue)", "-log10(p-value)"}:
                        p_col = index
                    elif name in {"-log10(qvalue)", "-log10(q-value)"}:
                        q_col = index
                continue
            required_col = max(2, p_col, q_col)
            if len(fields) <= required_col:
                raise ValueError(f"{path}:{line_number}: peak row has fewer than {required_col + 1} columns")
            try:
                start, end = int(fields[1]), int(fields[2])
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: invalid peak coordinates") from exc
            if end < start:
                raise ValueError(f"{path}:{line_number}: peak end precedes start")
            peaks.append(
                Peak(
                    index=index_offset + len(peaks),
                    chrom=fields[0],
                    start=start,
                    end=end,
                    pvalue=probability_from_log10(fields[p_col]),
                    qvalue=probability_from_log10(fields[q_col]),
                )
            )
    return peaks


def read_offtargets(path: str) -> dict[str, list[OffTarget]]:
    annotations: dict[str, list[OffTarget]] = {}
    with open(path) as source:
        for line_number, line in enumerate(source, start=1):
            if not line.strip() or line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            # for i, f in enumerate(fields):
                # print(f'{i}\t{f}')
            chrom = fields[4]
            label = fields[0]
            pos = int(fields[5])
            mismatches = int(fields[7])
            
            if len(fields) < 8:
                raise ValueError(f"{path}:{line_number}: off-target row has fewer than 8 columns")
            try:
                position = int(fields[5])
            except ValueError as exc:
                raise ValueError(f"{path}:{line_number}: invalid off-target position") from exc
            annotations.setdefault(chrom, []).append(OffTarget(label, pos, mismatches))
            # anotations.append(OffTarget(label, ))
            # annotations.setdefault(fields[3], []).append(OffTarget(fields[0], position, fields[7]))
    for values in annotations.values():
        values.sort(key=lambda target: target.position)
    return annotations


def point_interval_distance(position: int, start: int, end: int) -> int:
    if position < start:
        return start - position
    if position > end:
        return position - end
    return 0


def interval_distance(start_a: int, end_a: int, start_b: int, end_b: int) -> int:
    if end_a < start_b:
        return start_b - end_a
    if end_b < start_a:
        return start_a - end_b
    return 0


def annotate_offtarget(peak: Peak, offtargets: dict[str, list[OffTarget]], distance: int) -> str:
    targets = offtargets.get(peak.chrom, [])
    positions = [target.position for target in targets]
    left = bisect.bisect_left(positions, peak.start - distance)
    right = bisect.bisect_right(positions, peak.end + distance)
    if left == right:
        return "."
    closest = min(
        targets[left:right],
        key=lambda target: (point_interval_distance(target.position, peak.start, peak.end), target.position),
    )
    return f"{closest.label}:{closest.position}:{closest.mismatches}"


class GenomeReader:
    """Fetch subsequences from one-FASTA-per-chromosome references without loading chromosomes."""

    def __init__(self, directory: str):
        self.directory = directory
        self.indices: dict[str, FastaIndex] = {}

    def close(self) -> None:
        for index in self.indices.values():
            index.handle.close()

    def _path(self, chrom: str) -> str:
        candidates = [os.path.join(self.directory, f"{chrom}.fa")]
        if chrom.startswith("chr"):
            candidates.append(os.path.join(self.directory, f"{chrom[3:]}.fa"))
        else:
            candidates.append(os.path.join(self.directory, f"chr{chrom}.fa"))
        for candidate in candidates:
            if os.path.exists(candidate):
                return candidate
        raise FileNotFoundError(f"no FASTA file found for chromosome {chrom!r} in {self.directory}")

    def _index(self, chrom: str) -> FastaIndex:
        if chrom in self.indices:
            return self.indices[chrom]
        handle = open(self._path(chrom), "rb")
        header = handle.readline()
        first_sequence_line = handle.readline()
        if not header.startswith(b">") or not first_sequence_line:
            handle.close()
            raise ValueError(f"invalid FASTA for chromosome {chrom!r}")
        line_bases = len(first_sequence_line.rstrip(b"\r\n"))
        if not line_bases:
            handle.close()
            raise ValueError(f"empty FASTA sequence for chromosome {chrom!r}")
        index = FastaIndex(handle, len(header), line_bases, len(first_sequence_line))
        self.indices[chrom] = index
        return index

    def fetch(self, chrom: str, start: int, end: int) -> str:
        start = max(0, start)
        if end <= start:
            return ""
        index = self._index(chrom)
        result: list[bytes] = []
        cursor = start
        while cursor < end:
            line_number, in_line = divmod(cursor, index.line_bases)
            take = min(end - cursor, index.line_bases - in_line)
            index.handle.seek(index.offset + line_number * index.line_bytes + in_line)
            chunk = index.handle.read(take)
            if not chunk:
                break
            result.append(chunk)
            cursor += len(chunk)
            if len(chunk) < take:
                break
        return b"".join(result).decode("ascii").upper()


COMPLEMENT = str.maketrans("ACGTN", "TGCAN")


def reverse_complement(sequence: str) -> str:
    return sequence.translate(COMPLEMENT)[::-1]


def hamming_mismatches(query: str, target: str) -> int:
    return sum(left != right or left == "N" or right == "N" for left, right in zip(query, target))


def minimum_grna_mismatches(fragment: str, grnas: Iterable[str]) -> int | None:
    best: int | None = None
    strands = (fragment, reverse_complement(fragment))
    for grna in grnas:
        if len(fragment) < len(grna):
            continue
        for strand in strands:
            for start in range(len(strand) - len(grna) + 1):
                mismatches = hamming_mismatches(grna, strand[start : start + len(grna)])
                if best is None or mismatches < best:
                    best = mismatches
                    if best == 0:
                        return best
    return best


# ft = fasta.FastaCache(filename="/Volumes/Analysis/references/genomes/hg38.fa")
# seq = ft.get_sequence("chr1", 62597350-500, 62597350
# +500)

# mm = minimum_grna_mismatches(seq, DEFAULT_GRNAS)
# print(mm)
# exit()

GTF_ATTRIBUTE = re.compile(r'(?:^|;\s*)([^\s;]+)\s+(?:"([^"]*)"|([^;\s]+))')


def parse_gtf_attributes(value: str) -> dict[str, str]:
    return {key: quoted or plain for key, quoted, plain in GTF_ATTRIBUTE.findall(value)}


def collect_nearby_exons(gtf_path: str, peaks: list[Peak], distance: int) -> dict[int, list[Exon]]:
    peaks_by_chrom: dict[str, list[Peak]] = {}
    for peak in peaks:
        peaks_by_chrom.setdefault(peak.chrom, []).append(peak)
    peak_starts: dict[str, list[int]] = {}
    maximum_spans: dict[str, int] = {}
    for chrom, values in peaks_by_chrom.items():
        values.sort(key=lambda peak: peak.start)
        peak_starts[chrom] = [peak.start for peak in values]
        maximum_spans[chrom] = max(peak.end - peak.start for peak in values)

    nearby: dict[int, list[Exon]] = {}
    with open(gtf_path) as source:
        for line_number, line in enumerate(source, start=1):
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 9 or fields[2].lower() != "exon" or fields[0] not in peaks_by_chrom:
                continue
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError as exc:
                raise ValueError(f"{gtf_path}:{line_number}: invalid exon coordinates") from exc
            attributes = parse_gtf_attributes(fields[8])
            gene = attributes.get("gene_name") or attributes.get("gene_id") or "."
            exon_number = attributes.get("exon_number") or attributes.get("exon_id") or "."
            exon = Exon(gene, exon_number, start, end)
            chrom_peaks = peaks_by_chrom[fields[0]]
            candidate_start = bisect.bisect_left(
                peak_starts[fields[0]], start - distance - maximum_spans[fields[0]]
            )
            candidate_end = bisect.bisect_right(peak_starts[fields[0]], end + distance)
            for peak in chrom_peaks[candidate_start:candidate_end]:
                if peak.end < start - distance:
                    continue
                if interval_distance(peak.start, peak.end, start, end) <= distance:
                    nearby.setdefault(peak.index, []).append(exon)
    return nearby


def annotate_exon(peak: Peak, exons: dict[int, list[Exon]]) -> str:
    candidates = exons.get(peak.index, [])
    if not candidates:
        return "."
    closest = min(
        candidates,
        key=lambda exon: (interval_distance(peak.start, peak.end, exon.start, exon.end), exon.gene, exon.number),
    )
    distance = interval_distance(peak.start, peak.end, closest.start, closest.end)
    number = closest.number if closest.number.startswith("e") else f"e{closest.number}"
    return f"{closest.gene}:{number}:{distance}"


def verbose(args: argparse.Namespace, message: str) -> None:
    if args.verbose:
        print(f"[annotator] {message}", file=sys.stderr, flush=True)


def annotated_filename(path: str) -> str:
    stem, _ = os.path.splitext(os.path.basename(path))
    return f"{stem}.annotated.tsv"


def output_paths(peak_paths: list[str], output_dir: str) -> dict[str, str]:
    paths: dict[str, str] = {}
    seen: dict[str, str] = {}
    for peak_path in peak_paths:
        name = annotated_filename(peak_path)
        if name in seen:
            raise ValueError(
                f"peak inputs {seen[name]!r} and {peak_path!r} produce the same output filename {name!r}"
            )
        seen[name] = peak_path
        paths[peak_path] = os.path.join(output_dir, name)
    return paths


def write_annotations(
    peaks: list[Peak],
    output_path: str,
    offtargets: dict[str, list[OffTarget]],
    exons: dict[int, list[Exon]],
    fastareader: fasta.FastaCache,
    # genome: GenomeReader,
    args: argparse.Namespace,
) -> None:
    with open(output_path, "w") as destination:
        for peak in peaks:
            center = (peak.start + peak.end) // 2
            fragment_start = center - args.flen // 2
            fragment = fastareader.get_sequence(peak.chrom, fragment_start,fragment_start + args.flen)
            # fragment = genome.fetch(peak.chrom, fragment_start, fragment_start + args.flen)
            mismatches = minimum_grna_mismatches(fragment, args.grna)
            fields = [
                peak.chrom,
                str(peak.start),
                str(peak.end),
                peak.pvalue,
                peak.qvalue,
                annotate_offtarget(peak, offtargets, args.distance),
                "." if mismatches is None else str(mismatches),
                annotate_exon(peak, exons),
            ]
            destination.write("\t".join(fields) + "\n")


def run(args: argparse.Namespace) -> None:
    os.makedirs(args.output_dir, exist_ok=True)
    destinations = output_paths(args.peak, args.output_dir)
    peaks_by_file: dict[str, list[Peak]] = {}
    all_peaks: list[Peak] = []
    for peak_path in args.peak:
        peaks = read_peaks(peak_path, len(all_peaks))
        peaks_by_file[peak_path] = peaks
        all_peaks.extend(peaks)
        verbose(args, f"loaded {len(peaks)} peaks from {peak_path}")
    verbose(args, f"loading off-targets from {args.offtarget}")
    offtargets = read_offtargets(args.offtarget)
    verbose(args, f"scanning GTF for {len(all_peaks)} peaks: {args.gtf}")
    exons = collect_nearby_exons(args.gtf, all_peaks, args.distance)
    verbose(args, f"found nearby exon candidates for {len(exons)} peaks")

    if args.fasta is not None:
        fastareader = fasta.FastaCache(filename=args.fasta)
    else:
        fastareader = None

    # genome = GenomeReader(args.genome_dir)
    try:
        for peak_path in args.peak:
            output_path = destinations[peak_path]
            verbose(args, f"annotating {peak_path} -> {output_path}")
            write_annotations(peaks_by_file[peak_path], output_path, offtargets, exons, fastareader, args)
            verbose(args, f"wrote {len(peaks_by_file[peak_path])} records to {output_path}")
    finally:
        pass
        # genome.close()


def main(argv: list[str] | None = None) -> int:
    args = parse_args(argv)
    try:
        run(args)
    except (OSError, ValueError) as exc:
        print(f"annotator.py: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
