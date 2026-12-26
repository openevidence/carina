"""Command-line interface for CARINA zero-tuning genome assembler."""
from __future__ import annotations

import argparse
import json
import sys

from carina import __version__
from carina.assembler import assemble


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="carina",
        description="CARINA: Zero-tuning, haplotype-resolved de novo, trio/duo & WGS genome assembler.",
    )
    parser.add_argument("--version", action="version", version=f"carina {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_asm = sub.add_parser("assemble", help="Run zero-tuning de novo or trio/duo genome assembly.")
    p_asm.add_argument("-1", "--reads", required=True, help="Input FASTQ/FASTA/uBAM (.gz supported; comma-separated multi-file lists use the HiFi external-memory engine — concatenate multi-file ONT runs for in-memory mode).")
    p_asm.add_argument("-2", "--reads2", default=None, help="Optional paired-end R2 FASTQ/FASTA.")
    p_asm.add_argument("--maternal", default=None, help="Optional maternal reads (FASTQ/FASTA/uBAM) for full-trio or experimental single-parent duo phasing.")
    p_asm.add_argument("--paternal", default=None, help="Optional paternal reads (FASTQ/FASTA/uBAM) for full-trio or experimental single-parent duo phasing.")
    p_asm.add_argument("--hap1-yak", default=None, help="Optional parental hap1 .yak k-mer database (external-memory Trio WGS mode).")
    p_asm.add_argument("--hap2-yak", default=None, help="Optional parental hap2 .yak k-mer database (external-memory Trio WGS mode).")
    p_asm.add_argument("--ul", action="append", default=None, help="Optional ONT ultra-long reads (FASTQ/FASTA/.gz; repeatable or comma-separated).")
    p_asm.add_argument("--h1", action="append", default=None, help="Optional paired-end Hi-C R1 reads (FASTQ/FASTA/.gz; repeatable or comma-separated; requires --h2).")
    p_asm.add_argument("--h2", action="append", default=None, help="Optional paired-end Hi-C R2 reads (FASTQ/FASTA/.gz; repeatable or comma-separated; requires --h1).")
    p_asm.add_argument("-o", "--out", required=True, help="Output phased contigs FASTA path.")
    p_asm.add_argument("--primary", default=None, help="Optional output primary assembly FASTA (external-memory mode).")
    p_asm.add_argument("--out-hap1", "--hap1", dest="out_hap1", default=None, help="Optional output Hap1 (paternal/H1) FASTA path.")
    p_asm.add_argument("--out-hap2", "--hap2", dest="out_hap2", default=None, help="Optional output Hap2 (maternal/H2) FASTA path.")
    p_asm.add_argument("--gfa", default=None, help="Optional output GFA v1.0 assembly graph path.")
    p_asm.add_argument("--unphased-joins", default=None, help="Optional output BED of the places that rest on a guess (external-memory mode). join_N: the haplotypes are joined and only the phase is open. loop_N: a repeat longer than the reads that one chromosome seems to pass twice. In primary contigs also change_N: from one haplotype to another, and repeat_N: a repeat passed once more where the contigs end.")
    p_asm.add_argument("--stats", default=None, help="Optional output JSON telemetry path.")
    p_asm.add_argument("--tmp-dir", default=None, help="Optional scratch directory for external-memory shards.")
    p_asm.add_argument("--external-mem", action="store_true", help="Force external-memory sharded WGS engine.")
    p_asm.add_argument("-t", "--threads", type=int, default=None, help="OpenMP CPU thread count.")

    args = parser.parse_args(argv)

    if args.command == "assemble":
        try:
            res = assemble(
                reads=args.reads,
                reads2=args.reads2,
                maternal=args.maternal,
                paternal=args.paternal,
                out_primary=args.primary,
                out_fasta=args.out,
                out_hap1=args.out_hap1,
                out_hap2=args.out_hap2,
                hap1_yak=args.hap1_yak,
                hap2_yak=args.hap2_yak,
                ul=args.ul,
                hic1=args.h1,
                hic2=args.h2,
                tmp_dir=args.tmp_dir,
                external_mem=args.external_mem,
                out_gfa=args.gfa,
                out_stats=args.stats,
                out_unphased_joins=args.unphased_joins,
                threads=args.threads,
            )
        except (RuntimeError, FileNotFoundError, ValueError) as exc:
            print(str(exc), file=sys.stderr)
            return 2
        print(
            json.dumps(
                {
                    "fasta": str(res.fasta_path),
                    "primary_fasta": str(res.primary_fasta_path) if res.primary_fasta_path else None,
                    "hap1_fasta": str(res.hap1_fasta_path) if res.hap1_fasta_path else None,
                    "hap2_fasta": str(res.hap2_fasta_path) if res.hap2_fasta_path else None,
                    "gfa": str(res.gfa_path) if res.gfa_path else None,
                    "unphased_joins": str(res.unphased_joins_path) if res.unphased_joins_path else None,
                    "trio_mode": res.trio_mode,
                    "n_contigs": res.n_contigs,
                    "total_bp": res.total_bp,
                    "n50": res.n50,
                    "n_circular": res.n_circular,
                    "regimes_detected": res.regimes_detected,
                    "mode": res.mode,
                    "elapsed_s": res.elapsed_s,
                },
                indent=2,
            )
        )
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
