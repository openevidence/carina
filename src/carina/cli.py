"""Command-line interface for CARINA zero-tuning genome assembler."""
from __future__ import annotations

import argparse
import json
import sys

from carina import __version__
from carina.assembler import assemble
from carina.pbx_qc import PbxError, evaluate_assembly_against_pbx


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="carina",
        description="CARINA: Zero-tuning, haplotype-resolved de novo, trio/duo & WGS genome assembler.",
    )
    parser.add_argument("--version", action="version", version=f"carina {__version__}")
    sub = parser.add_subparsers(dest="command", required=True)

    p_asm = sub.add_parser("assemble", help="Run zero-tuning de novo or trio/duo genome assembly.")
    p_asm.add_argument("-1", "--reads", required=True, help="Input FASTQ/FASTA/uBAM (.gz supported; comma-separated multi-file lists accepted for HiFi, ONT, or mixed hybrids).")
    p_asm.add_argument("-2", "--reads2", default=None, help="Optional paired-end R2 FASTQ/FASTA(.gz); comma-separated multi-lane lists accepted.")
    p_asm.add_argument("--maternal", default=None, help="Optional maternal reads (FASTQ/FASTA/uBAM) for full-trio or experimental single-parent duo phasing.")
    p_asm.add_argument("--paternal", default=None, help="Optional paternal reads (FASTQ/FASTA/uBAM) for full-trio or experimental single-parent duo phasing.")
    p_asm.add_argument("--hap1-yak", default=None, help="Optional parental hap1 .yak k-mer database (external-memory Trio WGS mode).")
    p_asm.add_argument("--hap2-yak", default=None, help="Optional parental hap2 .yak k-mer database (external-memory Trio WGS mode).")
    p_asm.add_argument("--ul", action="append", default=None, help="Optional ONT ultra-long reads (FASTQ/FASTA/BAM/uBAM/.gz; repeatable or comma-separated).")
    p_asm.add_argument("--h1", action="append", default=None, help="Optional paired-end Hi-C R1 reads (FASTQ/FASTA/BAM/uBAM/.gz; repeatable or comma-separated; requires --h2).")
    p_asm.add_argument("--h2", action="append", default=None, help="Optional paired-end Hi-C R2 reads (FASTQ/FASTA/BAM/uBAM/.gz; repeatable or comma-separated; requires --h1).")
    p_asm.add_argument("-o", "--out", required=True, help="Output phased contigs FASTA path (.gz supported; use '-' or '/dev/stdout' for stdout).")
    p_asm.add_argument("--primary", default=None, help="Optional output deduplicated primary assembly FASTA (long-read mode).")
    p_asm.add_argument("--out-hap1", "--hap1", dest="out_hap1", default=None, help="Optional output Hap1 (paternal/H1) FASTA path.")
    p_asm.add_argument("--out-hap2", "--hap2", dest="out_hap2", default=None, help="Optional output Hap2 (maternal/H2) FASTA path.")
    p_asm.add_argument("--gfa", default=None, help="Optional output post-polish, post-Hi-C GFA v1.0 assembly graph path.")
    p_asm.add_argument("--gfa-noseq", default=None, help="Optional lightweight GFA v1.0 path with '*' sequences and exact LN:i:/rd:i:/KC:i: tags (Bandage-friendly).")
    p_asm.add_argument("--gfa-hap1", default=None, help="Optional output Hap1 GFA v1.0 path.")
    p_asm.add_argument("--gfa-hap2", default=None, help="Optional output Hap2 GFA v1.0 path.")
    p_asm.add_argument("--haplotypes-dir", default=None, help="Output directory for all P inferred haplotype FASTAs (hap1..hapP.fa[.gz])")
    p_asm.add_argument("--checkpoint-dir", default=None, help="Optional persistent directory for Stage B (EC) and Stage C (OVL) checkpoint/resume.")
    p_asm.add_argument("--quiet", action="store_true", help="Suppress live carina_core stderr progress streaming.")
    p_asm.add_argument("--unphased-joins", default=None, help="Optional output BED of the places that rest on a guess (external-memory mode). join_N: the haplotypes are joined and only the phase is open. loop_N: a repeat longer than the reads that one chromosome seems to pass twice. In primary contigs also change_N: from one haplotype to another, and repeat_N: a repeat passed once more where the contigs end.")
    p_asm.add_argument("--stats", default=None, help="Optional output JSON telemetry path.")
    p_asm.add_argument("--tmp-dir", default=None, help="Optional scratch directory for external-memory shards.")
    p_asm.add_argument("--external-mem", action="store_true", help="Force external-memory sharded WGS engine.")
    p_asm.add_argument("-t", "--threads", type=int, default=None, help="OpenMP CPU thread count.")
    p_asm.add_argument("--pbx-qc", default=None, help="Optional Panbiota .pbx single-cell atlas path or URL for post-assembly expressed-gene QC.")
    p_asm.add_argument("--pbx-transcripts", default=None, help="Optional gene/transcript FASTA for canonical k-mer expressed-gene recovery with --pbx-qc.")
    p_asm.add_argument("--pbx-annotation", default=None, help="Optional GTF/GFF3 annotation file for coordinate expressed-gene QC with --pbx-qc.")

    p_pbx = sub.add_parser("pbx-qc", help="Evaluate an assembled FASTA against a Panbiota .pbx single-cell atlas.")
    p_pbx.add_argument("assembly", help="Assembled contigs FASTA (.gz supported).")
    p_pbx.add_argument("pbx", help="Panbiota .pbx file path or HTTP(S) URL.")
    p_pbx.add_argument("--transcripts", default=None, help="Optional gene/transcript FASTA for canonical k-mer expressed-gene recovery.")
    p_pbx.add_argument("--annotation", default=None, help="Optional GTF/GFF3 annotation mapping gene_name/gene_id to contigs.")
    p_pbx.add_argument("--k", type=int, default=21, help="Canonical k-mer length for transcript matching (default: 21).")
    p_pbx.add_argument("--min-kmer-frac", type=float, default=0.5, help="Minimum transcript k-mer fraction to call a gene recovered (default: 0.5).")
    p_pbx.add_argument("--top-n", type=int, default=25, help="Number of top expressed genes to report (default: 25).")
    p_pbx.add_argument("--json", dest="out_json", default=None, help="Optional path to write the QC report JSON.")

    args = parser.parse_args(argv)

    if args.command == "assemble":
        stdout_mode = str(args.out) in ("-", "/dev/stdout")
        if args.pbx_qc and stdout_mode and not args.primary:
            print("--pbx-qc requires a file output path for --out or --primary (cannot read stdout FASTA)", file=sys.stderr)
            return 2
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
                checkpoint_dir=args.checkpoint_dir,
                haplotypes_dir=args.haplotypes_dir,
                external_mem=args.external_mem,
                out_gfa=args.gfa,
                out_gfa_noseq=args.gfa_noseq,
                out_gfa_hap1=args.gfa_hap1,
                out_gfa_hap2=args.gfa_hap2,
                quiet=args.quiet,
                out_stats=args.stats,
                out_unphased_joins=args.unphased_joins,
                threads=args.threads,
            )
        except (RuntimeError, FileNotFoundError, ValueError) as exc:
            print(str(exc), file=sys.stderr)
            return 2
        payload = {
            "fasta": str(res.fasta_path),
            "primary_fasta": str(res.primary_fasta_path) if res.primary_fasta_path else None,
            "hap1_fasta": str(res.hap1_fasta_path) if res.hap1_fasta_path else None,
            "hap2_fasta": str(res.hap2_fasta_path) if res.hap2_fasta_path else None,
            "gfa": str(res.gfa_path) if res.gfa_path else None,
            "gfa_noseq": str(res.gfa_noseq_path) if res.gfa_noseq_path else None,
            "gfa_hap1": str(res.gfa_hap1_path) if res.gfa_hap1_path else None,
            "gfa_hap2": str(res.gfa_hap2_path) if res.gfa_hap2_path else None,
            "unphased_joins": str(res.unphased_joins_path) if res.unphased_joins_path else None,
            "haplotypes_dir": str(res.haplotypes_dir) if res.haplotypes_dir else None,
            "haplotype_paths": [str(p) for p in res.haplotype_paths],
            "checkpoint_dir": str(res.checkpoint_dir) if res.checkpoint_dir else None,
            "inferred_ploidy": res.inferred_ploidy,
            "trio_mode": res.trio_mode,
            "n_contigs": res.n_contigs,
            "total_bp": res.total_bp,
            "n50": res.n50,
            "n_circular": res.n_circular,
            "regimes_detected": res.regimes_detected,
            "mode": res.mode,
            "elapsed_s": res.elapsed_s,
        }
        if args.pbx_qc:
            if stdout_mode and not res.primary_fasta_path:
                print("--pbx-qc requires a file output path for --out or --primary (cannot read stdout FASTA)", file=sys.stderr)
                return 2
            qc_fa = res.primary_fasta_path or res.fasta_path
            try:
                payload["pbx_qc"] = evaluate_assembly_against_pbx(
                    qc_fa,
                    args.pbx_qc,
                    transcripts_fasta=args.pbx_transcripts,
                    annotation_gtf=args.pbx_annotation,
                )
            except (PbxError, FileNotFoundError, ValueError, OSError) as exc:
                print(str(exc), file=sys.stderr)
                return 2
        print(json.dumps(payload, indent=2), file=(sys.stderr if stdout_mode else sys.stdout))
        return 0

    if args.command == "pbx-qc":
        try:
            rep = evaluate_assembly_against_pbx(
                args.assembly,
                args.pbx,
                transcripts_fasta=args.transcripts,
                annotation_gtf=args.annotation,
                k=args.k,
                min_kmer_frac=args.min_kmer_frac,
                top_n=args.top_n,
            )
        except (PbxError, FileNotFoundError, ValueError, OSError) as exc:
            print(str(exc), file=sys.stderr)
            return 2
        txt = json.dumps(rep, indent=2)
        if args.out_json:
            with open(args.out_json, "w", encoding="utf-8") as fh:
                fh.write(txt + "\n")
        print(txt)
        return 0

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
