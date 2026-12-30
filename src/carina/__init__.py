"""CARINA: Zero-tuning, haplotype-resolved de novo genome assembler."""

from carina.assembler import AssemblyResult, CarinaAssembler, assemble, find_or_build_core
from carina.gpu_bethe import bethe_hessian_spectral_rank, bethe_hessian_spectral_rank_batch
from carina.pbx_qc import (
    PbxError,
    PbxReader,
    evaluate_assembly_against_pbx,
    is_pbx_source,
    load_pbx,
    read_pbx_genes,
)

__version__ = "1.5.0"
__all__ = [
    "__version__",
    "AssemblyResult",
    "CarinaAssembler",
    "assemble",
    "find_or_build_core",
    "bethe_hessian_spectral_rank",
    "bethe_hessian_spectral_rank_batch",
    "PbxError",
    "PbxReader",
    "is_pbx_source",
    "load_pbx",
    "read_pbx_genes",
    "evaluate_assembly_against_pbx",
]
