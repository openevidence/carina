"""CARINA: Zero-tuning, haplotype-resolved de novo genome assembler."""

from carina.assembler import AssemblyResult, CarinaAssembler, assemble, find_or_build_core
from carina.gpu_bethe import bethe_hessian_spectral_rank, bethe_hessian_spectral_rank_batch

__version__ = "1.0.0"
__all__ = [
    "__version__",
    "AssemblyResult",
    "CarinaAssembler",
    "assemble",
    "find_or_build_core",
    "bethe_hessian_spectral_rank",
    "bethe_hessian_spectral_rank_batch",
]
