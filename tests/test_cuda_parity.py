"""Verify optional CUDA tiled dyadic IIR matches CPU reference to floating-point precision."""
import numpy as np
import pytest

from scansion.cuda_accel import (
    compute_tiled_iir_cpu_reference,
    compute_tiled_iir_cuda,
    cuda_available,
)


@pytest.mark.skipif(not cuda_available(), reason="CUDA GPU not available")
def test_cuda_iir_matches_cpu_reference():
    rng = np.random.default_rng(2026)
    L = 65_536
    seq = rng.integers(0, 4, size=L, dtype=np.uint8)
    rna = rng.exponential(scale=5.0, size=L).astype(np.float32)
    positions = np.sort(rng.choice(L, size=2048, replace=False))

    # 1. Exact single-tile parity (matches exact causal/anti-causal recurrence to < 1e-5!)
    cpu_feats = compute_tiled_iir_cpu_reference(seq, positions, rna_cov=rna)
    gpu_exact = compute_tiled_iir_cuda(seq, positions, rna_cov=rna, tile_size=L, apron=0)
    max_diff_exact = float(np.max(np.abs(cpu_feats - gpu_exact)))
    assert max_diff_exact < 1e-5, f"CUDA vs CPU exact IIR max_diff={max_diff_exact}"

    # 2. Multi-tile parity with 32 kb (> 5 * tau_max) warm-up apron
    gpu_tiled = compute_tiled_iir_cuda(seq, positions, rna_cov=rna, tile_size=32768, apron=32768)
    max_diff_tiled = float(np.max(np.abs(cpu_feats - gpu_tiled)))
    assert max_diff_tiled < 1e-5, f"CUDA 32kb-apron tiled IIR max_diff={max_diff_tiled}"
