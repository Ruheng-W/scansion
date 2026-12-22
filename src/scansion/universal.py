"""SCANSION Universal Pretrained Model (--model universal) inference & symmetric Stage-3 calibration.

Design invariants:
  - Default `ab-initio` mode never imports this module and requires zero extra dependencies.
  - `--model universal` requires `onnxruntime` (or `onnxruntime-gpu`) and fails loudly with an
    actionable install command if unavailable (never silently falls back to `ab-initio`).
  - Verifies SHA-256 of the bundled 1.54 MB INT8 ONNX weights on every load.
  - Streams input FASTA contigs lazily from an indexed raw-bytes reader on 64-kb tiles
    (CORE=40,960, MARGIN=12,288, 1.60x overlap) with `intra_op_num_threads=1` tile-parallel
    execution for exact `1t == Nt` bit-determinism and bounded per-contig RAM.
  - Encodes `U`/`u` identically to `T` and matches `scansion-core`'s FASTA parser (bare `>`,
    headerless sequences, CR/LF endings, and 1-to-1 non-ASCII-to-N mapping) with length assertions.
  - Gates every neural potential (`w_donor`, `w_acceptor`, `w_start`, and body `l_cds`) by a 2-fold out-of-fold
    BIC likelihood test against the base model's own predictions/covariates (controlling for local
    GC on the body gate so constant, white-noise, smooth AR(1), sign-flipped, and frame-rotated body tracks abstain).
  - Estimates lag-3 codon AR(1) correlation length `tau_ar1` via exact 1-pass streaming float64
    sufficient statistics over all non-N bases on both strands of first-pass EM gene intervals (zero prefix
    sample cap, 192 bytes of accumulator state).
  - Runs the exact same ONNX model symmetrically on BOTH the canonicalized genome AND its Stage-3
    dinucleotide-shuffled decoys before applying the score cutoff (note: because the universal
    model strongly rejects dinucleotide-shuffled DNA, the fixed 2.5-nat score floor plus
    `coding_nats >= 4.0` is typically the operative cutoff in universal mode).
"""

from __future__ import annotations

import hashlib
import json
import math
import os
import struct
import shutil
import subprocess
import tempfile
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from typing import Callable, Dict, List, Optional, Tuple

import numpy as np

LUT_FWD = np.full(256, 4, dtype=np.uint8)
for _ch, _v in (
    (b"A", 0), (b"a", 0),
    (b"C", 1), (b"c", 1),
    (b"G", 2), (b"g", 2),
    (b"T", 3), (b"t", 3),
    (b"U", 3), (b"u", 3),
):
    LUT_FWD[_ch[0]] = _v
LUT_RC = np.array([3, 2, 1, 0, 4], dtype=np.uint8)
OH_LUT = np.eye(5, dtype=np.float32)[:, :4]


def _load_onnxruntime():
    try:
        import onnxruntime as ort
        return ort
    except ImportError as exc:
        raise ImportError(
            "SCANSION universal mode requires `onnxruntime` (or `onnxruntime-gpu`). "
            "Install it with `pip install onnxruntime` (or pass `--model ab-initio` for the training-free fallback)."
        ) from exc


def _load_bundled_model(model_path: Optional[Path] = None) -> Tuple[Path, dict]:
    models_dir = Path(__file__).resolve().parent / "models"
    meta_path = models_dir / "universal_v1_meta.json"
    meta = json.loads(meta_path.read_text(encoding="utf-8"))
    if model_path is not None:
        mp = Path(model_path)
        if not mp.is_file():
            raise FileNotFoundError(f"Custom universal ONNX model not found: {mp}")
        return mp, meta
    mp = models_dir / meta["filename"]
    if not mp.is_file():
        raise FileNotFoundError(f"Bundled universal ONNX model missing: {mp}")
    digest = hashlib.sha256(mp.read_bytes()).hexdigest()
    if digest != meta["sha256"]:
        raise RuntimeError(
            f"Bundled universal ONNX SHA-256 mismatch: expected {meta['sha256']}, got {digest}"
        )
    return mp, meta


def _fit_logistic_1d(
    x: np.ndarray,
    y: np.ndarray,
    *,
    b1_lo: float = 0.0,
    b1_hi: float = 5.0,
    l2: float = 1e-4,
    n_iter: int = 24,
) -> Tuple[float, float]:
    """Pure-NumPy damped Newton-Raphson 1D logistic regression with bounded slope [b1_lo, b1_hi]."""
    p0 = float(np.clip(np.mean(y), 1e-5, 1.0 - 1e-5))
    b0 = math.log(p0 / (1.0 - p0))
    b1 = 0.0 if b1_lo < 0.0 else 0.5
    n = float(len(y))

    def _loss(a0: float, a1: float) -> float:
        z = np.clip(a0 + a1 * x, -30.0, 30.0)
        return float(np.mean(np.logaddexp(0.0, z) - y * z)) + l2 * a1 * a1

    cur_l = _loss(b0, b1)
    for _ in range(n_iter):
        z = np.clip(b0 + b1 * x, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        w = np.maximum(p * (1.0 - p), 1e-9)
        r = p - y
        g0 = float(np.sum(r)) / n
        g1 = float(np.sum(r * x)) / n + 2.0 * l2 * b1
        h00 = float(np.sum(w)) / n + 1e-8
        h01 = float(np.sum(w * x)) / n
        h11 = float(np.sum(w * x * x)) / n + 2.0 * l2 + 1e-8
        det = h00 * h11 - h01 * h01
        if det <= 1e-15:
            break
        d0 = (h11 * g0 - h01 * g1) / det
        d1 = (-h01 * g0 + h00 * g1) / det
        step_sz = 1.0
        accepted = False
        for _ in range(8):
            nb0 = float(np.clip(b0 - step_sz * d0, -20.0, 20.0))
            nb1 = float(np.clip(b1 - step_sz * d1, b1_lo, b1_hi))
            nl = _loss(nb0, nb1)
            if nl <= cur_l + 1e-12:
                if abs(nb0 - b0) + abs(nb1 - b1) < 1e-6:
                    b0, b1 = nb0, nb1
                    return b0, b1
                b0, b1, cur_l = nb0, nb1, nl
                accepted = True
                break
            step_sz *= 0.5
        if not accepted:
            break
    return b0, b1


def _fit_logistic_2d(
    x1: np.ndarray,
    x2: np.ndarray,
    y: np.ndarray,
    *,
    b1_lo: float = 0.0,
    b1_hi: float = 5.0,
    b2_lo: float = 0.0,
    b2_hi: float = 5.0,
    l2: float = 1e-4,
    n_iter: int = 30,
) -> Tuple[float, float, float]:
    """Pure-NumPy backtracking damped Newton-Raphson 2D logistic regression with active-set boundary check."""
    p0 = float(np.clip(np.mean(y), 1e-5, 1.0 - 1e-5))
    th = np.array([math.log(p0 / (1.0 - p0)), 0.0 if b1_lo < 0.0 else 0.5, 0.5], dtype=np.float64)
    n = float(len(y))

    def _loss(a0: float, a1: float, a2: float) -> float:
        z = np.clip(a0 + a1 * x1 + a2 * x2, -30.0, 30.0)
        return float(np.mean(np.logaddexp(0.0, z) - y * z)) + l2 * (a1 * a1 + a2 * a2)

    cur_l = _loss(th[0], th[1], th[2])
    for _ in range(n_iter):
        z = np.clip(th[0] + th[1] * x1 + th[2] * x2, -30.0, 30.0)
        p = 1.0 / (1.0 + np.exp(-z))
        w = np.maximum(p * (1.0 - p), 1e-9)
        r = p - y
        g = np.array([
            float(np.sum(r)) / n,
            float(np.sum(r * x1)) / n + 2.0 * l2 * th[1],
            float(np.sum(r * x2)) / n + 2.0 * l2 * th[2],
        ], dtype=np.float64)
        h00 = float(np.sum(w)) / n + 1e-8
        h01 = float(np.sum(w * x1)) / n
        h02 = float(np.sum(w * x2)) / n
        h11 = float(np.sum(w * x1 * x1)) / n + 2.0 * l2 + 1e-8
        h12 = float(np.sum(w * x1 * x2)) / n
        h22 = float(np.sum(w * x2 * x2)) / n + 2.0 * l2 + 1e-8
        H = np.array([[h00, h01, h02], [h01, h11, h12], [h02, h12, h22]], dtype=np.float64)
        try:
            step = np.linalg.solve(H, g)
        except np.linalg.LinAlgError:
            break
        step_sz = 1.0
        accepted = False
        for _ in range(8):
            nt0 = float(np.clip(th[0] - step_sz * step[0], -20.0, 20.0))
            nt1 = float(np.clip(th[1] - step_sz * step[1], b1_lo, b1_hi))
            nt2 = float(np.clip(th[2] - step_sz * step[2], b2_lo, b2_hi))
            nl = _loss(nt0, nt1, nt2)
            if nl <= cur_l + 1e-12:
                delta = abs(nt0 - th[0]) + abs(nt1 - th[1]) + abs(nt2 - th[2])
                th[0], th[1], th[2] = nt0, nt1, nt2
                cur_l = nl
                accepted = True
                if delta < 1e-6:
                    break
                break
            step_sz *= 0.5
        if not accepted:
            break
    # Active-set boundary check: if b2 hit its lower bound 0, compare against exact 1D MLE on x1!
    if th[2] <= b2_lo + 1e-7:
        b0_1d, b1_1d = _fit_logistic_1d(x1, y, b1_lo=b1_lo, b1_hi=b1_hi, l2=l2)
        if _loss(b0_1d, b1_1d, 0.0) <= cur_l + 1e-12:
            return b0_1d, b1_1d, 0.0
    return float(th[0]), float(th[1]), float(th[2])


def _fit_2fold_oof_weight(fd: Dict[int, List[List[np.ndarray]]]) -> Tuple[float, float]:
    """Two-fold OOF BIC-gated convex blending weight w in [0, 1] (0.0 if delta-LL <= 0.5*log(n_pos))."""
    if not fd[0][0] or not fd[1][0]:
        return 0.0, 0.0
    dll = 0.0
    npos = 0
    weights: List[float] = []
    for tr, va in ((0, 1), (1, 0)):
        x1t = np.concatenate(fd[tr][0]); x2t = np.concatenate(fd[tr][1]); yt = np.concatenate(fd[tr][2])
        x1v = np.concatenate(fd[va][0]); x2v = np.concatenate(fd[va][1]); yv = np.concatenate(fd[va][2])
        if float(np.sum(yt)) < 10.0 or float(np.sum(yv)) < 5.0:
            continue
        b0, b1 = _fit_logistic_1d(x1t, yt)
        t0, t1, t2 = _fit_logistic_2d(x1t, x2t, yt)
        z1 = np.clip(b0 + b1 * x1v, -30.0, 30.0)
        z2 = np.clip(t0 + t1 * x1v + t2 * x2v, -30.0, 30.0)
        ll1 = -float(np.sum(np.logaddexp(0.0, z1) - yv * z1))
        ll2 = -float(np.sum(np.logaddexp(0.0, z2) - yv * z2))
        dll += (ll2 - ll1)
        npos += int(np.sum(yv))
        if t1 + t2 > 1e-6:
            weights.append(t2 / (t1 + t2))
    bic_bar = 0.5 * math.log(max(2, npos))
    if dll > bic_bar and weights:
        return round(float(np.mean(weights)), 4), round(dll, 2)
    return 0.0, round(dll, 2)


def _fit_2fold_oof_info_share(fd: Dict[int, List[List[np.ndarray]]]) -> float:
    """Dimensionless, collinearity-free 2-fold OOF information share: dll_net / (dll_base + dll_net)."""
    if not fd[0][0] or not fd[1][0]:
        return 0.0
    x1 = [np.concatenate(fd[f][0]) for f in (0, 1)]
    x2 = [np.concatenate(fd[f][1]) for f in (0, 1)]
    ys = [np.concatenate(fd[f][2]) for f in (0, 1)]
    if any(len(y) < 12 or float(y.sum()) < 3.0 or float((1.0 - y).sum()) < 3.0 for y in ys):
        return 0.0
    s1 = float(np.std(np.concatenate(x1)))
    s2 = float(np.std(np.concatenate(x2)))
    if s1 <= 1e-6 or s2 <= 1e-6:
        return 0.0
    dll_b = 0.0
    dll_n = 0.0
    for tr, va in ((0, 1), (1, 0)):
        yt, yv = ys[tr], ys[va]
        p0 = float(np.clip(yt.mean(), 1e-6, 1.0 - 1e-6))
        ll0 = float(np.sum(yv * np.log(p0) + (1.0 - yv) * np.log(1.0 - p0)))

        b0, b1 = _fit_logistic_1d(x1[tr] / s1, yt, b1_lo=0.0, b1_hi=10.0)
        zb = np.clip(b0 + b1 * (x1[va] / s1), -30.0, 30.0)
        llb = float(np.sum(yv * zb - np.logaddexp(0.0, zb)))
        dll_b += max(0.0, llb - ll0)

        n0, n1 = _fit_logistic_1d(x2[tr] / s2, yt, b1_lo=0.0, b1_hi=10.0)
        zn = np.clip(n0 + n1 * (x2[va] / s2), -30.0, 30.0)
        lln = float(np.sum(yv * zn - np.logaddexp(0.0, zn)))
        dll_n += max(0.0, lln - ll0)

    if dll_n <= 0.0:
        return 0.0
    return round(float(np.clip(dll_n / (dll_b + dll_n), 0.0, 1.0)), 4)


def _fit_2fold_oof_body_gate(fd_body: Dict[int, List[List[np.ndarray]]]) -> Tuple[bool, float]:
    """Two-fold OOF BIC agreement gate for neural CDS body vs base local-GC covariate.

    Compares held-out Bernoulli log-likelihood of `y_EM ~ gc_local + s_cds` (slope b_cds >= 0)
    against `y_EM ~ gc_local` alone across spatial halves. Rejects constant, white-noise,
    smooth AR(1) noise, sign-flipped, and frame-rotated body tracks cleanly.
    """
    if not fd_body[0][0] or not fd_body[1][0]:
        return False, 0.0
    dll = 0.0
    npos = 0
    slopes: List[float] = []
    for tr, va in ((0, 1), (1, 0)):
        gct = np.concatenate(fd_body[tr][0]); sct = np.concatenate(fd_body[tr][1]); yt = np.concatenate(fd_body[tr][2])
        gcv = np.concatenate(fd_body[va][0]); scv = np.concatenate(fd_body[va][1]); yv = np.concatenate(fd_body[va][2])
        if float(np.sum(yt)) < 25.0 or float(np.sum(yv)) < 10.0:
            continue
        gm, gs = float(np.mean(gct)), max(1e-6, float(np.std(gct)))
        sm, ss = float(np.mean(sct)), max(1e-6, float(np.std(sct)))
        if float(np.std(sct)) < 1e-6:
            return False, 0.0
        gct_z = (gct - gm) / gs; gcv_z = (gcv - gm) / gs
        sct_z = (sct - sm) / ss; scv_z = (scv - sm) / ss
        b0, b1 = _fit_logistic_1d(gct_z, yt, b1_lo=-20.0, b1_hi=20.0)
        t0, t1, t2 = _fit_logistic_2d(gct_z, sct_z, yt, b1_lo=-20.0, b1_hi=20.0, b2_lo=0.0, b2_hi=5.0)
        z1 = np.clip(b0 + b1 * gcv_z, -30.0, 30.0)
        z2 = np.clip(t0 + t1 * gcv_z + t2 * scv_z, -30.0, 30.0)
        ll1 = -float(np.sum(np.logaddexp(0.0, z1) - yv * z1))
        ll2 = -float(np.sum(np.logaddexp(0.0, z2) - yv * z2))
        dll += (ll2 - ll1)
        npos += int(np.sum(yv))
        slopes.append(t2)
    bic_bar = 0.5 * math.log(max(2, npos))
    ok = (dll > bic_bar) and bool(slopes) and (min(slopes) > 1e-4)
    return ok, round(dll, 2)


class _StreamingLag3Stats:
    """Exact 1-pass streaming float64 sufficient statistics for piecewise-centered lag-3 AR(1) tau.

    Maintains 4 state-pair buckets (a, b) in {(0,0),(0,1),(1,0),(1,1)} where state = (s > 0).
    Uses 192 bytes of memory regardless of genome size (3.1 Gb+) and reproduces the exact
    whole-genome piecewise-centered lag-3 Pearson correlation r_3 to machine precision.
    """

    def __init__(self) -> None:
        self.n_state = np.zeros(2, dtype=np.float64)
        self.s_state = np.zeros(2, dtype=np.float64)
        self.n_ab = np.zeros(4, dtype=np.float64)
        self.sx_ab = np.zeros(4, dtype=np.float64)
        self.sx2_ab = np.zeros(4, dtype=np.float64)
        self.sy_ab = np.zeros(4, dtype=np.float64)
        self.sy2_ab = np.zeros(4, dtype=np.float64)
        self.sxy_ab = np.zeros(4, dtype=np.float64)

    def update(self, s: np.ndarray, valid_mask: np.ndarray) -> None:
        if len(s) < 4:
            return
        pos_all = s > 0.0
        for st_val, m_st in ((0, valid_mask & (~pos_all)), (1, valid_mask & pos_all)):
            cnt = int(np.sum(m_st))
            if cnt > 0:
                self.n_state[st_val] += float(cnt)
                self.s_state[st_val] += float(np.sum(s[m_st], dtype=np.float64))
        pm = valid_mask[:-3] & valid_mask[3:]
        if not np.any(pm):
            return
        x = s[:-3][pm].astype(np.float64, copy=False)
        y = s[3:][pm].astype(np.float64, copy=False)
        a = (x > 0.0).astype(np.int8)
        b = (y > 0.0).astype(np.int8)
        code = a * 2 + b
        for c in range(4):
            mc = code == c
            cnt = int(np.sum(mc))
            if cnt == 0:
                continue
            xc = x[mc]; yc = y[mc]
            self.n_ab[c] += float(cnt)
            self.sx_ab[c] += float(np.sum(xc))
            self.sx2_ab[c] += float(np.dot(xc, xc))
            self.sy_ab[c] += float(np.sum(yc))
            self.sy2_ab[c] += float(np.dot(yc, yc))
            self.sxy_ab[c] += float(np.dot(xc, yc))

    def compute_tau_ar1(self) -> float:
        total_pairs = float(np.sum(self.n_ab))
        if total_pairs < 512.0:
            return 0.0
        mu = np.array([
            (self.s_state[0] / self.n_state[0]) if self.n_state[0] > 0.0 else 0.0,
            (self.s_state[1] / self.n_state[1]) if self.n_state[1] > 0.0 else 0.0,
        ], dtype=np.float64)
        cov = 0.0
        vx = 0.0
        vy = 0.0
        for c in range(4):
            n_c = self.n_ab[c]
            if n_c <= 0.0:
                continue
            ma = mu[c >> 1]
            mb = mu[c & 1]
            cov += self.sxy_ab[c] - mb * self.sx_ab[c] - ma * self.sy_ab[c] + n_c * ma * mb
            vx += self.sx2_ab[c] - 2.0 * ma * self.sx_ab[c] + n_c * ma * ma
            vy += self.sy2_ab[c] - 2.0 * mb * self.sy_ab[c] + n_c * mb * mb
        denom = math.sqrt(max(0.0, vx) * max(0.0, vy))
        if denom < 1e-9:
            return 0.0
        r3 = max(0.0, min(0.995, cov / denom))
        return float(round(max(1.0, 3.0 * (1.0 + r3) / max(0.005, 1.0 - r3)), 2))


class _IndexedFasta:
    """Raw-bytes FASTA reader with byte-for-byte parity with `main.cpp:read_fasta()`.

    Handles LF, CRLF, classic Mac lone-CR, bare `>` headers (`contig_N`), headerless leading
    sequences (`contig_1`), and 1-to-1 non-ASCII-to-N mapping without holding the full genome
    in RAM. Each contig is read and encoded on demand by its original index.
    """

    def __init__(self, fa_path: Path) -> None:
        self.path = fa_path
        self.spans: List[Tuple[str, int, int]] = []
        cur_name: Optional[str] = None
        cur_start: Optional[int] = None
        pos = 0
        line_buf = bytearray()
        line_start = 0

        def _flush(end_pos: int) -> None:
            nonlocal cur_name, cur_start
            if cur_name is not None:
                self.spans.append((cur_name, cur_start if cur_start is not None else end_pos, end_pos))
                cur_name = None
                cur_start = None

        def _process_line(lstart: int, lend: int) -> None:
            nonlocal cur_name, cur_start
            if not line_buf:
                return
            if line_buf[0] == 62:
                _flush(lstart)
                body = bytes(line_buf[1:]).lstrip(b" \t")
                parts_h = body.split(None, 1)
                tok = parts_h[0].decode("latin-1") if parts_h else f"contig_{len(self.spans) + 1}"
                cur_name = tok
                cur_start = lend
            else:
                if line_buf.strip(b" \t\x0b\x0c"):
                    if cur_name is None:
                        cur_name = "contig_1"
                        cur_start = lstart

        with open(fa_path, "rb") as fh:
            while True:
                chunk = fh.read(1 << 20)
                if not chunk:
                    break
                i = 0
                clen = len(chunk)
                while i < clen:
                    b = chunk[i]
                    if b == 10 or b == 13:
                        _process_line(line_start, pos + i + 1)
                        line_buf.clear()
                        line_start = pos + i + 1
                    else:
                        line_buf.append(b)
                    i += 1
                pos += clen
        if line_buf:
            _process_line(line_start, pos)
        _flush(pos)

    def __len__(self) -> int:
        return len(self.spans)

    def read_encoded(self, idx: int) -> Tuple[str, np.ndarray]:
        name, s_off, e_off = self.spans[idx]
        if e_off <= s_off:
            return name, np.zeros(0, dtype=np.uint8)
        parts: List[bytes] = []
        with open(self.path, "rb") as fh:
            fh.seek(s_off)
            raw = fh.read(e_off - s_off)
        raw_norm = raw.replace(bytes([13]), bytes([10]))
        for ln in raw_norm.split(bytes([10])):
            s = ln.strip(bytes([32, 9, 11, 12]))
            if s:
                parts.append(s)
        if not parts:
            return name, np.zeros(0, dtype=np.uint8)
        joined = b"".join(parts)
        return name, LUT_FWD[np.frombuffer(joined, dtype=np.uint8)].copy()


class _IndexedSiteBin:
    """File-offset-indexed base_sites.bin reader (<1 MB RAM even on 3.1 Gb human genome)."""

    def __init__(self, path: Path) -> None:
        self.path = path
        self.idx: Dict[str, Tuple[int, int]] = {}
        if path.is_file() and path.stat().st_size >= 4:
            with open(path, "rb") as fh:
                nb = struct.unpack("<I", fh.read(4))[0]
                for _ in range(nb):
                    kl = struct.unpack("<I", fh.read(4))[0]
                    k = fh.read(kl).decode("ascii")
                    ne = struct.unpack("<I", fh.read(4))[0]
                    off = fh.tell()
                    self.idx[k] = (off, ne)
                    fh.seek(off + ne * 8)

    def __contains__(self, k: str) -> bool:
        return k in self.idx

    def __getitem__(self, k: str) -> Tuple[np.ndarray, np.ndarray]:
        off, ne = self.idx[k]
        if ne == 0:
            return np.zeros(0, dtype=np.uint32), np.zeros(0, dtype=np.float32)
        dt = np.dtype([("pos", "<u4"), ("sc", "<f4")])
        with open(self.path, "rb") as fh:
            fh.seek(off)
            arr = np.frombuffer(fh.read(ne * 8), dtype=dt)
            return arr["pos"].copy(), arr["sc"].copy()


def _compute_local_gc101_at(arr: np.ndarray, positions: np.ndarray) -> np.ndarray:
    """Exact 101-bp centered local GC fraction evaluated strictly at `positions` (O(|positions|) RAM, 0 MB full-contig buffers!)."""
    L = len(arr)
    out = np.empty(len(positions), dtype=np.float64)
    for i, p in enumerate(positions):
        lo = max(0, int(p) - 50)
        hi = min(L, int(p) + 51)
        win = arr[lo:hi]
        acgt = int(np.sum(win < 4))
        gc = int(np.sum((win == 1) | (win == 2)))
        out[i] = float(gc) / float(max(1, acgt))
    return out


def _score_batch_strands_onnx(
    sess,
    items: List[np.ndarray],
    tile_len: int,
    core_len: int,
    margin_len: int,
    q_scale: float,
    ls_site: List[float],
    pool: Optional[ThreadPoolExecutor],
    scorer_override: Optional[Callable[[np.ndarray, int], np.ndarray]] = None,
) -> List[Tuple[Tuple[np.ndarray, np.ndarray, np.ndarray], Dict[str, Tuple[np.ndarray, np.ndarray]]]]:
    """Score a bounded batch of strands in 64-tile chunks across ONE tile-level ThreadPoolExecutor (exact 1t == Nt)."""
    flat_tasks: List[Tuple[int, int]] = []
    for idx, arr in enumerate(items):
        for off in range(0, len(arr), core_len):
            flat_tasks.append((idx, off))

    def _run_one(task: Tuple[int, int]) -> Tuple[int, int, np.ndarray]:
        idx, off = task
        arr = items[idx]
        L = len(arr)
        t0 = off - margin_len
        t1 = t0 + tile_len
        s0 = max(0, t0)
        s1 = min(L, t1)
        x = np.full(tile_len, 4, dtype=np.uint8)
        if s1 > s0:
            x[s0 - t0 : s0 - t0 + (s1 - s0)] = arr[s0:s1]
        if scorer_override is not None:
            return idx, off, scorer_override(x, off)[:, margin_len : margin_len + core_len]
        oh = OH_LUT[x].T[None]
        lg = sess.run(None, {"dna_oh": oh})[0][0, :, margin_len : margin_len + core_len]
        return idx, off, lg

    bufs = [
        (np.zeros(len(a), dtype=np.int8), np.zeros(len(a), dtype=np.int8), np.zeros(len(a), dtype=np.int8))
        for a in items
    ]
    dp_l: List[List[np.ndarray]] = [[] for _ in items]; ds_l: List[List[np.ndarray]] = [[] for _ in items]
    ap_l: List[List[np.ndarray]] = [[] for _ in items]; as_l: List[List[np.ndarray]] = [[] for _ in items]
    sp_l: List[List[np.ndarray]] = [[] for _ in items]; ss_l: List[List[np.ndarray]] = [[] for _ in items]

    for c0 in range(0, len(flat_tasks), 64):
        sub_tasks = flat_tasks[c0 : c0 + 64]
        if pool is not None and len(sub_tasks) > 1 and scorer_override is None:
            chunk_outs = list(pool.map(_run_one, sub_tasks))
        else:
            chunk_outs = [_run_one(tk) for tk in sub_tasks]
        for idx, off, lg in chunk_outs:
            arr = items[idx]; L = len(arr); clen = min(core_len, L - off)
            bf0, bf1, bf2 = bufs[idx]
            non_cds_l = np.logaddexp(lg[0, :clen], lg[4, :clen])
            bf0[off : off + clen] = np.clip(np.round((lg[1, :clen] - non_cds_l) * q_scale), -127, 127).astype(np.int8)
            bf1[off : off + clen] = np.clip(np.round((lg[2, :clen] - non_cds_l) * q_scale), -127, 127).astype(np.int8)
            bf2[off : off + clen] = np.clip(np.round((lg[3, :clen] - non_cds_l) * q_scale), -127, 127).astype(np.int8)
            sub = arr[off : min(L, off + clen + 2)]
            if len(sub) < 3:
                continue
            n0 = min(clen, len(sub) - 2)
            b0, b1, b2 = sub[:n0], sub[1 : n0 + 1], sub[2 : n0 + 2]
            dm = np.flatnonzero((b0 == 2) & ((b1 == 3) | (b1 == 1)))
            if len(dm):
                dp_l[idx].append((off + dm).astype(np.uint32))
                ds_l[idx].append(np.clip(lg[5, dm] - ls_site[0], -15.0, 15.0).astype(np.float32))
            am = np.flatnonzero((b0 == 0) & (b1 == 2))
            if len(am):
                ap_l[idx].append((off + am).astype(np.uint32))
                as_l[idx].append(np.clip(lg[6, am] - ls_site[1], -15.0, 15.0).astype(np.float32))
            sm = np.flatnonzero(((b0 == 0) | (b0 == 2) | (b0 == 3)) & (b1 == 3) & (b2 == 2))
            if len(sm):
                sp_l[idx].append((off + sm).astype(np.uint32))
                ss_l[idx].append(np.clip(lg[7, sm] - ls_site[2], -15.0, 15.0).astype(np.float32))
        del chunk_outs

    empty_p = np.zeros(0, dtype=np.uint32)
    empty_s = np.zeros(0, dtype=np.float32)
    results = []
    for idx in range(len(items)):
        sites = {
            "D": (np.concatenate(dp_l[idx]), np.concatenate(ds_l[idx])) if dp_l[idx] else (empty_p, empty_s),
            "A": (np.concatenate(ap_l[idx]), np.concatenate(as_l[idx])) if ap_l[idx] else (empty_p, empty_s),
            "S": (np.concatenate(sp_l[idx]), np.concatenate(ss_l[idx])) if sp_l[idx] else (empty_p, empty_s),
        }
        results.append((bufs[idx], sites))
    return results


def run_universal_pipeline(
    core_bin: Path,
    in_fa: Path,
    gff_out: Path,
    diag_path: Path,
    base_cmd: List[str],
    threads: int,
    *,
    genetic_code: str | int = "auto",
    model_path: Optional[Path] = None,
    _scorer_override: Optional[Callable[[np.ndarray, int], np.ndarray]] = None,
) -> Dict[str, object]:
    """Execute the complete symmetric 3-step universal pipeline (plan -> ONNX score real + decoys -> apply)."""
    ort = _load_onnxruntime()
    mp, meta = _load_bundled_model(model_path)
    supported_gc = meta.get("supported_genetic_codes")
    if supported_gc is not None and str(genetic_code).strip().lower() != "auto":
        req_gc = int(genetic_code)
        if req_gc not in supported_gc:
            raise ValueError(
                f"{meta['model_id']} supports genetic codes {supported_gc} "
                f"(0 Table-6 genomes in training); requested genetic code {req_gc}. "
                f"Re-run with --model ab-initio (or --gcode 1 if mis-detected on non-ciliate DNA)."
            )
    tile_len = int(meta["tile_len"])
    core_len = int(meta["core_len"])
    margin_len = int(meta["margin_len"])
    q_scale = float(meta["quant_scale"])
    ls_site = [float(x) for x in meta["site_log_shifts"][:3]]
    n_workers = threads if threads > 0 else max(1, os.cpu_count() or 1)

    def _cmd_with_out(cmd_in: List[str], tmp_gff: Path, tmp_diag: Path) -> List[str]:
        out_c = list(cmd_in)
        for i in range(len(out_c) - 1):
            if out_c[i] == "-o":
                out_c[i + 1] = str(tmp_gff)
            elif out_c[i] == "--diag":
                out_c[i + 1] = str(tmp_diag)
        return out_c

    def _publish_outputs(src_gff: Path, src_diag: Path) -> None:
        if src_gff.is_file():
            shutil.copyfile(src_gff, gff_out)
        if src_diag.is_file():
            shutil.copyfile(src_diag, diag_path)

    with tempfile.TemporaryDirectory(prefix="scansion_univ_") as ud_str:
        ud = Path(ud_str)
        apply_gff = ud / "apply_out.gff3"
        apply_diag = ud / "apply_diag.json"
        hook_cmd = _cmd_with_out(base_cmd, apply_gff, apply_diag) + ["--universal-hook", str(ud)]
        hook_proc = subprocess.Popen(
            hook_cmd,
            stdin=subprocess.PIPE,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            text=True,
        )
        hook_done = False

        def _finish_hook(token: str) -> None:
            nonlocal hook_done
            if hook_done:
                return
            _out_r, err_t = hook_proc.communicate(input=token + "\n")
            hook_done = True
            if hook_proc.returncode != 0:
                raise RuntimeError(f"scansion-core (--universal-hook) exited with {hook_proc.returncode}:\n{err_t}")

        try:
            ready = False
            assert hook_proc.stdout is not None
            for ln in hook_proc.stdout:
                if ln.strip() == "UNIVERSAL_PLAN_READY":
                    ready = True
                    break
            if not ready:
                _out_r, err_t = hook_proc.communicate()
                hook_done = True
                if hook_proc.returncode != 0:
                    raise RuntimeError(f"scansion-core (--universal-hook) exited with {hook_proc.returncode}:\n{err_t}")
                _publish_outputs(apply_gff, apply_diag)
                return {
                    "model_mode": "universal",
                    "universal_abstained": True,
                    "universal_w_donor": 0.0,
                    "universal_w_acceptor": 0.0,
                    "universal_w_start": 0.0,
                    "universal_w_body": 0.0,
                    "universal_base_body_scale": 1.0,
                    "universal_l_cds": 0.0,
                    "universal_tau_ar1": 0.0,
                    "universal_body_oof_dll": 0.0,
                }

            cmeta_p = ud / "canon_meta.json"
            if not cmeta_p.is_file():
                _finish_hook("ABSTAIN")
                _publish_outputs(apply_gff, apply_diag)
                return {
                    "model_mode": "universal",
                    "universal_abstained": True,
                    "universal_w_donor": 0.0,
                    "universal_w_acceptor": 0.0,
                    "universal_w_start": 0.0,
                    "universal_w_body": 0.0,
                    "universal_base_body_scale": 1.0,
                    "universal_l_cds": 0.0,
                    "universal_tau_ar1": 0.0,
                    "universal_body_oof_dll": 0.0,
                }
            cmeta = json.loads(cmeta_p.read_text(encoding="utf-8"))
            gcode = int(cmeta["gcode"])
            supported_gc = meta.get("supported_genetic_codes")
            if supported_gc is not None and gcode not in supported_gc:
                _finish_hook("ABSTAIN")
                raise ValueError(
                    f"{meta['model_id']} supports genetic codes {supported_gc} "
                    f"(0 Table-6 genomes in training); detected genetic code {gcode}. "
                    f"Re-run with --model ab-initio (or --gcode 1 if mis-detected on non-ciliate DNA)."
                )
            splice_on = bool(cmeta["splicing_on"])
            has_coding = bool(cmeta["has_global_coding"])
            n_base_genes = int(cmeta["n_genes_final"])

            if not has_coding or n_base_genes == 0:
                _finish_hook("ABSTAIN")
                _publish_outputs(apply_gff, apply_diag)
                return {
                    "model_mode": "universal",
                    "universal_abstained": True,
                    "universal_w_donor": 0.0,
                    "universal_w_acceptor": 0.0,
                    "universal_w_start": 0.0,
                    "universal_w_body": 0.0,
                    "universal_base_body_scale": 1.0,
                    "universal_l_cds": 0.0,
                    "universal_tau_ar1": 0.0,
                    "universal_body_oof_dll": 0.0,
                }

            # Parse canonical EM genes for 2-fold OOF w_donor/w_acceptor, same-ORF w_start, 2-fold OOF body gate, and EM gene intervals!
            em_da: Dict[Tuple[int, str, str], set] = {}
            em_starts: Dict[Tuple[int, str], List[Tuple[int, int]]] = {}
            em_exons: Dict[Tuple[int, str], List[Tuple[int, int, int]]] = {}
            em_gene_spans_fwd: Dict[int, List[Tuple[int, int]]] = {}
            genes_tsv = ud / "canon_base_genes.tsv"
            ctgs_meta = cmeta["contigs"]
            if genes_tsv.is_file():
                for line in genes_tsv.read_text(encoding="utf-8").splitlines():
                    if not line:
                        continue
                    ci_s, st_ch, ex_s = line.split("\t")
                    ci = int(ci_s)
                    L = int(ctgs_meta[ci]["len"])
                    raw_ex = [(int(p.split("-")[0]), int(p.split("-")[1])) for p in ex_s.split(",")]
                    em_gene_spans_fwd.setdefault(ci, []).append((raw_ex[0][0], raw_ex[-1][1]))
                    se = raw_ex if st_ch == "+" else [(L - e, L - s) for s, e in reversed(raw_ex)]
                    em_starts.setdefault((ci, st_ch), []).append((se[0][0], se[0][1]))
                    # Track cumulative CDS offset so each exon knows exact reading-frame phase at its start!
                    cum_cds = 0
                    for es, ee in se:
                        em_exons.setdefault((ci, st_ch), []).append((es, ee, cum_cds % 3))
                        cum_cds += max(0, ee - es)
                    for i in range(len(se) - 1):
                        em_da.setdefault((ci, "D", st_ch), set()).add(se[i][1])
                        em_da.setdefault((ci, "A", st_ch), set()).add(se[i + 1][0] - 2)
            em_da_arr = {k: np.array(sorted(v), dtype=np.uint32) for k, v in em_da.items()}

            sess = None
            if _scorer_override is None:
                so = ort.SessionOptions()
                so.intra_op_num_threads = 1
                so.inter_op_num_threads = 1
                so.enable_cpu_mem_arena = False
                providers = (
                    ["CUDAExecutionProvider", "CPUExecutionProvider"]
                    if "CUDAExecutionProvider" in ort.get_available_providers()
                    else ["CPUExecutionProvider"]
                )
                sess = ort.InferenceSession(str(mp), sess_options=so, providers=providers)

            orig_fa = _IndexedFasta(in_fa)
            if len(orig_fa) != len(ctgs_meta):
                raise RuntimeError(
                    f"FASTA contig count mismatch between scansion-core ({len(ctgs_meta)}) and universal reader ({len(orig_fa)})"
                )
            decoy_fa_path = ud / "decoy_slices.fa"
            decoy_fa = _IndexedFasta(decoy_fa_path) if decoy_fa_path.is_file() else None

            bt = _IndexedSiteBin(ud / "base_sites.bin")
            bcal_by_cs: Dict[Tuple[int, int], List[Tuple[int, int, int, float]]] = {}
            bcal_p = ud / "base_body_cal.bin"
            if bcal_p.is_file():
                raw_bc = bcal_p.read_bytes()
                if len(raw_bc) >= 4:
                    nbc = struct.unpack("<I", raw_bc[:4])[0]
                    dt_bc = np.dtype([("ci","<u4"),("si","u1"),("fr","u1"),("y","u1"),("pad","u1"),("pos","<u4"),("base_llr","<f4")])
                    if len(raw_bc) >= 4 + nbc * dt_bc.itemsize:
                        arr_bc = np.frombuffer(raw_bc, dtype=dt_bc, count=nbc, offset=4)
                        for row in arr_bc:
                            bcal_by_cs.setdefault((int(row["ci"]), int(row["si"])), []).append(
                                (int(row["pos"]), int(row["fr"]), int(row["y"]), float(row["base_llr"]))
                            )
            fd_bcal: Dict[int, List[List[np.ndarray]]] = {0: [[], [], []], 1: [[], [], []]}
            fd_d: Dict[int, List[List[np.ndarray]]] = {0: [[], [], []], 1: [[], [], []]}
            fd_a: Dict[int, List[List[np.ndarray]]] = {0: [[], [], []], 1: [[], [], []]}
            fd_s: Dict[int, List[List[np.ndarray]]] = {0: [[], [], []], 1: [[], [], []]}
            fd_body: Dict[int, List[List[np.ndarray]]] = {0: [[], [], []], 1: [[], [], []]}
            lag3_stats = _StreamingLag3Stats()

            if gcode == 4:
                stops_set = {(3, 0, 0), (3, 0, 2)}
            elif gcode == 6:
                stops_set = {(3, 2, 0)}
            else:
                stops_set = {(3, 0, 0), (3, 0, 2), (3, 2, 0)}
            n_ctgs = len(ctgs_meta)

            dt_rec = np.dtype([("pos", "<u4"), ("sc", "<f4")])
            body_file = ud / "net_fbody.bin"
            sites_file = ud / "net_sites.bin"
            n_body_tracks = 0
            n_site_tracks = 0

            def _iter_real_batches():
                """Lazy per-contig batch generator — reads contigs from disk on demand and frees them after each batch."""
                cur_b: List[Tuple[int, int, str, np.ndarray]] = []
                cur_bp = 0
                for cm in ctgs_meta:
                    ci = int(cm["ci"])
                    orig_idx = int(cm["orig_idx"])
                    exp_len = int(cm["len"])
                    flipped = bool(cm["flipped"])
                    _, arr_orig = orig_fa.read_encoded(orig_idx)
                    if len(arr_orig) != exp_len:
                        raise RuntimeError(
                            f"Contig length mismatch at orig_idx={orig_idx}: scansion-core={exp_len}, universal={len(arr_orig)}"
                        )
                    if exp_len < 200:
                        continue
                    arr_can = LUT_RC[arr_orig[::-1]] if flipped else arr_orig
                    arr_rc = LUT_RC[arr_can[::-1]]
                    del arr_orig
                    for si, st_ch, arr_st in ((0, "+", arr_can), (1, "-", arr_rc)):
                        cur_b.append((ci, si, st_ch, arr_st))
                        cur_bp += exp_len
                        if cur_bp >= 4_000_000 or len(cur_b) >= max(32, 4 * n_workers):
                            yield cur_b
                            cur_b = []
                            cur_bp = 0
                if cur_b:
                    yield cur_b

            def _iter_decoy_batches():
                if decoy_fa is None:
                    return
                cur_db: List[Tuple[str, str, np.ndarray]] = []
                cur_dbp = 0
                for di in range(len(decoy_fa)):
                    d_name, arr_d = decoy_fa.read_encoded(di)
                    L_d = len(arr_d)
                    if L_d < 200:
                        continue
                    for st_ch, arr_st in (("+", arr_d), ("-", LUT_RC[arr_d[::-1]])):
                        cur_db.append((d_name, st_ch, arr_st))
                        cur_dbp += L_d
                        if cur_dbp >= 4_000_000 or len(cur_db) >= max(32, 4 * n_workers):
                            yield cur_db
                            cur_db = []
                            cur_dbp = 0
                if cur_db:
                    yield cur_db

            pool = ThreadPoolExecutor(max_workers=n_workers) if (n_workers > 1 and _scorer_override is None) else None
            try:
                with open(body_file, "wb") as bf_out, open(sites_file, "wb") as sf_out:
                    bf_out.write(struct.pack("<I", 0))
                    sf_out.write(struct.pack("<I", 0))

                    for batch in _iter_real_batches():
                        scored_b = _score_batch_strands_onnx(
                            sess, [x[3] for x in batch], tile_len, core_len, margin_len, q_scale, ls_site, pool,
                            scorer_override=_scorer_override,
                        )
                        for (ci, si, st_ch, arr_st), ((bf0, bf1, bf2), nt_st) in zip(batch, scored_b):
                            L = len(arr_st)
                            bk = f"C{ci}|{st_ch}".encode("ascii")
                            bf_out.write(struct.pack("<I", len(bk)))
                            bf_out.write(bk)
                            bf_out.write(struct.pack("<I", L))
                            bf_out.write(memoryview(bf0)); bf_out.write(memoryview(bf1)); bf_out.write(memoryview(bf2))
                            n_body_tracks += 1

                            # Always write explicit D/A/S track entries (even if empty) so C++ loud-missing-track check is exact!
                            for kc in ("D", "A", "S"):
                                pa, sa = nt_st[kc]
                                kb = f"C{ci}|{kc}{st_ch}".encode("ascii")
                                sf_out.write(struct.pack("<I", len(kb))); sf_out.write(kb)
                                sf_out.write(struct.pack("<I", len(pa)))
                                if len(pa) > 0:
                                    rec = np.empty(len(pa), dtype=dt_rec); rec["pos"] = pa; rec["sc"] = sa
                                    sf_out.write(memoryview(rec))
                                n_site_tracks += 1

                            # Exact 1-pass streaming lag-3 stats over BOTH + and - strands of merged EM gene intervals (invariant to min_lex flip!)
                            if ci in em_gene_spans_fwd:
                                raw_sp = em_gene_spans_fwd[ci] if si == 0 else [(L - ge, L - gs) for gs, ge in em_gene_spans_fwd[ci]]
                                spans_s = sorted((max(0, gs), min(L, ge)) for gs, ge in raw_sp if ge > gs)
                                merged: List[Tuple[int, int]] = []
                                for gs, ge in spans_s:
                                    if merged and gs <= merged[-1][1]:
                                        merged[-1] = (merged[-1][0], max(merged[-1][1], ge))
                                    else:
                                        merged.append((gs, ge))
                                for gs, ge in merged:
                                    if ge - gs < 4:
                                        continue
                                    seg = np.maximum(np.maximum(bf0[gs:ge], bf1[gs:ge]), bf2[gs:ge]).astype(np.float64) / q_scale
                                    lag3_stats.update(seg, arr_st[gs:ge] < 4)

                            bc_recs = bcal_by_cs.get((ci, si))
                            if bc_recs:
                                L_c = len(arr_st)
                                f_x1: List[List[float]] = [[], []]
                                f_x2: List[List[float]] = [[], []]
                                f_y:  List[List[float]] = [[], []]
                                for bpos, bfr, by, bllr in bc_recs:
                                    if bpos + 62 > L_c: continue
                                    n_sum = (
                                        float(np.sum(bf0[bpos + bfr : bpos + bfr + 60 : 3]))
                                        + float(np.sum(bf1[bpos + bfr + 1 : bpos + bfr + 60 : 3]))
                                        + float(np.sum(bf2[bpos + bfr + 2 : bpos + bfr + 60 : 3]))
                                    ) / q_scale
                                    fwd_mid = (L_c - 1 - (bpos + 30)) if si == 1 else (bpos + 30)
                                    fl = 0 if fwd_mid < (L_c // 2) else 1
                                    f_x1[fl].append(bllr); f_x2[fl].append(n_sum); f_y[fl].append(float(by))
                                for fl in (0, 1):
                                    if f_y[fl]:
                                        fd_bcal[fl][0].append(np.array(f_x1[fl], dtype=np.float64))
                                        fd_bcal[fl][1].append(np.array(f_x2[fl], dtype=np.float64))
                                        fd_bcal[fl][2].append(np.array(f_y[fl], dtype=np.float64))
                            # Accumulate 2-fold OOF body agreement samples (y_EM ~ gc_local + frame_specific_s_cds, O(sample) RAM!)
                            if (ci, st_ch) in em_exons:
                                ex_list = em_exons[(ci, st_ch)]
                                cds_mask = np.zeros(L, dtype=bool)
                                pos_idx: List[int] = []
                                pos_sc: List[float] = []
                                for es, ee, f_start in ex_list:
                                    e0 = max(0, es); e1 = min(L, ee)
                                    cds_mask[e0:e1] = True
                                    first_p = e0 + ((3 - f_start) % 3)
                                    for gp in range(first_p, e1 - 2, 15):
                                        if arr_st[gp] < 4:
                                            pos_idx.append(gp)
                                            pos_sc.append(float(bf0[gp]) / q_scale)
                                if pos_idx:
                                    pa = np.array(pos_idx, dtype=np.int64)
                                    psa = np.array(pos_sc, dtype=np.float64)
                                    if len(pa) > 6000:
                                        fwd_pa = pa if st_ch == "+" else (L - 1 - pa)
                                        h = ((np.minimum(fwd_pa, L - 1 - fwd_pa).astype(np.uint64) * 2654435761) >> 16) % max(1, len(pa) // 4000)
                                        km = h == 0
                                        if np.any(km):
                                            pa, psa = pa[km], psa[km]
                                    # Count non-coding non-N bases in 4-Mb chunks -> symmetric hash sample with 0 GB full-contig int64 arrays!
                                    n_neg_tot = 0
                                    for c0 in range(0, L, 4_000_000):
                                        c1 = min(L, c0 + 4_000_000)
                                        n_neg_tot += int(np.sum((~cds_mask[c0:c1]) & (arr_st[c0:c1] < 4)))
                                    if n_neg_tot >= 10:
                                        n_want = min(n_neg_tot, len(pa))
                                        mod = max(1, n_neg_tot // n_want)
                                        na_parts: List[np.ndarray] = []
                                        for c0 in range(0, L, 4_000_000):
                                            c1 = min(L, c0 + 4_000_000)
                                            loc_nc = np.flatnonzero((~cds_mask[c0:c1]) & (arr_st[c0:c1] < 4))
                                            if len(loc_nc) == 0:
                                                continue
                                            g_nc = loc_nc.astype(np.int64) + c0
                                            if mod > 1:
                                                fwd_nc = g_nc if st_ch == "+" else (L - 1 - g_nc)
                                                h = ((np.minimum(fwd_nc, L - 1 - fwd_nc).astype(np.uint64) * 2654435761) >> 16) % mod
                                                g_nc = g_nc[h == 0]
                                            if len(g_nc) > 0:
                                                na_parts.append(g_nc)
                                        na = np.concatenate(na_parts) if na_parts else np.zeros(0, dtype=np.int64)
                                        if len(na) >= 10:
                                            nsa = bf0[na].astype(np.float64) / q_scale
                                            wf1 = bf1[pa].astype(np.float64) / q_scale
                                            wf2 = bf2[pa].astype(np.float64) / q_scale
                                            gc_pa = _compute_local_gc101_at(arr_st, pa)
                                            gc_na = _compute_local_gc101_at(arr_st, na)
                                            p_all = np.concatenate([pa, pa, pa, na])
                                            gc_all = np.concatenate([gc_pa, gc_pa, gc_pa, gc_na])
                                            sc_all = np.concatenate([psa, wf1, wf2, nsa])
                                            y_all = np.concatenate([np.ones(len(pa)), np.zeros(len(pa)), np.zeros(len(pa)), np.zeros(len(na))])
                                            fwd_p = p_all if st_ch == "+" else (L - 1 - p_all)
                                            flds = (fwd_p >= L // 2).astype(np.int32) if n_ctgs == 1 else ((ci + (fwd_p >= L // 2).astype(np.int32)) & 1)
                                            for fl in (0, 1):
                                                mf = flds == fl
                                                if np.any(mf):
                                                    fd_body[fl][0].append(gc_all[mf])
                                                    fd_body[fl][1].append(sc_all[mf])
                                                    fd_body[fl][2].append(y_all[mf])
                                del cds_mask

                            # Accumulate 2-fold OOF D/A splice weight samples
                            if splice_on:
                                for kc in ("D", "A"):
                                    kb = f"C{ci}|{kc}{st_ch}"
                                    if kb not in bt:
                                        continue
                                    pb, sb = bt[kb]; pn, sn = nt_st[kc]
                                    if len(pb) == 0 or len(pn) == 0:
                                        continue
                                    idx = np.searchsorted(pn, pb)
                                    m = (idx < len(pn)) & (pn[np.minimum(idx, len(pn) - 1)] == pb)
                                    if not np.any(m):
                                        continue
                                    pm, sbm, snm = pb[m], sb[m], sn[idx[m]]
                                    ym = np.isin(pm, em_da_arr.get((ci, kc, st_ch), np.zeros(0, dtype=np.uint32))).astype(np.float64)
                                    fwd_p = pm if st_ch == "+" else (L - 1 - pm)
                                    flds = (fwd_p >= L // 2).astype(np.int32) if n_ctgs == 1 else ((ci + (fwd_p >= L // 2).astype(np.int32)) & 1)
                                    if len(pm) > 200000:
                                        h = ((np.minimum(fwd_p, L - 1 - fwd_p).astype(np.uint64) * 2654435761) >> 16) % max(1, len(pm) // 100000)
                                        km = (ym == 1.0) | (h == 0)
                                        pm, sbm, snm, ym, flds = pm[km], sbm[km], snm[km], ym[km], flds[km]
                                    for fl in (0, 1):
                                        mf = flds == fl
                                        if np.any(mf):
                                            target_fd = fd_d if kc == "D" else fd_a
                                            target_fd[fl][0].append(sbm[mf]); target_fd[fl][1].append(snm[mf]); target_fd[fl][2].append(ym[mf])

                            # Accumulate same-ORF in-frame start ranking samples (E decoupled!)
                            slist = em_starts.get((ci, st_ch))
                            kb_s = f"C{ci}|S{st_ch}"
                            if slist and kb_s in bt:
                                pb, sb = bt[kb_s]; pn, sn = nt_st["S"]
                                if len(pb) > 0 and len(pn) > 0:
                                    for s0, ex1_end in slist:
                                        ib0 = int(np.searchsorted(pb, s0))
                                        in0 = int(np.searchsorted(pn, s0))
                                        if ib0 >= len(pb) or pb[ib0] != s0 or in0 >= len(pn) or pn[in0] != s0:
                                            continue
                                        lo = s0
                                        while lo >= 3:
                                            lo -= 3
                                            if (int(arr_st[lo]), int(arr_st[lo + 1]), int(arr_st[lo + 2])) in stops_set:
                                                lo += 3
                                                break
                                            if s0 - lo > 6000:
                                                break
                                        hi = min(ex1_end, L - 3)
                                        bi_lo = int(np.searchsorted(pb, lo)); bi_hi = int(np.searchsorted(pb, hi))
                                        sub_pb = pb[bi_lo:bi_hi]; sub_sb = sb[bi_lo:bi_hi]
                                        inf_m = ((sub_pb - lo) % 3) == 0
                                        sub_pb = sub_pb[inf_m]; sub_sb = sub_sb[inf_m]
                                        if len(sub_pb) < 2:
                                            continue
                                        ni = np.searchsorted(pn, sub_pb)
                                        nm = (ni < len(pn)) & (pn[np.minimum(ni, len(pn) - 1)] == sub_pb)
                                        if int(np.sum(nm)) < 2:
                                            continue
                                        c_pos = sub_pb[nm]; c_sb = sub_sb[nm].astype(np.float64); c_sn = sn[ni[nm]].astype(np.float64)
                                        fp_s = s0 if st_ch == "+" else (L - 1 - s0)
                                        fl = (1 if fp_s >= L // 2 else 0) if n_ctgs == 1 else ((ci + (1 if fp_s >= L // 2 else 0)) & 1)
                                        fd_s[fl][0].append(c_sb)
                                        fd_s[fl][1].append(c_sn)
                                        fd_s[fl][2].append((c_pos == s0).astype(np.float64))
                        del scored_b, batch

                    # SYMMETRICALLY score every Stage-3 dinucleotide-shuffled decoy slice through the EXACT SAME ONNX model!
                    for dbatch in _iter_decoy_batches():
                        scored_db = _score_batch_strands_onnx(
                            sess, [x[2] for x in dbatch], tile_len, core_len, margin_len, q_scale, ls_site, pool,
                            scorer_override=_scorer_override,
                        )
                        for (d_name, st_ch, arr_st), ((bf0, bf1, bf2), nt_st) in zip(dbatch, scored_db):
                            L_d = len(arr_st)
                            bk = f"{d_name}|{st_ch}".encode("ascii")
                            bf_out.write(struct.pack("<I", len(bk)))
                            bf_out.write(bk)
                            bf_out.write(struct.pack("<I", L_d))
                            bf_out.write(memoryview(bf0)); bf_out.write(memoryview(bf1)); bf_out.write(memoryview(bf2))
                            n_body_tracks += 1
                            for kc in ("D", "A", "S"):
                                pa, sa = nt_st[kc]
                                kb = f"{d_name}|{kc}{st_ch}".encode("ascii")
                                sf_out.write(struct.pack("<I", len(kb))); sf_out.write(kb)
                                sf_out.write(struct.pack("<I", len(pa)))
                                if len(pa) > 0:
                                    rec = np.empty(len(pa), dtype=dt_rec); rec["pos"] = pa; rec["sc"] = sa
                                    sf_out.write(memoryview(rec))
                                n_site_tracks += 1
                        del scored_db, dbatch

                    bf_out.seek(0)
                    bf_out.write(struct.pack("<I", n_body_tracks))
                    sf_out.seek(0)
                    sf_out.write(struct.pack("<I", n_site_tracks))
            finally:
                if pool is not None:
                    pool.shutdown(wait=True)

            w_donor, _ = _fit_2fold_oof_weight(fd_d) if splice_on else (0.0, 0.0)
            w_acceptor, _ = _fit_2fold_oof_weight(fd_a) if splice_on else (0.0, 0.0)
            w_start, _ = _fit_2fold_oof_weight(fd_s)
            body_ok, body_dll = _fit_2fold_oof_body_gate(fd_body)
            tau_ar1 = lag3_stats.compute_tau_ar1() if body_ok else 0.0
            l_cds_unit = (1.0 / max(1.0, tau_ar1)) if (body_ok and tau_ar1 > 0.0) else 0.0
            w_body = 0.0
            if l_cds_unit > 0.0 and fd_bcal[0][0] and fd_bcal[1][0]:
                w_body = _fit_2fold_oof_info_share(fd_bcal)
            base_body_scale = round(1.0 - w_body, 4)
            l_cds = round(w_body * l_cds_unit, 6)

            floor_off = 1 if (w_donor > 0.0 or w_acceptor > 0.0 or w_start > 0.0 or l_cds > 0.0) else 0
            calib_info: Dict[str, object] = {
                "model_mode": "universal",
                "universal_abstained": (floor_off == 0),
                "universal_w_donor": w_donor,
                "universal_w_acceptor": w_acceptor,
                "universal_w_start": w_start,
                "universal_w_body": round(float(w_body), 4),
                "universal_base_body_scale": base_body_scale,
                "universal_l_cds": l_cds,
                "universal_tau_ar1": tau_ar1,
                "universal_body_oof_dll": body_dll,
            }
            if floor_off == 0:
                _finish_hook("ABSTAIN")
                _publish_outputs(apply_gff, apply_diag)
                return calib_info

            (ud / "params.txt").write_text(
                f"w_donor={w_donor}\nw_acceptor={w_acceptor}\nw_start={w_start}\nl_cds={l_cds}\nbase_body_scale={base_body_scale}\n"
                f"quant_scale={q_scale}\nfloor_off={floor_off}\n",
                encoding="utf-8",
            )

            del bt, fd_d, fd_a, fd_s, fd_body, fd_bcal, bcal_by_cs
            _finish_hook("APPLY")
            _publish_outputs(apply_gff, apply_diag)
            return calib_info
        finally:
            if not hook_done and hook_proc.poll() is None:
                try:
                    hook_proc.terminate()
                    try:
                        hook_proc.wait(timeout=2.0)
                    except subprocess.TimeoutExpired:
                        hook_proc.kill()
                        hook_proc.wait(timeout=5.0)
                except Exception:
                    try:
                        hook_proc.kill()
                        hook_proc.wait(timeout=5.0)
                    except Exception:
                        pass
