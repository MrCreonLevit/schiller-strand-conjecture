#!/usr/bin/env python3
"""Reproducible Blender Cycles PBR renderer, C++ verifier & web-trajectory exporter
for Schiller's 3-strand chiral electron Dirac belt trick.

Supports:
  1. Stationary spin-1/2 electron (720 deg / 4*pi seamless loop via SU(2) concentric-shell homotopy)
  2. Propagating electron (default 2x distance: dx = 30.0 over 4 x 720 deg = 16*pi, R_lab = 46.0)

Usage:
  # Non-Blender geometry, topology, and C++ clearance verification only:
  python3 render_belt_trick.py --mode propagating --verify-only

  # Export compact Int16 web trajectory (.json + ES module .js) with C++ verification:
  python3 render_belt_trick.py --mode propagating --verify-only --frames 192 --web-samples 144 \\
      --dense-verify-frames 480 --export-web-data ./

  # Full production render (1280x720 @ 30 fps, MP4 + contact sheets + GIFs):
  python3 render_belt_trick.py --mode all --quality production
"""

from __future__ import annotations

import argparse
import base64
import json
import math
import os
import shutil
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
if (ROOT / "strand_sim").exists() and str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

QUALITY_PRESETS = {
    "preview": {"n_frames": 96, "samples": 8, "width": 960, "height": 540, "fps": 24},
    "production": {"n_frames": 300, "samples": 20, "width": 1280, "height": 720, "fps": 30},
}


# ---------------------------------------------------------------------------
# Mathematical Homotopy & Exact C++ Clearance Verification (Standard Python)
# ---------------------------------------------------------------------------

def smoothstep(x: np.ndarray) -> np.ndarray:
    x = np.clip(x, 0.0, 1.0)
    return x * x * (3.0 - 2.0 * x)


def quat_rotate(pts: np.ndarray, q_w: np.ndarray, q_v: np.ndarray) -> np.ndarray:
    vx_p = np.cross(q_v, pts)
    return pts + 2.0 * q_w[..., None] * vx_p + 2.0 * np.cross(q_v, vx_p)


def c3_symmetrize_electron(coords: np.ndarray) -> np.ndarray:
    """Enforce exact C3 cyclic symmetry around n_hat = (1,1,1)/sqrt(3)."""
    s0_from_1 = np.stack([coords[1, :, 1], coords[1, :, 2], coords[1, :, 0]], axis=-1)
    s0_from_2 = np.stack([coords[2, :, 2], coords[2, :, 0], coords[2, :, 1]], axis=-1)
    s0 = (coords[0] + s0_from_1 + s0_from_2) / 3.0
    R = float(np.linalg.norm(coords[0, 0]))
    s0[0] = np.array([-R, 0.0, 0.0])
    s0[-1] = np.array([+R, 0.0, 0.0])
    s1 = np.stack([s0[:, 2], s0[:, 0], s0[:, 1]], axis=-1)
    s2 = np.stack([s1[:, 2], s1[:, 0], s1[:, 1]], axis=-1)
    return np.stack([s0, s1, s2], axis=0)


def cubic_spline_resample_and_curvature(
    pts_strand: np.ndarray, n_samples: int
) -> Tuple[np.ndarray, float]:
    from scipy.interpolate import CubicSpline

    diffs = np.linalg.norm(np.diff(pts_strand, axis=0), axis=1)
    s = np.concatenate([[0.0], np.cumsum(diffs)])
    cs = CubicSpline(s, pts_strand, bc_type="natural")
    s_eval = np.linspace(0.0, s[-1], n_samples)
    p = cs(s_eval)
    p[0] = pts_strand[0]
    p[-1] = pts_strand[-1]
    dp = cs(s_eval, 1)
    ddp = cs(s_eval, 2)
    speed = np.linalg.norm(dp, axis=1)
    cross = np.linalg.norm(np.cross(dp, ddp), axis=1)
    kappa = cross / np.maximum(speed ** 3, 1e-12)
    min_rcurv = 1.0 / max(float(np.max(kappa)), 1e-12)
    return p, min_rcurv


def frame_pairwise_clearances(strands: np.ndarray, tube_d: float) -> Tuple[float, float]:
    from strand_sim.geometry import pairwise_distance_matrix_cpp

    min_inter = 1e9
    for i in range(3):
        for j in range(i + 1, 3):
            D, _, _ = pairwise_distance_matrix_cpp(strands[i], strands[j])
            min_inter = min(min_inter, float(np.min(D)))

    min_intra = 1e9
    for s in range(3):
        diffs = np.linalg.norm(np.diff(strands[s], axis=0), axis=1)
        cum = np.concatenate([[0.0], np.cumsum(diffs)])
        mids_s = 0.5 * (cum[:-1] + cum[1:])
        arc_sep = np.abs(mids_s[:, None] - mids_s[None, :])
        D, _, _ = pairwise_distance_matrix_cpp(strands[s], strands[s])
        mask = arc_sep >= math.pi * tube_d
        if np.any(mask):
            min_intra = min(min_intra, float(np.min(D[mask])))

    return min_inter / tube_d, min_intra / tube_d


def smooth_tethers_safe(
    pts: np.ndarray,
    core_center: np.ndarray,
    r_core: float,
    tube_d: float,
    n_iters: int = 24,
    alpha: float = 0.35,
    min_clearance_d: float = 1.25,
) -> np.ndarray:
    out = pts.copy()
    r = np.linalg.norm(out - core_center[None, None, :], axis=-1)
    w_mask = smoothstep((r - r_core) / 1.5)
    w_mask[:, 0] = 0.0
    w_mask[:, -1] = 0.0
    step_a = alpha
    for _ in range(n_iters):
        cand = out.copy()
        lap = 0.5 * (out[:, :-2, :] + out[:, 2:, :]) - out[:, 1:-1, :]
        cand[:, 1:-1, :] += step_a * w_mask[:, 1:-1, None] * lap
        mi, ma = frame_pairwise_clearances(cand, tube_d)
        if mi >= min_clearance_d and ma >= min_clearance_d:
            out = cand
        else:
            step_a *= 0.5
            if step_a < 1e-3:
                break
    return out


def build_base_electron(
    R: float = 14.0, d_tight: float = 1.50, slack: float = 1.16, a: float = 0.85
) -> np.ndarray:
    from strand_sim.tangles import init_electron
    from strand_sim.tighten import tighten_tangle
    from strand_sim.topology import verify_tangle_topology

    coords, caps = init_electron(R=R, d=d_tight, slack=slack, a=a)
    res = tighten_tangle(
        coords, caps, "electron", R=R, d=d_tight, n_sweeps=3000, verify_topology=True
    )
    sym = c3_symmetrize_electron(res["coords_tight"])
    poly, det = verify_tangle_topology(sym, R=R, species="electron")
    if det != 3:
        raise RuntimeError(f"Symmetrized electron lost topology: det={det}, poly={poly}")
    dense = np.empty((3, 181, 3), dtype=np.float64)
    for s in range(3):
        dense[s], _ = cubic_spline_resample_and_curvature(sym[s], 181)
    return dense


def generate_stationary_frames(
    n_frames: int = 300,
    R: float = 14.0,
    tube_d: float = 0.88,
    r_core: float = 2.4,
    R_outer: float = 13.4,
    spline_samples: int = 240,
) -> Dict[str, Any]:
    base = build_base_electron(R=R, d_tight=1.50, slack=1.16, a=0.85)
    n_hat = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    m_hat = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    k_hat = np.cross(n_hat, m_hat)
    k_hat /= np.linalg.norm(k_hat)
    rot_to_world = np.column_stack([m_hat, k_hat, n_hat])

    r_base = np.linalg.norm(base, axis=-1)
    s_shell = smoothstep((r_base - r_core) / (R_outer - r_core))
    alpha = 0.5 * math.pi * s_shell
    cos_a = np.cos(alpha)
    sin_a = np.sin(alpha)

    frames = np.empty((n_frames, 3, spline_samples, 3), dtype=np.float64)
    min_inter_ratio = 1e9
    min_intra_ratio = 1e9
    min_rcurv_ratio = 1e9
    worst_frame = 0
    zero_center = np.zeros(3, dtype=np.float64)

    for f in range(n_frames):
        t = f / float(n_frames)
        phi = 2.0 * math.pi * t
        one_minus_cos = 1.0 - math.cos(phi)
        w = 1.0 - (cos_a ** 2) * one_minus_cos
        m = sin_a * cos_a * one_minus_cos
        n = cos_a * math.sin(phi)
        qv = m[..., None] * m_hat + n[..., None] * n_hat
        pts_local = quat_rotate(base, w, qv)
        pts_world = pts_local @ rot_to_world
        pts_smooth = smooth_tethers_safe(
            pts_world, zero_center, r_core + 0.3, tube_d, n_iters=22, alpha=0.35, min_clearance_d=1.35
        )

        sp = np.empty((3, spline_samples, 3), dtype=np.float64)
        for s in range(3):
            sp[s], rc = cubic_spline_resample_and_curvature(pts_smooth[s], spline_samples)
            min_rcurv_ratio = min(min_rcurv_ratio, rc / tube_d)

        mi, ma = frame_pairwise_clearances(sp, tube_d)
        if mi < min_inter_ratio:
            min_inter_ratio = mi
            worst_frame = f
        min_intra_ratio = min(min_intra_ratio, ma)
        frames[f] = sp

    if min_inter_ratio < 1.05:
        raise RuntimeError(f"Stationary clearance violation: {min_inter_ratio:.4f} < 1.05")

    anchors_local = np.array([
        [-R, 0, 0], [R, 0, 0],
        [0, -R, 0], [0, R, 0],
        [0, 0, -R], [0, 0, R],
    ], dtype=np.float64)
    anchors_world = anchors_local @ rot_to_world

    return {
        "frames": frames,
        "anchors": anchors_world,
        "R": R,
        "tube_d": tube_d,
        "min_inter_ratio": min_inter_ratio,
        "min_intra_ratio": min_intra_ratio,
        "min_rcurv_ratio": min_rcurv_ratio,
        "worst_frame": worst_frame,
    }


def generate_propagating_frames(
    n_frames: int = 300,
    R_tight: float = 10.5,
    R_lab: float = 46.0,
    tube_d: float = 0.85,
    r_core: float = 2.3,
    R_shell: float = 14.5,
    x_travel: float = 30.0,
    cycles: float = 4.0,
    spline_samples: int = 240,
) -> Dict[str, Any]:
    if R_lab <= R_shell + 0.5 * abs(x_travel):
        raise ValueError(
            f"R_lab ({R_lab}) must exceed R_shell + 0.5*x_travel ({R_shell + 0.5 * abs(x_travel)}) "
            "so the core stays cleanly inside the outer lab sphere at both endpoints."
        )

    base_core = build_base_electron(R=R_tight, d_tight=1.50, slack=1.16, a=0.85)
    n_ext = max(60, int(round(2.1 * R_lab)))
    ext_list = []
    for s in range(3):
        p0 = base_core[s, 0]
        p1 = base_core[s, -1]
        u0 = p0 / np.linalg.norm(p0)
        u1 = p1 / np.linalg.norm(p1)
        rb = np.linspace(R_lab, R_tight, n_ext, endpoint=False)
        rt = np.linspace(R_tight, R_lab, n_ext + 1)[1:]
        ext_list.append(np.vstack([rb[:, None] * u0, base_core[s], rt[:, None] * u1]))
    base_lab = np.stack(ext_list, axis=0)
    base_lab = smooth_tethers_safe(
        base_lab, np.zeros(3), r_core + 0.5, tube_d, n_iters=20, alpha=0.35, min_clearance_d=1.40
    )

    n_hat = np.array([1.0, 1.0, 1.0]) / math.sqrt(3.0)
    m_hat = np.array([1.0, -1.0, 0.0]) / math.sqrt(2.0)
    k_hat = np.cross(n_hat, m_hat)
    k_hat /= np.linalg.norm(k_hat)
    rot_to_world = np.column_stack([n_hat, m_hat, k_hat])

    r0 = np.linalg.norm(base_lab, axis=-1)
    s_rot = smoothstep((r0 - r_core) / (R_shell - r_core))
    alpha = 0.5 * math.pi * s_rot
    cos_a = np.cos(alpha)
    sin_a = np.sin(alpha)

    frames = np.empty((n_frames, 3, spline_samples, 3), dtype=np.float64)
    core_xs = np.empty(n_frames, dtype=np.float64)
    theta_rad = np.empty(n_frames, dtype=np.float64)
    min_inter_ratio = 1e9
    min_intra_ratio = 1e9
    min_rcurv_ratio = 1e9
    worst_frame = 0
    x_start = -0.5 * x_travel
    total_phi = 2.0 * math.pi * cycles
    total_theta = 4.0 * math.pi * cycles

    for f in range(n_frames):
        t = f / float(max(1, n_frames - 1))
        phi = total_phi * t
        theta_rad[f] = total_theta * t
        one_minus_cos = 1.0 - math.cos(phi)
        w = 1.0 - (cos_a ** 2) * one_minus_cos
        m = sin_a * cos_a * one_minus_cos
        n = cos_a * math.sin(phi)
        qv = m[..., None] * m_hat + n[..., None] * n_hat
        pts_rot = quat_rotate(base_lab, w, qv)

        r1 = np.linalg.norm(pts_rot, axis=-1)
        f_trans = 1.0 - smoothstep((r1 - R_shell) / (R_lab - R_shell))
        xc = x_start + x_travel * t
        core_xs[f] = xc
        pts_local = pts_rot + (f_trans * xc)[..., None] * n_hat[None, None, :]
        pts_world = pts_local @ rot_to_world
        core_center_world = np.array([xc, 0.0, 0.0], dtype=np.float64)
        pts_smooth = smooth_tethers_safe(
            pts_world, core_center_world, r_core + 0.3, tube_d, n_iters=32, alpha=0.35, min_clearance_d=1.35
        )

        sp = np.empty((3, spline_samples, 3), dtype=np.float64)
        for s in range(3):
            sp[s], rc = cubic_spline_resample_and_curvature(pts_smooth[s], spline_samples)
            min_rcurv_ratio = min(min_rcurv_ratio, rc / tube_d)

        mi, ma = frame_pairwise_clearances(sp, tube_d)
        if mi < min_inter_ratio:
            min_inter_ratio = mi
            worst_frame = f
        min_intra_ratio = min(min_intra_ratio, ma)
        frames[f] = sp

    if min_inter_ratio < 1.05:
        raise RuntimeError(f"Propagating clearance violation: {min_inter_ratio:.4f} < 1.05")

    max_frame_step = float(np.max(np.linalg.norm(np.diff(frames, axis=0), axis=-1))) if n_frames > 1 else 0.0

    anchors_local = np.array([
        [-R_lab, 0, 0], [R_lab, 0, 0],
        [0, -R_lab, 0], [0, R_lab, 0],
        [0, 0, -R_lab], [0, 0, R_lab],
    ], dtype=np.float64)
    anchors_world = anchors_local @ rot_to_world

    return {
        "frames": frames,
        "core_xs": core_xs,
        "theta_rad": theta_rad,
        "anchors": anchors_world,
        "R_lab": R_lab,
        "R_shell": R_shell,
        "R_tight": R_tight,
        "x_travel": x_travel,
        "cycles": cycles,
        "tube_d": tube_d,
        "min_inter_ratio": min_inter_ratio,
        "min_intra_ratio": min_intra_ratio,
        "min_rcurv_ratio": min_rcurv_ratio,
        "worst_frame": worst_frame,
        "max_frame_step": max_frame_step,
    }


def export_propagating_web_data(
    res: Dict[str, Any],
    export_dir: Path,
    dense_summary: Optional[Dict[str, Any]] = None,
) -> Tuple[Path, Path]:
    """Quantize verified CubicSpline frames to Int16 and write .json + ES module .js."""
    frames = res["frames"]
    tube_d = float(res["tube_d"])
    n_frames, n_strands, n_samples, n_dims = frames.shape
    if n_strands != 3 or n_dims != 3:
        raise ValueError(f"Expected (F, 3, S, 3) frames, got {frames.shape}")

    max_abs = float(np.max(np.abs(frames)))
    scale = max_abs / 32767.0
    q = np.clip(np.round(frames / scale), -32767, 32767).astype("<i2")
    deq = q.astype(np.float64) * scale
    quant_err = float(np.max(np.abs(deq - frames)))

    deq_min_inter = 1e9
    deq_min_intra = 1e9
    deq_worst = 0
    for f in range(n_frames):
        mi, ma = frame_pairwise_clearances(deq[f], tube_d)
        if mi < deq_min_inter:
            deq_min_inter = mi
            deq_worst = f
        deq_min_intra = min(deq_min_intra, ma)

    if deq_min_inter < 1.25:
        raise RuntimeError(f"Quantized min_inter/d violation: {deq_min_inter:.4f} < 1.25")
    if deq_min_intra < 1.80:
        raise RuntimeError(f"Quantized min_intra/d violation: {deq_min_intra:.4f} < 1.80")
    if float(res["min_rcurv_ratio"]) < 0.55:
        raise RuntimeError(f"Curvature violation: {res['min_rcurv_ratio']:.4f} < 0.55")

    deq_max_step = float(np.max(np.linalg.norm(np.diff(deq, axis=0), axis=-1))) if n_frames > 1 else 0.0
    b64_str = base64.b64encode(np.ascontiguousarray(q, dtype="<i2").tobytes(order="C")).decode("ascii")

    cycles_val = int(res["cycles"]) if abs(float(res["cycles"]) - round(float(res["cycles"]))) < 1e-9 else float(res["cycles"])
    x_travel = float(res["x_travel"])
    verification: Dict[str, Any] = {
        "min_inter_d": round(deq_min_inter, 6),
        "min_intra_d": round(deq_min_intra, 6),
        "min_rcurv_d": round(float(res["min_rcurv_ratio"]), 6),
        "worst_frame": int(deq_worst),
        "raw_min_inter_d": round(float(res["min_inter_ratio"]), 6),
        "raw_min_intra_d": round(float(res["min_intra_ratio"]), 6),
        "max_frame_step": round(deq_max_step, 6),
        "quantized_max_abs_err": round(quant_err, 6),
    }
    if dense_summary is not None:
        verification["dense_verification"] = dense_summary

    payload: Dict[str, Any] = {
        "mode": "propagating",
        "d": tube_d,
        "R_lab": float(res["R_lab"]),
        "R_shell": float(res["R_shell"]),
        "R_tight": float(res["R_tight"]),
        "dx": x_travel,
        "x_start": -0.5 * x_travel,
        "x_end": 0.5 * x_travel,
        "cycles": cycles_val,
        "total_angle_rad": 4.0 * math.pi * float(res["cycles"]),
        "n_frames": int(n_frames),
        "n_samples": int(n_samples),
        "scale": scale,
        "encoding": "int16-le-base64",
        "shape": [int(n_frames), 3, int(n_samples), 3],
        "verification": verification,
        "anchors": [[round(float(v), 6) for v in row] for row in res["anchors"]],
        "x_center": [round(float(v), 6) for v in res["core_xs"]],
        "theta_rad": [round(float(v), 6) for v in res["theta_rad"]],
        "strands_int16_b64": b64_str,
    }

    export_dir.mkdir(parents=True, exist_ok=True)
    stem = f"propagating-2x-{int(round(4 * float(res['cycles'])))}pi" if abs(x_travel - 30.0) < 1e-6 else f"propagating-dx{x_travel:g}"
    json_path = export_dir / f"{stem}.json"
    js_path = export_dir / f"{stem}.js"

    compact_json = json.dumps(payload, separators=(",", ":"))
    json_path.write_text(compact_json, encoding="utf-8")

    js_source = (
        "// Auto-generated C++-verified propagating chiral electron belt-trick trajectory.\n"
        f"export const TRAJECTORY_DATA = {compact_json};\n\n"
        "export function decodeTrajectoryPoints(data = TRAJECTORY_DATA) {\n"
        "  const b64 = data.strands_int16_b64;\n"
        "  let bytes;\n"
        "  if (typeof Buffer !== \"undefined\") {\n"
        "    bytes = Buffer.from(b64, \"base64\");\n"
        "  } else {\n"
        "    const bin = atob(b64);\n"
        "    bytes = new Uint8Array(bin.length);\n"
        "    for (let i = 0; i < bin.length; i++) bytes[i] = bin.charCodeAt(i);\n"
        "  }\n"
        "  const view = new DataView(bytes.buffer, bytes.byteOffset, bytes.byteLength);\n"
        "  const total = data.n_frames * 3 * data.n_samples * 3;\n"
        "  const out = new Float32Array(total);\n"
        "  const scale = data.scale;\n"
        "  for (let i = 0; i < total; i++) {\n"
        "    out[i] = view.getInt16(i * 2, true) * scale;\n"
        "  }\n"
        "  return out;\n"
        "}\n\n"
        "export function getFrameStrandPoints(decoded, frameIdx, strandIdx, data = TRAJECTORY_DATA) {\n"
        "  const strideStrand = data.n_samples * 3;\n"
        "  const strideFrame = 3 * strideStrand;\n"
        "  const offset = frameIdx * strideFrame + strandIdx * strideStrand;\n"
        "  return decoded.subarray(offset, offset + strideStrand);\n"
        "}\n\n"
        "export default TRAJECTORY_DATA;\n"
    )
    js_path.write_text(js_source, encoding="utf-8")
    return json_path, js_path


# ---------------------------------------------------------------------------
# HUD Compositing, Contact Sheets, MP4 & GIF Encoding (Standard Python + PIL)
# ---------------------------------------------------------------------------

def _load_font(candidates: List[str], size: int):
    from PIL import ImageFont

    for path in candidates:
        if os.path.exists(path):
            try:
                return ImageFont.truetype(path, size)
            except OSError:
                continue
    return ImageFont.load_default()


def _resolve_fonts(scale: int):
    sans_bold = [
        "/usr/share/fonts/truetype/macos/Inter-Bold.ttf",
        "/usr/share/fonts/truetype/noto/NotoSans-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans-Bold.ttf",
        "/System/Library/Fonts/Supplemental/Arial Bold.ttf",
    ]
    sans_reg = [
        "/usr/share/fonts/truetype/macos/Inter-Regular.ttf",
        "/usr/share/fonts/truetype/noto/NotoSans-Regular.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf",
        "/System/Library/Fonts/Supplemental/Arial.ttf",
    ]
    mono_bold = [
        "/usr/share/fonts/truetype/macos/JetBrainsMono-Bold.ttf",
        "/usr/share/fonts/truetype/jetbrains-mono/JetBrainsMono-Bold.ttf",
        "/usr/share/fonts/truetype/dejavu/DejaVuSansMono-Bold.ttf",
        "/System/Library/Fonts/Menlo.ttc",
    ]
    return {
        "title": _load_font(sans_bold, 24 * scale),
        "sub": _load_font(sans_reg, 15 * scale),
        "mono": _load_font(mono_bold, 21 * scale),
        "phase": _load_font(sans_bold, 15 * scale),
        "small": _load_font(sans_reg, 13 * scale),
    }


def composite_stationary_hud(raw_dir: Path, hud_dir: Path, n_frames: int) -> None:
    from PIL import Image, ImageDraw

    hud_dir.mkdir(parents=True, exist_ok=True)
    scale = 2
    fonts = _resolve_fonts(scale)

    for f in range(n_frames):
        img = Image.open(raw_dir / f"frame_{f:04d}.png")
        w, h = img.size
        overlay = Image.new("RGBA", (w * scale, h * scale), (0, 0, 0, 0))
        draw = ImageDraw.Draw(overlay)

        t = f / float(n_frames)
        theta_deg = 720.0 * t
        is_first = theta_deg < 360.0 - 1e-6

        pad = 22 * scale
        draw.rounded_rectangle(
            [pad, pad, pad + 460 * scale, pad + 82 * scale],
            radius=12 * scale, fill=(10, 14, 24, 175), outline=(110, 150, 220, 75), width=2,
        )
        draw.text((pad + 18 * scale, pad + 13 * scale), "Dirac Belt Trick: Chiral 3-Strand Electron", font=fonts["title"], fill=(238, 244, 255, 245))
        draw.text((pad + 18 * scale, pad + 47 * scale), "6 octahedral tethers  •  SU(2) spin-1/2 (4π loop)", font=fonts["sub"], fill=(165, 188, 222, 220))

        rw, rh = 325 * scale, 106 * scale
        rx, ry = w * scale - pad - rw, pad
        draw.rounded_rectangle(
            [rx, ry, rx + rw, ry + rh],
            radius=12 * scale, fill=(10, 14, 24, 180), outline=(110, 150, 220, 75), width=2,
        )
        draw.text((rx + 18 * scale, ry + 14 * scale), f"θ = {theta_deg:5.1f}°", font=fonts["mono"], fill=(248, 250, 255, 250))

        phase_label = "First 360° (winding)" if is_first else "Second 360° (untangling)"
        phase_col = (255, 190, 72, 245) if is_first else (92, 224, 198, 245)
        draw.text((rx + 18 * scale, ry + 48 * scale), phase_label, font=fonts["phase"], fill=phase_col)
        spinor_sign = "+1 → −1" if is_first else "−1 → +1"
        draw.text((rx + 18 * scale, ry + 74 * scale), f"Spinor state: {spinor_sign}", font=fonts["small"], fill=(170, 190, 218, 215))

        cx, cy = rx + rw - 48 * scale, ry + rh // 2
        r_out, r_in = 30 * scale, 20 * scale
        draw.ellipse([cx - r_out, cy - r_out, cx + r_out, cy + r_out], outline=(60, 78, 108, 160), width=4 * scale)
        draw.ellipse([cx - r_in, cy - r_in, cx + r_in, cy + r_in], outline=(60, 78, 108, 140), width=4 * scale)
        a1 = min(360.0, theta_deg)
        if a1 > 0.5:
            draw.arc([cx - r_in, cy - r_in, cx + r_in, cy + r_in], start=-90, end=-90 + a1, fill=(255, 190, 72, 240), width=4 * scale)
        if theta_deg > 360.0:
            a2 = min(360.0, theta_deg - 360.0)
            draw.arc([cx - r_out, cy - r_out, cx + r_out, cy + r_out], start=-90, end=-90 + a2, fill=(92, 224, 198, 245), width=4 * scale)
        ang = math.radians(-90.0 + theta_deg)
        nx, ny = cx + (r_out + 4 * scale) * math.cos(ang), cy + (r_out + 4 * scale) * math.sin(ang)
        draw.line([(cx, cy), (nx, ny)], fill=(250, 250, 255, 245), width=3 * scale)
        draw.ellipse([cx - 4 * scale, cy - 4 * scale, cx + 4 * scale, cy + 4 * scale], fill=(250, 250, 255, 255))

        lw, lh = 310 * scale, 34 * scale
        lx, ly = pad, h * scale - pad - lh
        draw.rounded_rectangle([lx, ly, lx + lw, ly + lh], radius=8 * scale, fill=(10, 14, 24, 155))
        cur_x = lx + 14 * scale
        for lbl, col in [("Strand 1", (65, 130, 245, 255)), ("Strand 2", (245, 165, 45, 255)), ("Strand 3", (235, 70, 75, 255))]:
            draw.ellipse([cur_x, ly + 11 * scale, cur_x + 12 * scale, ly + 23 * scale], fill=col)
            draw.text((cur_x + 18 * scale, ly + 9 * scale), lbl, font=fonts["small"], fill=(210, 222, 240, 230))
            cur_x += 98 * scale

        overlay_small = overlay.resize((w, h), Image.Resampling.LANCZOS)
        Image.alpha_composite(img.convert("RGBA"), overlay_small).convert("RGB").save(hud_dir / f"frame_{f:04d}.png")


def composite_propagating_hud(
    raw_dir: Path, hud_dir: Path, n_frames: int, cycles: float = 4.0, x_travel: float = 30.0
) -> None:
    from PIL import Image, ImageDraw

    hud_dir.mkdir(parents=True, exist_ok=True)
    scale = 2
    fonts = _resolve_fonts(scale)
    n_cyc_int = max(1, int(round(cycles)))
    pi_mult = int(round(4 * cycles))

    for f in range(n_frames):
        img = Image.open(raw_dir / f"frame_{f:04d}.png")
        w, h = img.size
        overlay = Image.new("RGBA", (w * scale, h * scale), (0, 0, 0, 0))
        draw = ImageDraw.Draw(overlay)

        t = f / float(max(1, n_frames - 1))
        theta_deg = 720.0 * cycles * t
        phi_deg = 360.0 * cycles * t
        cycle_num = min(n_cyc_int, int(t * cycles) + 1)

        pad = 22 * scale
        draw.rounded_rectangle(
            [pad, pad, pad + 510 * scale, pad + 82 * scale],
            radius=12 * scale, fill=(10, 14, 24, 175), outline=(110, 150, 220, 75), width=2,
        )
        draw.text((pad + 18 * scale, pad + 13 * scale), "Belt-Trick Propagation: Chiral Electron", font=fonts["title"], fill=(238, 244, 255, 245))
        draw.text((pad + 18 * scale, pad + 47 * scale), f"{n_cyc_int} × 720° ({pi_mult}π) core rotation • Δx = {x_travel:g} translation", font=fonts["sub"], fill=(165, 188, 222, 220))

        rw, rh = 435 * scale, 106 * scale
        rx, ry = w * scale - pad - rw, pad
        draw.rounded_rectangle(
            [rx, ry, rx + rw, ry + rh],
            radius=12 * scale, fill=(10, 14, 24, 180), outline=(110, 150, 220, 75), width=2,
        )
        draw.text((rx + 18 * scale, ry + 13 * scale), f"θ = {theta_deg:6.1f}°", font=fonts["mono"], fill=(248, 250, 255, 250))
        draw.text((rx + 18 * scale, ry + 46 * scale), f"de Broglie phase φ = {phi_deg:6.1f}°  (Cycle {cycle_num}/{n_cyc_int})", font=fonts["phase"], fill=(75, 232, 214, 245))
        draw.text((rx + 18 * scale, ry + 73 * scale), f"{n_cyc_int}λ_dB complete  •  6 fixed lab anchors", font=fonts["small"], fill=(170, 190, 218, 215))

        cx, cy = rx + rw - 44 * scale, ry + rh // 2
        r_d = 26 * scale
        draw.ellipse([cx - r_d, cy - r_d, cx + r_d, cy + r_d], outline=(60, 82, 110, 170), width=3 * scale)
        ang = math.radians(-90.0 + phi_deg)
        nx, ny = cx + (r_d - 2 * scale) * math.cos(ang), cy + (r_d - 2 * scale) * math.sin(ang)
        draw.line([(cx, cy), (nx, ny)], fill=(250, 210, 75, 250), width=4 * scale)
        draw.ellipse([cx - 4 * scale, cy - 4 * scale, cx + 4 * scale, cy + 4 * scale], fill=(250, 250, 255, 255))

        overlay_small = overlay.resize((w, h), Image.Resampling.LANCZOS)
        Image.alpha_composite(img.convert("RGBA"), overlay_small).convert("RGB").save(hud_dir / f"frame_{f:04d}.png")


def make_contact_sheet(image_paths: List[Path], out_path: Path) -> None:
    from PIL import Image

    imgs = [Image.open(p) for p in image_paths]
    w, h = imgs[0].size
    tw, th = w // 2, h // 2
    pad = 12
    sheet = Image.new("RGB", (3 * tw + 4 * pad, 2 * th + 3 * pad), (10, 14, 22))
    for idx, im in enumerate(imgs[:6]):
        r, c = divmod(idx, 3)
        sheet.paste(im.resize((tw, th), Image.Resampling.LANCZOS), (pad + c * (tw + pad), pad + r * (th + pad)))
    sheet.save(out_path, quality=95)


def encode_mp4_and_gif(
    hud_dir: Path, mp4_path: Path, gif_path: Path, fps: int, ffmpeg_bin: str
) -> None:
    subprocess.run(
        [
            ffmpeg_bin, "-y", "-v", "warning",
            "-framerate", str(fps), "-i", str(hud_dir / "frame_%04d.png"),
            "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18", "-movflags", "+faststart",
            str(mp4_path),
        ],
        check=True,
    )
    palette = hud_dir / "palette.png"
    subprocess.run(
        [
            ffmpeg_bin, "-y", "-v", "warning", "-i", str(mp4_path),
            "-vf", "fps=12,scale=600:-1:flags=lanczos,palettegen=max_colors=192:stats_mode=diff",
            str(palette),
        ],
        check=True,
    )
    subprocess.run(
        [
            ffmpeg_bin, "-y", "-v", "warning", "-i", str(mp4_path), "-i", str(palette),
            "-lavfi", "fps=12,scale=600:-1:flags=lanczos[x];[x][1:v]paletteuse=dither=bayer:bayer_scale=4:diff_mode=rectangle",
            "-loop", "0", str(gif_path),
        ],
        check=True,
    )


# ---------------------------------------------------------------------------
# Blender 4.0 Headless Cycles Renderer (Runs Inside Blender's Python)
# ---------------------------------------------------------------------------

def _blender_render_entry(argv: List[str]) -> None:
    import bpy
    import mathutils

    parser = argparse.ArgumentParser()
    parser.add_argument("--internal-blender", action="store_true")
    parser.add_argument("--mode", choices=["stationary", "propagating"], required=True)
    parser.add_argument("--npz-path", required=True)
    parser.add_argument("--raw-dir", required=True)
    parser.add_argument("--samples", type=int, default=20)
    parser.add_argument("--width", type=int, default=1280)
    parser.add_argument("--height", type=int, default=720)
    args = parser.parse_args(argv)

    def clear_scene():
        bpy.ops.wm.read_factory_settings(use_empty=True)

    def make_principled_mat(name, color, roughness=0.22, metallic=0.0, coat=0.30, coat_roughness=0.10, emission_color=None, emission_strength=0.0):
        mat = bpy.data.materials.new(name=name)
        mat.use_nodes = True
        bsdf = mat.node_tree.nodes.get("Principled BSDF")
        bsdf.inputs["Base Color"].default_value = color
        bsdf.inputs["Metallic"].default_value = metallic
        bsdf.inputs["Roughness"].default_value = roughness
        bsdf.inputs["Specular IOR Level"].default_value = 0.65
        bsdf.inputs["Coat Weight"].default_value = coat
        bsdf.inputs["Coat Roughness"].default_value = coat_roughness
        if emission_color is not None and emission_strength > 0.0:
            bsdf.inputs["Emission Color"].default_value = emission_color
            bsdf.inputs["Emission Strength"].default_value = emission_strength
        return mat

    def make_clean_fresnel_rim_mat(name, tint=(0.42, 0.68, 1.0, 1.0), center_alpha=0.0, rim_alpha=0.16, power=2.6):
        mat = bpy.data.materials.new(name=name)
        mat.use_nodes = True
        nt = mat.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputMaterial")
        mix_sh = nt.nodes.new("ShaderNodeMixShader")
        transp = nt.nodes.new("ShaderNodeBsdfTransparent")
        emis = nt.nodes.new("ShaderNodeEmission")
        emis.inputs["Color"].default_value = tint
        emis.inputs["Strength"].default_value = 1.15
        lw = nt.nodes.new("ShaderNodeLayerWeight")
        lw.inputs["Blend"].default_value = 0.45
        pow_n = nt.nodes.new("ShaderNodeMath"); pow_n.operation = "POWER"; pow_n.inputs[1].default_value = power
        mul_n = nt.nodes.new("ShaderNodeMath"); mul_n.operation = "MULTIPLY"; mul_n.inputs[1].default_value = rim_alpha - center_alpha
        add_n = nt.nodes.new("ShaderNodeMath"); add_n.operation = "ADD"; add_n.inputs[1].default_value = center_alpha
        nt.links.new(lw.outputs["Facing"], pow_n.inputs[0])
        nt.links.new(pow_n.outputs["Value"], mul_n.inputs[0])
        nt.links.new(mul_n.outputs["Value"], add_n.inputs[0])
        nt.links.new(add_n.outputs["Value"], mix_sh.inputs["Fac"])
        nt.links.new(transp.outputs["BSDF"], mix_sh.inputs[1])
        nt.links.new(emis.outputs["Emission"], mix_sh.inputs[2])
        nt.links.new(mix_sh.outputs["Shader"], out.inputs["Surface"])
        return mat

    def setup_world_studio():
        world = bpy.data.worlds.new("StudioWorld")
        bpy.context.scene.world = world
        world.use_nodes = True
        nt = world.node_tree
        nt.nodes.clear()
        out = nt.nodes.new("ShaderNodeOutputWorld")
        bg = nt.nodes.new("ShaderNodeBackground"); bg.inputs["Strength"].default_value = 0.85
        tc = nt.nodes.new("ShaderNodeTexCoord")
        sep = nt.nodes.new("ShaderNodeSeparateXYZ")
        ramp = nt.nodes.new("ShaderNodeValToRGB")
        ramp.color_ramp.elements[0].position = 0.0; ramp.color_ramp.elements[0].color = (0.008, 0.012, 0.022, 1.0)
        ramp.color_ramp.elements[1].position = 0.55; ramp.color_ramp.elements[1].color = (0.024, 0.036, 0.060, 1.0)
        ramp.color_ramp.elements.new(1.0).color = (0.007, 0.010, 0.018, 1.0)
        mr = nt.nodes.new("ShaderNodeMapRange"); mr.inputs["From Min"].default_value = -0.6; mr.inputs["From Max"].default_value = 0.6
        nt.links.new(tc.outputs["Generated"], sep.inputs["Vector"])
        nt.links.new(sep.outputs["Z"], mr.inputs["Value"])
        nt.links.new(mr.outputs["Result"], ramp.inputs["Fac"])
        nt.links.new(ramp.outputs["Color"], bg.inputs["Color"])
        nt.links.new(bg.outputs["Background"], out.inputs["Surface"])

    def add_area_light(name, location, target, energy, size, color):
        ldata = bpy.data.lights.new(name=name, type="AREA")
        ldata.energy = energy; ldata.size = size; ldata.color = color
        lobj = bpy.data.objects.new(name=name, object_data=ldata)
        bpy.context.collection.objects.link(lobj)
        lobj.location = location
        lobj.rotation_euler = (mathutils.Vector(target) - mathutils.Vector(location)).to_track_quat("-Z", "Y").to_euler()

    def setup_camera(location, target, lens):
        cdata = bpy.data.cameras.new("Camera"); cdata.lens = lens; cdata.clip_end = 800.0
        cobj = bpy.data.objects.new("Camera", cdata)
        bpy.context.collection.objects.link(cobj)
        cobj.location = location
        cobj.rotation_euler = (mathutils.Vector(target) - mathutils.Vector(location)).to_track_quat("-Z", "Y").to_euler()
        bpy.context.scene.camera = cobj

    def compute_tube_vertices(pts, radius, n_rad=32):
        m = pts.shape[0]
        tangents = np.empty((m, 3), dtype=np.float64)
        tangents[1:-1] = pts[2:] - pts[:-2]
        tangents[0] = pts[1] - pts[0]
        tangents[-1] = pts[-1] - pts[-2]
        tangents /= np.maximum(np.linalg.norm(tangents, axis=1, keepdims=True), 1e-12)
        t0 = tangents[0]
        ref = np.array([0.0, 0.0, 1.0]) if abs(t0[2]) < 0.85 else np.array([1.0, 0.0, 0.0])
        n_vec = np.cross(ref, t0); n_vec /= np.linalg.norm(n_vec)
        normals = np.empty((m, 3), dtype=np.float64)
        binormals = np.empty((m, 3), dtype=np.float64)
        normals[0] = n_vec; binormals[0] = np.cross(t0, n_vec)
        for i in range(1, m):
            tp, tc = tangents[i - 1], tangents[i]
            axis = np.cross(tp, tc)
            sin_a = float(np.linalg.norm(axis))
            cos_a = float(np.dot(tp, tc))
            nv = normals[i - 1]
            if sin_a > 1e-10:
                k = axis / sin_a
                nv = nv * cos_a + np.cross(k, nv) * sin_a + k * (float(np.dot(k, nv)) * (1.0 - cos_a))
            nv = nv - float(np.dot(nv, tc)) * tc
            nv /= max(float(np.linalg.norm(nv)), 1e-12)
            normals[i] = nv; binormals[i] = np.cross(tc, nv)
        angles = np.linspace(0.0, 2.0 * math.pi, n_rad, endpoint=False)
        verts = pts[:, None, :] + radius * (np.cos(angles)[None, :, None] * normals[:, None, :] + np.sin(angles)[None, :, None] * binormals[:, None, :])
        return verts.reshape(-1, 3)

    def create_tube_mesh_object(name, m_pts, n_rad, mat):
        mesh = bpy.data.meshes.new(name)
        faces = [(i * n_rad + k, i * n_rad + (k + 1) % n_rad, (i + 1) * n_rad + (k + 1) % n_rad, (i + 1) * n_rad + k)
                 for i in range(m_pts - 1) for k in range(n_rad)]
        mesh.from_pydata(np.zeros((m_pts * n_rad, 3), dtype=np.float32).tolist(), [], faces)
        mesh.polygons.foreach_set("use_smooth", [True] * len(mesh.polygons))
        mesh.update()
        obj = bpy.data.objects.new(name, mesh)
        bpy.context.collection.objects.link(obj)
        obj.data.materials.append(mat)
        return obj

    def update_tube_mesh(obj, pts, radius, n_rad=32):
        obj.data.vertices.foreach_set("co", compute_tube_vertices(pts, radius, n_rad=n_rad).astype(np.float32).ravel())
        obj.data.update()

    def add_anchor_pin(name, pos, metal_mat, collar_mat, pin_radius=0.58, pin_len=1.2):
        pos_v = mathutils.Vector(pos.tolist())
        out_dir = pos_v.normalized()
        rot_e = out_dir.to_track_quat("Z", "Y").to_euler()
        bpy.ops.mesh.primitive_cylinder_add(vertices=28, radius=pin_radius, depth=pin_len, location=pos_v + out_dir * (0.25 * pin_len), rotation=rot_e)
        bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(metal_mat)
        bpy.ops.mesh.primitive_torus_add(major_segments=32, minor_segments=14, major_radius=pin_radius * 1.12, minor_radius=pin_radius * 0.24, location=pos_v, rotation=rot_e)
        bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(collar_mat)
        bpy.ops.mesh.primitive_uv_sphere_add(segments=24, ring_count=16, radius=pin_radius * 0.85, location=pos_v)
        bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(collar_mat)

    def add_thin_ring(name, radius, tube_r, mat, loc=(0, 0, 0)):
        bpy.ops.mesh.primitive_torus_add(major_segments=96, minor_segments=12, major_radius=radius, minor_radius=tube_r, location=loc)
        bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(mat)

    def create_phase_arrow_rig(name, length, mat):
        parent = bpy.data.objects.new(name, None)
        bpy.context.collection.objects.link(parent)
        bpy.ops.mesh.primitive_cylinder_add(vertices=16, radius=0.16, depth=length * 0.72, location=(0, length * 0.36, 0), rotation=(math.pi / 2, 0, 0))
        bpy.context.active_object.parent = parent; bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(mat)
        bpy.ops.mesh.primitive_cone_add(vertices=20, radius1=0.40, radius2=0.0, depth=length * 0.34, location=(0, length * 0.86, 0), rotation=(-math.pi / 2, 0, 0))
        bpy.context.active_object.parent = parent; bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(mat)
        return parent

    def configure_cycles():
        scene = bpy.context.scene
        scene.render.engine = "CYCLES"
        scene.cycles.device = "CPU"
        scene.cycles.samples = args.samples
        scene.cycles.use_adaptive_sampling = True
        scene.cycles.adaptive_threshold = 0.03
        scene.cycles.use_denoising = False
        scene.cycles.max_bounces = 3
        scene.cycles.diffuse_bounces = 1
        scene.cycles.glossy_bounces = 2
        scene.cycles.transmission_bounces = 2
        scene.cycles.transparent_max_bounces = 6
        scene.render.resolution_x = args.width
        scene.render.resolution_y = args.height
        scene.render.resolution_percentage = 100
        scene.render.image_settings.file_format = "PNG"
        vts = [i.identifier for i in scene.view_settings.bl_rna.properties["view_transform"].enum_items]
        scene.view_settings.view_transform = "AgX" if "AgX" in vts else "Filmic"
        scene.view_settings.look = "AgX - Medium High Contrast" if scene.view_settings.view_transform == "AgX" else "Medium High Contrast"

    clear_scene()
    setup_world_studio()
    configure_cycles()
    data = np.load(args.npz_path)
    frames = data["frames"]
    anchors = data["anchors"]
    radius = 0.5 * float(data["tube_d"])

    strand_mats = [
        make_principled_mat("CobaltStrand", (0.04, 0.27, 0.92, 1.0), roughness=0.20, coat=0.35),
        make_principled_mat("AmberStrand", (0.96, 0.50, 0.04, 1.0), roughness=0.20, coat=0.35),
        make_principled_mat("CoralStrand", (0.92, 0.12, 0.15, 1.0), roughness=0.20, coat=0.35),
    ]
    metal_mat = make_principled_mat("Titanium", (0.76, 0.80, 0.86, 1.0), roughness=0.25, metallic=0.92, coat=0.1)
    floor_mat = make_principled_mat("StudioFloor", (0.012, 0.016, 0.025, 1.0), roughness=0.70, coat=0.03)
    os.makedirs(args.raw_dir, exist_ok=True)
    tubes = [create_tube_mesh_object(f"Strand_{s}", frames.shape[2], 32, strand_mats[s]) for s in range(3)]

    if args.mode == "stationary":
        R = float(data["R"])
        sphere_mat = make_clean_fresnel_rim_mat("BoundarySphere", tint=(0.40, 0.66, 1.0, 1.0), center_alpha=0.0, rim_alpha=0.16, power=2.6)
        ring_mat = make_principled_mat("RingSlate", (0.35, 0.56, 0.85, 1.0), roughness=0.35, emission_color=(0.35, 0.58, 0.90, 1.0), emission_strength=0.45)
        needle_mat = make_principled_mat("PhaseNeedle", (0.98, 0.78, 0.20, 1.0), roughness=0.18, metallic=0.5, emission_color=(0.98, 0.78, 0.20, 1.0), emission_strength=1.1)
        bpy.ops.mesh.primitive_plane_add(size=700.0, location=(0.0, 0.0, -16.8))
        bpy.context.active_object.data.materials.append(floor_mat)
        bpy.ops.mesh.primitive_uv_sphere_add(segments=64, ring_count=32, radius=R, location=(0, 0, 0))
        bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(sphere_mat)
        add_thin_ring("EquatorRing", R + 0.04, 0.055, ring_mat)
        for idx in range(6):
            add_anchor_pin(f"Anchor_{idx}", anchors[idx], metal_mat, strand_mats[idx // 2], pin_radius=0.58, pin_len=1.2)
        for sz in (-1, 1):
            bpy.ops.mesh.primitive_cylinder_add(vertices=16, radius=0.09, depth=1.8, location=(0, 0, sz * (R + 0.9)))
            bpy.context.active_object.data.materials.append(metal_mat)
        add_thin_ring("TopPhaseRing", 2.8, 0.055, ring_mat, loc=(0, 0, R + 1.4))
        phase_needle = create_phase_arrow_rig("SpinPhaseNeedle", 2.6, needle_mat)
        phase_needle.location = (0, 0, R + 1.4)
        add_area_light("KeyLight", (-26.0, -28.0, 32.0), (0, 0, 0), energy=50000.0, size=20.0, color=(1.0, 0.96, 0.91))
        add_area_light("RimLight", (18.0, 32.0, 22.0), (0, 0, 0), energy=42000.0, size=18.0, color=(0.56, 0.80, 1.0))
        add_area_light("FillLight", (28.0, -24.0, -6.0), (0, 0, 0), energy=15000.0, size=24.0, color=(0.76, 0.84, 1.0))
        setup_camera(location=(31.5, -43.5, 20.5), target=(0.0, 0.0, 0.3), lens=32.0)

        for f in range(frames.shape[0]):
            for s in range(3):
                update_tube_mesh(tubes[s], frames[f, s], radius, n_rad=32)
            phase_needle.rotation_euler = (0.0, 0.0, 4.0 * math.pi * (f / float(frames.shape[0])))
            bpy.context.scene.render.filepath = os.path.join(args.raw_dir, f"frame_{f:04d}.png")
            bpy.ops.render.render(write_still=True)
    else:
        R_lab = float(data["R_lab"])
        cycles = float(data["cycles"]) if "cycles" in data else 4.0
        core_xs = data["core_xs"]
        scale_r = R_lab / 26.0

        sphere_mat = make_clean_fresnel_rim_mat("LabBoundarySphere", tint=(0.38, 0.64, 1.0, 1.0), center_alpha=0.0, rim_alpha=0.14, power=2.8)
        grid_mat = make_principled_mat("GridLine", (0.14, 0.22, 0.34, 1.0), roughness=0.5, emission_color=(0.18, 0.32, 0.52, 1.0), emission_strength=0.35)
        axis_mat = make_principled_mat("PropAxis", (0.28, 0.58, 0.88, 1.0), roughness=0.3, emission_color=(0.30, 0.68, 1.0, 1.0), emission_strength=0.75)
        wave_mat = make_principled_mat("DeBroglieWave", (0.18, 0.92, 0.84, 1.0), roughness=0.18, emission_color=(0.18, 0.94, 0.86, 1.0), emission_strength=1.35)
        arrow_mat = make_principled_mat("PhaseArrow", (0.98, 0.80, 0.20, 1.0), roughness=0.18, emission_color=(0.98, 0.80, 0.20, 1.0), emission_strength=1.4)
        beacon_mat = make_principled_mat("Beacon", (0.50, 0.80, 0.98, 1.0), roughness=0.4, emission_color=(0.50, 0.80, 0.98, 1.0), emission_strength=0.55)

        z_floor = -R_lab - 2.0
        x_half, y_half, step = max(32.0, 1.25 * R_lab), max(22.0, 0.85 * R_lab), 4.0 * max(1.0, round(scale_r))
        bpy.ops.mesh.primitive_plane_add(size=1.0, location=(0.0, 0.0, z_floor - 0.06))
        fl = bpy.context.active_object; fl.scale = (x_half * 12.0, y_half * 12.0, 1.0); fl.data.materials.append(floor_mat)
        for x in np.arange(-x_half, x_half + 0.1, step):
            bpy.ops.mesh.primitive_cylinder_add(vertices=8, radius=0.06 * scale_r, depth=2.0 * y_half, location=(float(x), 0.0, z_floor), rotation=(math.pi / 2, 0, 0))
            bpy.context.active_object.data.materials.append(grid_mat)
        for y in np.arange(-y_half, y_half + 0.1, step):
            is_ax = abs(y) < 1e-4
            bpy.ops.mesh.primitive_cylinder_add(vertices=8, radius=0.06 * scale_r * (1.8 if is_ax else 1.0), depth=2.0 * x_half, location=(0.0, float(y), z_floor), rotation=(0, math.pi / 2, 0))
            bpy.context.active_object.data.materials.append(axis_mat if is_ax else grid_mat)

        bpy.ops.mesh.primitive_uv_sphere_add(segments=64, ring_count=32, radius=R_lab, location=(0, 0, 0))
        bpy.ops.object.shade_smooth(); bpy.context.active_object.data.materials.append(sphere_mat)
        for idx in range(6):
            add_anchor_pin(f"LabAnchor_{idx}", anchors[idx], metal_mat, strand_mats[idx // 2], pin_radius=0.72 * scale_r, pin_len=1.5 * scale_r)

        z_rail, y_rail = z_floor + 2.5, -0.45 * R_lab
        x_start, x_end = float(core_xs[0]), float(core_xs[-1])
        x_span = x_end - x_start
        bpy.ops.mesh.primitive_cylinder_add(vertices=12, radius=0.08 * scale_r, depth=x_span + 6.0, location=(0.0, y_rail, z_rail), rotation=(0, math.pi / 2, 0))
        bpy.context.active_object.data.materials.append(grid_mat)
        phase_arrow = create_phase_arrow_rig("DeBroglieArrow", 2.5 * scale_r, arrow_mat)
        wave_pts_n = 240
        wave_obj = create_tube_mesh_object("DeBroglieWaveTube", wave_pts_n, 16, wave_mat)
        bpy.ops.mesh.primitive_torus_add(major_segments=32, minor_segments=10, major_radius=2.5 * scale_r, minor_radius=0.06 * scale_r, location=(x_start, y_rail, z_rail), rotation=(0, math.pi / 2, 0))
        phase_ring = bpy.context.active_object; phase_ring.data.materials.append(beacon_mat)

        e_scale = scale_r * scale_r
        add_area_light("KeyLight", (-30.0 * scale_r, -38.0 * scale_r, 42.0 * scale_r), (0, 0, -2), energy=110000.0 * e_scale, size=26.0 * scale_r, color=(1.0, 0.96, 0.91))
        add_area_light("RimLight", (20.0 * scale_r, 40.0 * scale_r, 30.0 * scale_r), (0, 0, 0), energy=80000.0 * e_scale, size=24.0 * scale_r, color=(0.56, 0.80, 1.0))
        add_area_light("FillLight", (36.0 * scale_r, -30.0 * scale_r, -4.0 * scale_r), (0, 0, -2), energy=30000.0 * e_scale, size=30.0 * scale_r, color=(0.76, 0.84, 1.0))
        setup_camera(location=(3.5 * scale_r, -96.0 * scale_r, 23.5 * scale_r), target=(0.0, -2.0 * scale_r, -2.0 * scale_r), lens=28.0)

        for f in range(frames.shape[0]):
            for s in range(3):
                update_tube_mesh(tubes[s], frames[f, s], radius, n_rad=32)
            t = f / float(max(1, frames.shape[0] - 1))
            xc = float(core_xs[f])
            phase_arrow.location = (xc, y_rail, z_rail)
            phase_arrow.rotation_euler = (2.0 * math.pi * cycles * t, 0.0, 0.0)
            phase_ring.location = (xc, y_rail, z_rail)
            xs = np.linspace(x_start, max(x_start + 0.08, xc), wave_pts_n)
            phis = 2.0 * math.pi * cycles * ((xs - x_start) / x_span)
            update_tube_mesh(wave_obj, np.column_stack([xs, y_rail + 2.0 * scale_r * np.cos(phis), z_rail + 2.0 * scale_r * np.sin(phis)]), 0.16 * scale_r, n_rad=16)
            bpy.context.scene.render.filepath = os.path.join(args.raw_dir, f"frame_{f:04d}.png")
            bpy.ops.render.render(write_still=True)


# ---------------------------------------------------------------------------
# Orchestrator CLI
# ---------------------------------------------------------------------------

def run_pipeline(args: argparse.Namespace) -> None:
    preset = QUALITY_PRESETS[args.quality]
    n_frames = args.frames if args.frames is not None else preset["n_frames"]
    samples = args.samples if args.samples is not None else preset["samples"]
    width = preset["width"]
    height = preset["height"]
    fps = preset["fps"]

    modes = ["stationary", "propagating"] if args.mode == "all" else [args.mode]
    out_dir = Path(args.output_dir).resolve()
    if not args.verify_only:
        out_dir.mkdir(parents=True, exist_ok=True)
        if shutil.which(args.blender_bin) is None:
            raise FileNotFoundError(f"Blender binary not found: {args.blender_bin}")
        if shutil.which(args.ffmpeg_bin) is None:
            raise FileNotFoundError(f"ffmpeg binary not found: {args.ffmpeg_bin}")

    tmp_ctx: Optional[tempfile.TemporaryDirectory] = None
    if args.work_dir is not None:
        work_root = Path(args.work_dir).resolve()
        work_root.mkdir(parents=True, exist_ok=True)
    else:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="belt_trick_work_")
        work_root = Path(tmp_ctx.name)

    try:
        for mode in modes:
            t0 = time.perf_counter()
            if mode == "stationary":
                print(f"\n=== [{mode}] Generating & verifying {n_frames} CubicSpline frames ===", flush=True)
                res = generate_stationary_frames(n_frames=n_frames)
            else:
                spline_samples = args.web_samples if args.export_web_data is not None else 240
                print(
                    f"\n=== [{mode}] Generating & verifying {n_frames} CubicSpline frames "
                    f"(Δx={args.propagate_distance:g}, cycles={args.propagate_cycles:g}, "
                    f"R_lab={args.r_lab:g}, R_shell={args.r_shell:g}, samples={spline_samples}) ===",
                    flush=True,
                )
                res = generate_propagating_frames(
                    n_frames=n_frames,
                    R_lab=args.r_lab,
                    R_shell=args.r_shell,
                    x_travel=args.propagate_distance,
                    cycles=args.propagate_cycles,
                    spline_samples=spline_samples,
                )

            print(
                f"  Verified {mode}: min_inter/d = {res['min_inter_ratio']:.4f} (frame {res['worst_frame']}), "
                f"min_intra/d = {res['min_intra_ratio']:.4f}, min_rcurv/d = {res['min_rcurv_ratio']:.4f}",
                flush=True,
            )

            if mode == "propagating" and args.export_web_data is not None:
                dense_summary: Optional[Dict[str, Any]] = None
                if args.dense_verify_frames > 0:
                    print(
                        f"=== [{mode}] Running dense C++ verification ({args.dense_verify_frames} frames × 240 spline samples) ===",
                        flush=True,
                    )
                    dense_res = generate_propagating_frames(
                        n_frames=args.dense_verify_frames,
                        R_lab=args.r_lab,
                        R_shell=args.r_shell,
                        x_travel=args.propagate_distance,
                        cycles=args.propagate_cycles,
                        spline_samples=240,
                    )
                    dense_summary = {
                        "n_frames": int(args.dense_verify_frames),
                        "n_samples": 240,
                        "min_inter_d": round(float(dense_res["min_inter_ratio"]), 6),
                        "min_intra_d": round(float(dense_res["min_intra_ratio"]), 6),
                        "min_rcurv_d": round(float(dense_res["min_rcurv_ratio"]), 6),
                        "worst_frame": int(dense_res["worst_frame"]),
                        "max_frame_step": round(float(dense_res["max_frame_step"]), 6),
                    }
                    print(
                        f"  Dense {args.dense_verify_frames}×240 verified: "
                        f"min_inter/d = {dense_summary['min_inter_d']:.4f} (frame {dense_summary['worst_frame']}), "
                        f"min_intra/d = {dense_summary['min_intra_d']:.4f}, "
                        f"min_rcurv/d = {dense_summary['min_rcurv_d']:.4f}",
                        flush=True,
                    )

                export_dir = (
                    (ROOT / "docs" / "data")
                    if args.export_web_data == "__DEFAULT__"
                    else Path(args.export_web_data).resolve()
                )
                json_path, js_path = export_propagating_web_data(res, export_dir, dense_summary=dense_summary)
                print(
                    f"  Exported web data: {json_path} ({json_path.stat().st_size:,} B), "
                    f"{js_path} ({js_path.stat().st_size:,} B)",
                    flush=True,
                )

            if args.verify_only:
                continue

            mode_dir = work_root / mode
            raw_dir = mode_dir / "raw"
            hud_dir = mode_dir / "hud"
            mode_dir.mkdir(parents=True, exist_ok=True)
            npz_path = mode_dir / f"{mode}_traj.npz"
            save_keys = ["frames", "anchors", "tube_d"] + (
                ["R"] if mode == "stationary" else ["R_lab", "core_xs", "cycles", "x_travel"]
            )
            np.savez_compressed(npz_path, **{k: res[k] for k in save_keys})

            print(f"=== [{mode}] Rendering {n_frames} frames via Blender Cycles ({width}x{height}, {samples} spp) ===", flush=True)
            subprocess.run(
                [
                    args.blender_bin, "--background", "--python", str(Path(__file__).resolve()), "--",
                    "--internal-blender", "--mode", mode,
                    "--npz-path", str(npz_path), "--raw-dir", str(raw_dir),
                    "--samples", str(samples), "--width", str(width), "--height", str(height),
                ],
                check=True,
            )

            print(f"=== [{mode}] Compositing HUD, contact sheet, MP4, and GIF ===", flush=True)
            if mode == "stationary":
                composite_stationary_hud(raw_dir, hud_dir, n_frames)
                sheet_indices = [int(round(k * n_frames / 6.0)) for k in range(6)]
            else:
                composite_propagating_hud(
                    raw_dir, hud_dir, n_frames,
                    cycles=args.propagate_cycles, x_travel=args.propagate_distance,
                )
                sheet_indices = [int(round(k * (n_frames - 1) / 5.0)) for k in range(6)]

            make_contact_sheet([hud_dir / f"frame_{i:04d}.png" for i in sheet_indices], out_dir / f"preview-{mode}.png")
            encode_mp4_and_gif(
                hud_dir,
                out_dir / f"electron-belt-trick-{mode}.mp4",
                out_dir / f"electron-belt-trick-{mode}-preview.gif",
                fps=fps,
                ffmpeg_bin=args.ffmpeg_bin,
            )
            print(f"=== [{mode}] Finished in {time.perf_counter() - t0:.1f}s ===", flush=True)
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


def main() -> None:
    if "--internal-blender" in sys.argv:
        idx = sys.argv.index("--") + 1 if "--" in sys.argv else 1
        _blender_render_entry(sys.argv[idx:])
        return

    parser = argparse.ArgumentParser(description="Render & verify Schiller 3-strand chiral electron Dirac belt-trick animations.")
    parser.add_argument("--mode", choices=["stationary", "propagating", "all"], default="all")
    parser.add_argument("--quality", choices=["preview", "production"], default="production")
    parser.add_argument("--output-dir", type=Path, default=ROOT / "docs" / "media" / "belt-trick")
    parser.add_argument("--work-dir", type=Path, default=None, help="Optional persistent scratch folder (default: temporary dir).")
    parser.add_argument("--frames", type=int, default=None, help="Override frame count.")
    parser.add_argument("--samples", type=int, default=None, help="Override Cycles samples per pixel.")
    parser.add_argument("--propagate-distance", type=float, default=30.0, help="Total x displacement in propagating mode (default: 30.0).")
    parser.add_argument("--propagate-cycles", type=float, default=4.0, help="Number of 720-deg (4*pi) belt-trick cycles (default: 4.0).")
    parser.add_argument("--r-lab", type=float, default=46.0, help="Outer fixed lab sphere radius for propagating mode (default: 46.0).")
    parser.add_argument("--r-shell", type=float, default=14.5, help="Homotopy shell transition radius for propagating mode (default: 14.5).")
    parser.add_argument("--web-samples", type=int, default=144, help="Spline sample points per strand when exporting web data (default: 144).")
    parser.add_argument("--dense-verify-frames", type=int, default=0, help="Optional dense verification frame count (e.g. 480) during web export.")
    parser.add_argument(
        "--export-web-data",
        nargs="?",
        const="__DEFAULT__",
        default=None,
        help="Export compact quantized Int16 JSON + ES module JS trajectory (optional directory path).",
    )
    parser.add_argument("--blender-bin", type=str, default=os.environ.get("BLENDER_BIN", "blender"))
    parser.add_argument("--ffmpeg-bin", type=str, default=os.environ.get("FFMPEG_BIN", "ffmpeg"))
    parser.add_argument("--verify-only", action="store_true", help="Only run geometry/topology/C++ clearance checks without Blender.")
    args = parser.parse_args()
    run_pipeline(args)


if __name__ == "__main__":
    main()
