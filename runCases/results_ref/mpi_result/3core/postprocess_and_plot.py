#!/usr/bin/env python3
"""
Read merged tmpEB / tmpJ / tmpEN GAPSIO files from this directory,
dump every timestep to post/<var>_t####.npy, then produce the same
set of figures that visualize_post.py generates for the reference run.

Usage (run from any directory):
    python3 postprocess_and_plot.py
    python3 postprocess_and_plot.py --post-dir ./post --out-dir ./post/figures
"""
from __future__ import annotations

import argparse
import contextlib
import glob
import io
import os
import re
import sys

import numpy as np

# ── Paths ─────────────────────────────────────────────────────────────────────
HERE = os.path.abspath(os.path.dirname(__file__))
# 1core → mpi_result → results → runCases → symPIC  (4 levels up)
REPO = os.path.abspath(os.path.join(HERE, os.pardir, os.pardir, os.pardir, os.pardir))
CGAPSIO_DIR = os.path.join(REPO, "cgapsio")

sys.path.insert(0, CGAPSIO_DIR)
from pygapsio3 import GAPS_IO_GetDim, GAPS_IO_GetNumTimesteps, GAPS_IO_Load_TimeStep  # noqa: E402

# ── Helpers ───────────────────────────────────────────────────────────────────

def _quiet(fn, *args, **kwargs):
    """Call a pygapsio3 function while suppressing its stdout chatter."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        return fn(*args, **kwargs)


def _natural_sort_key(path: str) -> tuple:
    base = os.path.basename(path)
    m = re.search(r"_t(\d+)\.npy$", base)
    return (0, int(m.group(1))) if m else (1, base)


def _mid(n: int) -> int:
    return max(0, min(n - 1, n // 2))


def _safe_div(num: np.ndarray, den: np.ndarray, thresh: float = 1e-30) -> np.ndarray:
    return np.divide(num, den, out=np.zeros_like(num, dtype=np.float64), where=den > thresh)


def _stats(arr: np.ndarray) -> str:
    a = np.asarray(arr, dtype=np.float64)
    return (f"min={float(np.min(a)):.6g}  max={float(np.max(a)):.6g}"
            f"  mean={float(np.mean(a)):.6g}  std={float(np.std(a)):.6g}")


# ── Step 1: dump GAPSIO → .npy ────────────────────────────────────────────────

VARIABLES = ["tmpEB", "tmpJ", "tmpEN"]


def dump_variable(var: str, post_dir: str) -> list[tuple[int, np.ndarray]]:
    """Load every timestep of *var* from HERE and save as .npy; return list of (t, array)."""
    fpath = os.path.join(HERE, var)
    if not os.path.exists(fpath):
        print(f"[skip] {var}: file not found ({fpath})")
        return []

    nt = _quiet(GAPS_IO_GetNumTimesteps, fpath)
    dim = _quiet(GAPS_IO_GetDim, fpath)
    print(f"[dump] {var}: dim={dim}  timesteps={nt}")

    result: list[tuple[int, np.ndarray]] = []
    for t in range(nt):
        arr = np.asarray(_quiet(GAPS_IO_Load_TimeStep, fpath, t))
        out_path = os.path.join(post_dir, f"{var}_t{t:04d}.npy")
        np.save(out_path, arr)
        print(f"       t={t:4d}  shape={arr.shape}  min={arr.min():.4g}  max={arr.max():.4g}")
        result.append((t, arr))
    return result


# ── Step 2: plotting utilities (mirror of visualize_post.py) ──────────────────

try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    _HAS_MPL = True
except ImportError:
    _HAS_MPL = False
    print("WARNING: matplotlib not available — skipping figures", file=sys.stderr)


def _imshow_sym(ax, data2d: np.ndarray, title: str, cmap: str = "RdBu_r") -> None:
    vmax = float(np.max(np.abs(data2d)))
    vmin = -vmax if vmax > 0 else -1.0
    im = ax.imshow(data2d, origin="lower", aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    plt.colorbar(im, ax=ax, fraction=0.046)


def _imshow_pos(ax, data2d: np.ndarray, title: str, cmap: str = "viridis") -> None:
    im = ax.imshow(data2d, origin="lower", aspect="auto", cmap=cmap)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    plt.colorbar(im, ax=ax, fraction=0.046)


def _field_slice(ax, arr3d: np.ndarray, title: str,
                 cmap: str = "RdBu_r", symmetric: bool = True) -> None:
    zc = _mid(arr3d.shape[0])
    sl = arr3d[zc]
    vmin, vmax = float(sl.min()), float(sl.max())
    if symmetric and vmin < 0 < vmax:
        m = max(abs(vmin), abs(vmax))
        vmin, vmax = -m, m
    im = ax.imshow(sl, origin="lower", aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("x index")
    ax.set_ylabel("y index")
    plt.colorbar(im, ax=ax, fraction=0.046)


def _vec_mag(v: np.ndarray) -> np.ndarray:
    return np.sqrt(np.sum(v ** 2, axis=-1))


def _mean_vel(EN: np.ndarray):
    N = np.maximum(EN[:, :, :, 6], 0.0)
    return (_safe_div(EN[:, :, :, 3], N),
            _safe_div(EN[:, :, :, 4], N),
            _safe_div(EN[:, :, :, 5], N))


def _thermal_vel(EN: np.ndarray):
    N = np.maximum(EN[:, :, :, 6], 0.0)
    return (_safe_div(EN[:, :, :, 0], N),
            _safe_div(EN[:, :, :, 1], N),
            _safe_div(EN[:, :, :, 2], N))


# ── Step 3: figure generation (same as visualize_post.py) ────────────────────

def plot_eb(eb: list[tuple[int, np.ndarray]], out_dir: str) -> None:
    if not _HAS_MPL or not eb:
        return
    e_snap = b_snap = None
    for t, a in eb:
        if a.ndim != 4 or a.shape[-1] != 3:
            continue
        if t % 2 == 0:
            e_snap = a
        else:
            b_snap = a

    fig, axes = plt.subplots(2, 2, figsize=(10, 9))
    fig.suptitle("tmpEB: mid-z slice  (even t → E,  odd t → B)")
    if e_snap is not None:
        _field_slice(axes[0, 0], _vec_mag(e_snap), "|E| (last even t)", cmap="viridis", symmetric=False)
        _field_slice(axes[0, 1], e_snap[:, :, :, 0], "Ex (last even t)")
    if b_snap is not None:
        _field_slice(axes[1, 0], _vec_mag(b_snap), "|B| (last odd t)", cmap="viridis", symmetric=False)
        _field_slice(axes[1, 1], b_snap[:, :, :, 0], "Bx (last odd t)")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "tmpEB_slices.png"), dpi=150)
    plt.close()

    means_e: list[tuple[int, float]] = []
    means_b: list[tuple[int, float]] = []
    for t, a in eb:
        if a.ndim != 4:
            continue
        m = float(np.mean(_vec_mag(a)))
        (means_e if t % 2 == 0 else means_b).append((t, m))
    if means_e or means_b:
        fig, ax = plt.subplots(figsize=(8, 4))
        if means_e:
            ax.plot([x[0] for x in means_e], [x[1] for x in means_e], "o-", label="mean |E| (even t)")
        if means_b:
            ax.plot([x[0] for x in means_b], [x[1] for x in means_b], "s-", label="mean |B| (odd t)")
        ax.set_xlabel("file timestep index")
        ax.set_ylabel("domain mean")
        ax.set_title("tmpEB: mean |field| vs timestep index")
        ax.legend()
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "tmpEB_timeseries.png"), dpi=150)
        plt.close()


def plot_j(jj: list[tuple[int, np.ndarray]], out_dir: str) -> None:
    if not _HAS_MPL or not jj:
        return
    t_last, J = jj[-1]
    if J.ndim == 4 and J.shape[-1] == 3:
        fig, axes = plt.subplots(1, 3, figsize=(12, 4))
        fig.suptitle(f"tmpJ: mid-z slice (last t={t_last})")
        for i, name in enumerate(("Jx", "Jy", "Jz")):
            _field_slice(axes[i], J[:, :, :, i], name)
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "tmpJ_slices.png"), dpi=150)
        plt.close()

        fig, ax = plt.subplots(figsize=(8, 4))
        xs, ys = [], []
        for t, a in jj:
            if a.ndim == 4:
                xs.append(t)
                ys.append(float(np.mean(_vec_mag(a))))
        ax.plot(xs, ys, "o-")
        ax.set_xlabel("timestep index")
        ax.set_ylabel("mean |J|")
        ax.set_title("tmpJ: domain mean |J|")
        ax.grid(True, alpha=0.3)
        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "tmpJ_timeseries.png"), dpi=150)
        plt.close()


def plot_en(en: list[tuple[int, np.ndarray]], out_dir: str) -> None:
    if not _HAS_MPL or not en:
        return
    valid = [(t, a) for t, a in en if a.ndim == 4 and a.shape[-1] >= 7]
    if not valid:
        return
    t_last, EN = valid[-1]
    zc = _mid(EN.shape[0])
    N = np.maximum(EN[:, :, :, 6], 0.0)
    Ekin = EN[:, :, :, 0] + EN[:, :, :, 1] + EN[:, :, :, 2]
    vx_m = _safe_div(EN[:, :, :, 3], N)

    fig, axes = plt.subplots(2, 2, figsize=(10, 9))
    fig.suptitle(f"tmpEN: mid-z slice (last t={t_last})")
    im0 = axes[0, 0].imshow(np.log10(N[zc] + 1e-30), origin="lower", aspect="auto", cmap="inferno")
    axes[0, 0].set_title("log10(N+ε) particle count")
    axes[0, 0].set_xlabel("x"); axes[0, 0].set_ylabel("y")
    plt.colorbar(im0, ax=axes[0, 0], fraction=0.046)
    im1 = axes[0, 1].imshow(Ekin[zc], origin="lower", aspect="auto", cmap="viridis")
    axes[0, 1].set_title("Ekin = Σ 0.5m(vx²+vy²+vz²)")
    plt.colorbar(im1, ax=axes[0, 1], fraction=0.046)
    im2 = axes[1, 0].imshow(vx_m[zc], origin="lower", aspect="auto", cmap="RdBu_r")
    axes[1, 0].set_title("mean vx (Σvx / N)")
    plt.colorbar(im2, ax=axes[1, 0], fraction=0.046)
    s = Ekin + 1e-300
    im3 = axes[1, 1].imshow(EN[zc, :, :, 0] / s[zc], origin="lower", aspect="auto",
                             cmap="coolwarm", vmin=0, vmax=1)
    axes[1, 1].set_title("Kinetic fraction: Ex / Ekin")
    plt.colorbar(im3, ax=axes[1, 1], fraction=0.046)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "tmpEN_slices.png"), dpi=150)
    plt.close()

    fig, ax1 = plt.subplots(figsize=(8, 4))
    ts, tEkin, tN = [], [], []
    for t, a in valid:
        ts.append(t)
        tEkin.append(float(np.sum(a[:, :, :, 0] + a[:, :, :, 1] + a[:, :, :, 2])))
        tN.append(float(np.sum(a[:, :, :, 6])))
    ax1.plot(ts, tEkin, "o-", color="C0", label="sum Ekin (domain)")
    ax1.set_xlabel("timestep index")
    ax1.set_ylabel("sum Ekin", color="C0")
    ax1.tick_params(axis="y", labelcolor="C0")
    ax2 = ax1.twinx()
    ax2.plot(ts, tN, "s--", color="C1", label="sum N")
    ax2.set_ylabel("sum N", color="C1")
    ax2.tick_params(axis="y", labelcolor="C1")
    ax1.set_title("tmpEN: global sums vs time")
    ax1.grid(True, alpha=0.3)
    fig.legend(loc="upper right", bbox_to_anchor=(0.98, 0.95))
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "tmpEN_timeseries.png"), dpi=150)
    plt.close()

    # --- velocity figures ---
    vx, vy, vz = _mean_vel(EN)
    tx, ty, tz = _thermal_vel(EN)
    vmag = np.sqrt(vx ** 2 + vy ** 2 + vz ** 2)
    x_idx = np.arange(EN.shape[2])
    yc = _mid(EN.shape[1])

    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    fig.suptitle(f"Mean drift velocity: mid-z slice (last t={t_last})")
    for ax, arr, lbl in zip(axes[0], (vx[zc], vy[zc], vz[zc]),
                             ("mean vx", "mean vy", "mean vz")):
        _imshow_sym(ax, arr, lbl)
    _imshow_pos(axes[1, 0], vmag[zc], "|v_mean|", cmap="plasma")
    _imshow_sym(axes[1, 1], vx[yc].T, "mean vx: mid-y (z vs x)")
    axes[1, 1].set_xlabel("x"); axes[1, 1].set_ylabel("z")
    _imshow_sym(axes[1, 2], vy[yc].T, "mean vy: mid-y (z vs x)")
    axes[1, 2].set_xlabel("x"); axes[1, 2].set_ylabel("z")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_slices.png"), dpi=150)
    plt.close()

    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    fig.suptitle(f"Thermal proxy Ti = Ekin_i/N: mid-z slice (last t={t_last})")
    for ax, arr, lbl in zip(axes, (tx[zc], ty[zc], tz[zc]),
                              ("Tx = Ekin_x/N", "Ty = Ekin_y/N", "Tz = Ekin_z/N")):
        _imshow_pos(ax, arr, lbl, cmap="inferno")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "temperature_slices.png"), dpi=150)
    plt.close()

    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    fig.suptitle(f"Radial (x) profiles: y,z-averaged (last t={t_last})")
    for ax, arr, lbl, color in zip(axes[0], (vx, vy, vz),
                                    ("mean vx(x)", "mean vy(x)", "mean vz(x)"),
                                    ("C0", "C1", "C2")):
        ax.plot(x_idx, arr.mean(axis=(0, 1)), color=color)
        ax.axhline(0, color="k", linewidth=0.6, linestyle="--")
        ax.set_xlabel("x index"); ax.set_ylabel("mean velocity")
        ax.set_title(lbl, fontsize=9); ax.grid(True, alpha=0.3)
    for ax, arr, lbl, color in zip(axes[1], (tx, ty, tz),
                                    ("Tx(x)", "Ty(x)", "Tz(x)"),
                                    ("C3", "C4", "C5")):
        ax.plot(x_idx, arr.mean(axis=(0, 1)), color=color)
        ax.set_xlabel("x index"); ax.set_ylabel("Ekin_i / N")
        ax.set_title(lbl, fontsize=9); ax.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_profiles.png"), dpi=150)
    plt.close()

    T_par = tx; T_perp = (ty + tz) * 0.5
    aniso = _safe_div(T_par, T_perp + 1e-300)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    fig.suptitle(f"Velocity anisotropy: mid-z slice (last t={t_last})")
    _imshow_pos(axes[0], aniso[zc], "Tx / T_perp (par/perp)", cmap="coolwarm")
    _imshow_sym(axes[1], (T_par - T_perp)[zc], "Tx − T_perp")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_anisotropy.png"), dpi=150)
    plt.close()

    ts_idx, mvx_t, mvy_t, mvz_t = [], [], [], []
    ts_idx2, mtx_t, mty_t, mtz_t = [], [], [], []
    for t, a in valid:
        vxt, vyt, vzt = _mean_vel(a)
        txt, tyt, tzt = _thermal_vel(a)
        ts_idx.append(t)
        mvx_t.append(float(np.mean(vxt))); mvy_t.append(float(np.mean(vyt)))
        mvz_t.append(float(np.mean(vzt)))
        ts_idx2.append(t)
        mtx_t.append(float(np.mean(txt))); mty_t.append(float(np.mean(tyt)))
        mtz_t.append(float(np.mean(tzt)))
    fig, (ax_v, ax_t) = plt.subplots(1, 2, figsize=(13, 4))
    ax_v.plot(ts_idx, mvx_t, "o-", label="<vx>")
    ax_v.plot(ts_idx, mvy_t, "s-", label="<vy>")
    ax_v.plot(ts_idx, mvz_t, "^-", label="<vz>")
    ax_v.axhline(0, color="k", linewidth=0.6, linestyle="--")
    ax_v.set_xlabel("timestep index"); ax_v.set_ylabel("domain-mean drift")
    ax_v.set_title("Mean bulk drift velocity vs time"); ax_v.legend(); ax_v.grid(True, alpha=0.3)
    ax_t.plot(ts_idx2, mtx_t, "o-", label="Tx")
    ax_t.plot(ts_idx2, mty_t, "s-", label="Ty")
    ax_t.plot(ts_idx2, mtz_t, "^-", label="Tz")
    ax_t.set_xlabel("timestep index"); ax_t.set_ylabel("Ekin_i / N")
    ax_t.set_title("Thermal temperature proxy vs time"); ax_t.legend(); ax_t.grid(True, alpha=0.3)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_timeseries.png"), dpi=150)
    plt.close()

    x_flat = np.broadcast_to(x_idx[np.newaxis, :],
                              (EN.shape[1], EN.shape[2])).ravel()
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    fig.suptitle(f"Phase-space proxy: per-cell mean v vs x (last t={t_last}, mid-z)")
    for ax, v_flat, lbl in zip(axes,
                                (vx[zc].ravel(), vy[zc].ravel(), vz[zc].ravel()),
                                ("mean vx vs x", "mean vy vs x", "mean vz vs x")):
        ax.scatter(x_flat, v_flat, s=4, alpha=0.5, rasterized=True)
        ax.axhline(0, color="r", linewidth=0.7, linestyle="--")
        ax.set_xlabel("x index"); ax.set_ylabel("mean velocity")
        ax.set_title(lbl, fontsize=9); ax.grid(True, alpha=0.2)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_phase_proxy.png"), dpi=150)
    plt.close()


# ── Main ──────────────────────────────────────────────────────────────────────

def main() -> None:
    ap = argparse.ArgumentParser(
        description="Dump GAPSIO data to .npy and produce visualisation figures."
    )
    ap.add_argument("--post-dir", default=os.path.join(HERE, "post"),
                    help="Output directory for .npy files (default: ./post)")
    ap.add_argument("--out-dir", default=None,
                    help="Figure directory (default: <post-dir>/figures)")
    args = ap.parse_args()

    post_dir = os.path.abspath(args.post_dir)
    out_dir = os.path.abspath(args.out_dir) if args.out_dir else os.path.join(post_dir, "figures")
    os.makedirs(post_dir, exist_ok=True)
    os.makedirs(out_dir, exist_ok=True)

    print(f"[info] HERE      = {HERE}")
    print(f"[info] REPO      = {REPO}")
    print(f"[info] CGAPSIO   = {CGAPSIO_DIR}")
    print(f"[info] post_dir  = {post_dir}")
    print(f"[info] out_dir   = {out_dir}\n")

    eb = dump_variable("tmpEB", post_dir)
    jj = dump_variable("tmpJ",  post_dir)
    en = dump_variable("tmpEN", post_dir)

    total = sum(len(x) for x in (eb, jj, en))
    if total == 0:
        print("[fatal] No merged tmp* files found in", HERE, file=sys.stderr)
        print("        Run the simulation and merge shards first (merge_and_compare.py).",
              file=sys.stderr)
        sys.exit(1)

    print(f"\n[post] saved {total} arrays to {post_dir}")
    print("[plot] generating figures ...")

    plot_eb(eb, out_dir)
    plot_j(jj, out_dir)
    plot_en(en, out_dir)

    figs = sorted(glob.glob(os.path.join(out_dir, "*.png")))
    print(f"[done] {len(figs)} figure(s) written to {out_dir}")
    for f in figs:
        print(f"       {os.path.relpath(f, HERE)}")


if __name__ == "__main__":
    main()
