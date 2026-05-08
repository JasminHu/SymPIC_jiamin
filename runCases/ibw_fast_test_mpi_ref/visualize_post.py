#!/usr/bin/env python3
"""
Visualize SymPIC post-processed .npy files in ibw_fast_test/post/.

Assumes arrays from pygapsio3 GAPS_IO_Load_TimeStep:
  tmpEB: (Z, Y, X, 3) — even timestep index = E (Ex,Ey,Ez), odd = B (Bx,By,Bz)
  tmpJ:  (Z, Y, X, 3) — Jx, Jy, Jz
  tmpEN: (Z, Y, X, 7) — see kernels/particle_iter.kernel_.scmc dump_ene_num:
         0,1,2: sum 0.5*m*vx^2, vy^2, vz^2
         3,4,5: sum vx, vy, vz
         6: particle count

Output: PNG figures under <post_dir>/figures/, and a detailed text report on stdout
(min/max/mean/std per field and timestep; global sums for tmpEN).
"""

from __future__ import annotations

import argparse
import glob
import os
import re
import sys

import numpy as np

try:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError as e:
    print("Need matplotlib and numpy: pip install matplotlib numpy", file=sys.stderr)
    raise SystemExit(1) from e


def _natural_sort_key(path: str) -> tuple:
    base = os.path.basename(path)
    m = re.search(r"_t(\d+)\.npy$", base)
    return (0, int(m.group(1))) if m else (1, base)


def load_series(post_dir: str, prefix: str) -> list[tuple[int, np.ndarray]]:
    pattern = os.path.join(post_dir, f"{prefix}_t*.npy")
    paths = sorted(glob.glob(pattern), key=_natural_sort_key)
    out: list[tuple[int, np.ndarray]] = []
    for p in paths:
        m = re.search(r"_t(\d+)\.npy$", os.path.basename(p))
        if not m:
            continue
        t = int(m.group(1))
        out.append((t, np.load(p)))
    return out


def mid_index(n: int) -> int:
    return max(0, min(n - 1, n // 2))


def plot_field_magnitude_slice(
    ax,
    arr: np.ndarray,
    title: str,
    cmap: str = "RdBu_r",
    symmetric: bool = True,
) -> None:
    """arr: (Z,Y,X) scalar field — show mid-Z slice as (Y,X)."""
    if arr.ndim != 3:
        raise ValueError(f"expected 3D, got {arr.shape}")
    zc = mid_index(arr.shape[0])
    sl = arr[zc, :, :]
    vmin, vmax = float(sl.min()), float(sl.max())
    if symmetric and vmin < 0 < vmax:
        m = max(abs(vmin), abs(vmax))
        vmin, vmax = -m, m
    im = ax.imshow(
        sl,
        origin="lower",
        aspect="auto",
        cmap=cmap,
        vmin=vmin,
        vmax=vmax,
    )
    ax.set_title(title)
    ax.set_xlabel("x index")
    ax.set_ylabel("y index")
    plt.colorbar(im, ax=ax, fraction=0.046)


def vec3_magnitude(v: np.ndarray) -> np.ndarray:
    """v: (Z,Y,X,3) -> |v|"""
    return np.sqrt(np.sum(v**2, axis=-1))


def _stats_line(arr: np.ndarray) -> str:
    a = np.asarray(arr, dtype=np.float64)
    return (
        f"min={float(np.min(a)):.6g}, max={float(np.max(a)):.6g}, "
        f"mean={float(np.mean(a)):.6g}, std={float(np.std(a)):.6g}"
    )


def _human_bytes(n: int) -> str:
    if n >= 1024**3:
        return f"{n / 1024**3:.3f} GiB"
    if n >= 1024**2:
        return f"{n / 1024**2:.3f} MiB"
    if n >= 1024:
        return f"{n / 1024:.3f} KiB"
    return f"{n} B"


def _series_paths(post_dir: str, prefix: str) -> list[str]:
    pattern = os.path.join(post_dir, f"{prefix}_t*.npy")
    return sorted(glob.glob(pattern), key=_natural_sort_key)


def _print_series_header(title: str) -> None:
    sep = "=" * 64
    print(f"\n{sep}\n{title}\n{sep}")


def _print_truncated_timesteps(
    lines: list[str], max_lines: int = 20, head: int = 8, tail: int = 8
) -> None:
    n = len(lines)
    if n <= max_lines:
        for ln in lines:
            print(ln)
        return
    for ln in lines[:head]:
        print(ln)
    print(f"  ... ({n - head - tail} timestep line(s) omitted) ...")
    for ln in lines[-tail:]:
        print(ln)


def print_data_report(
    post_dir: str,
    out_dir: str,
    eb: list[tuple[int, np.ndarray]],
    jj: list[tuple[int, np.ndarray]],
    en: list[tuple[int, np.ndarray]],
) -> None:
    """Print dtype/shape/stats for loaded series (stdout)."""
    print("\n" + "#" * 64)
    print("# Post-processed field report")
    print("#" * 64)
    print(f"post_dir: {post_dir}")
    print(f"out_dir:  {out_dir}")

    # --- tmpEB ---
    _print_series_header("tmpEB (even t → E field; odd t → B field)")
    paths = _series_paths(post_dir, "tmpEB")
    if not eb:
        print("  (no tmpEB_t*.npy files loaded)")
    else:
        print(f"  matched files: {len(paths)}")
        if paths:
            print(f"  example path: {paths[0]}")
        t0, a0 = eb[0]
        print(f"  array shape (Z,Y,X,comp): {a0.shape}, dtype: {a0.dtype}")
        print(f"  per-array memory: {_human_bytes(int(a0.nbytes))}")
        lines: list[str] = []
        for t, a in eb:
            if a.ndim != 4 or a.shape[-1] != 3:
                lines.append(f"    t={t:4d}  SKIP shape={a.shape} (expected (Z,Y,X,3))")
                continue
            mag = vec3_magnitude(a)
            kind = "E" if t % 2 == 0 else "B"
            comp_names = ("Ex", "Ey", "Ez") if kind == "E" else ("Bx", "By", "Bz")
            lines.append(
                f"    t={t:4d}  {kind}  |field| {_stats_line(mag)}"
            )
            for ci, cn in enumerate(comp_names):
                lines.append(f"           {cn}: {_stats_line(a[:, :, :, ci])}")
        _print_truncated_timesteps(lines)

    # --- tmpJ ---
    _print_series_header("tmpJ (current density Jx, Jy, Jz)")
    paths_j = _series_paths(post_dir, "tmpJ")
    if not jj:
        print("  (no tmpJ_t*.npy files loaded)")
    else:
        print(f"  matched files: {len(paths_j)}")
        if paths_j:
            print(f"  example path: {paths_j[0]}")
        _, j0 = jj[0]
        print(f"  array shape (Z,Y,X,comp): {j0.shape}, dtype: {j0.dtype}")
        print(f"  per-array memory: {_human_bytes(int(j0.nbytes))}")
        lines_j: list[str] = []
        for t, J in jj:
            if J.ndim != 4 or J.shape[-1] != 3:
                lines_j.append(f"    t={t:4d}  SKIP shape={J.shape}")
                continue
            mag = vec3_magnitude(J)
            lines_j.append(f"    t={t:4d}  |J| {_stats_line(mag)}")
            for i, name in enumerate(("Jx", "Jy", "Jz")):
                lines_j.append(f"           {name}: {_stats_line(J[:, :, :, i])}")
        _print_truncated_timesteps(lines_j)

    # --- tmpEN ---
    _print_series_header("tmpEN (channels 0–2 kinetic, 3–5 sum v, 6 count)")
    paths_en = _series_paths(post_dir, "tmpEN")
    if not en:
        print("  (no tmpEN_t*.npy files loaded)")
    else:
        print(f"  matched files: {len(paths_en)}")
        if paths_en:
            print(f"  example path: {paths_en[0]}")
        _, e0 = en[0]
        print(f"  array shape (Z,Y,X,chan): {e0.shape}, dtype: {e0.dtype}")
        print(f"  per-array memory: {_human_bytes(int(e0.nbytes))}")
        ch_labels = (
            "0.5*m*vx^2",
            "0.5*m*vy^2",
            "0.5*m*vz^2",
            "sum vx",
            "sum vy",
            "sum vz",
            "N (count)",
        )
        lines_en: list[str] = []
        for t, EN in en:
            if EN.ndim != 4 or EN.shape[-1] < 7:
                lines_en.append(f"    t={t:4d}  SKIP shape={EN.shape} (need last dim >= 7)")
                continue
            N = np.maximum(EN[:, :, :, 6], 0.0)
            Ekin = EN[:, :, :, 0] + EN[:, :, :, 1] + EN[:, :, :, 2]
            vx_m = np.divide(
                EN[:, :, :, 3],
                N,
                out=np.zeros_like(N),
                where=N > 1e-30,
            )
            lines_en.append(f"    t={t:4d}  Ekin (sum 3 kin ch): {_stats_line(Ekin)}")
            lines_en.append(f"             N: {_stats_line(N)}")
            lines_en.append(f"             mean vx (sum vx / N, safe): {_stats_line(vx_m)}")
            for ci, lab in enumerate(ch_labels):
                lines_en.append(f"             ch{ci} {lab}: {_stats_line(EN[:, :, :, ci])}")
            sum_ekin = float(np.sum(Ekin))
            sum_n = float(np.sum(N))
            lines_en.append(
                f"             GLOBAL sum Ekin={sum_ekin:.6g}, sum N={sum_n:.6g}"
            )
        _print_truncated_timesteps(lines_en, max_lines=100)

    print("\n" + "#" * 64 + "\n")


def _safe_div(num: np.ndarray, den: np.ndarray, thresh: float = 1e-30) -> np.ndarray:
    """Element-wise safe division; returns 0 where den < thresh."""
    return np.divide(num, den, out=np.zeros_like(num, dtype=np.float64), where=den > thresh)


def _imshow_sym(ax, data2d: np.ndarray, title: str, cmap: str = "RdBu_r") -> None:
    """Plot 2-D array with symmetric colour range and a colourbar."""
    vmax = float(np.max(np.abs(data2d)))
    vmin = -vmax if vmax > 0 else -1.0
    im = ax.imshow(data2d, origin="lower", aspect="auto", cmap=cmap, vmin=vmin, vmax=vmax)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    plt.colorbar(im, ax=ax, fraction=0.046)


def _imshow_pos(ax, data2d: np.ndarray, title: str, cmap: str = "viridis") -> None:
    """Plot non-negative 2-D array."""
    im = ax.imshow(data2d, origin="lower", aspect="auto", cmap=cmap)
    ax.set_title(title, fontsize=9)
    ax.set_xlabel("x")
    ax.set_ylabel("y")
    plt.colorbar(im, ax=ax, fraction=0.046)


def _mean_velocities(EN: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return per-cell mean vx, vy, vz from tmpEN array (Z,Y,X,7)."""
    N = np.maximum(EN[:, :, :, 6], 0.0)
    vx = _safe_div(EN[:, :, :, 3], N)
    vy = _safe_div(EN[:, :, :, 4], N)
    vz = _safe_div(EN[:, :, :, 5], N)
    return vx, vy, vz


def _thermal_velocities(EN: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return per-cell temperature proxy T_i = Ekin_i/N for i=x,y,z."""
    N = np.maximum(EN[:, :, :, 6], 0.0)
    tx = _safe_div(EN[:, :, :, 0], N)
    ty = _safe_div(EN[:, :, :, 1], N)
    tz = _safe_div(EN[:, :, :, 2], N)
    return tx, ty, tz


def _plot_velocity_figures(
    en: list[tuple[int, np.ndarray]],
    out_dir: str,
) -> None:
    """Generate all velocity-related figures from tmpEN data."""

    valid = [(t, a) for t, a in en if a.ndim == 4 and a.shape[-1] >= 7]
    if not valid:
        return

    t_last, EN_last = valid[-1]
    zc = mid_index(EN_last.shape[0])
    yc = mid_index(EN_last.shape[1])

    vx, vy, vz = _mean_velocities(EN_last)
    tx, ty, tz = _thermal_velocities(EN_last)
    vmag = np.sqrt(vx**2 + vy**2 + vz**2)

    # ---- Fig 1: Mean velocity components, mid-z slice (3×2) ---- #
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    fig.suptitle(f"Mean drift velocity: mid-z slice (last t={t_last})")
    for ax, arr, lbl in zip(
        axes[0],
        (vx[zc], vy[zc], vz[zc]),
        ("mean vx (bulk drift)", "mean vy (bulk drift)", "mean vz (bulk drift)"),
    ):
        _imshow_sym(ax, arr, lbl)
    _imshow_pos(axes[1, 0], vmag[zc], "|v_mean| = sqrt(vx²+vy²+vz²)", cmap="plasma")
    _imshow_sym(axes[1, 1], vx[yc].T, "mean vx: mid-y slice (z vs x)", cmap="RdBu_r")
    axes[1, 1].set_xlabel("x")
    axes[1, 1].set_ylabel("z")
    _imshow_sym(axes[1, 2], vy[yc].T, "mean vy: mid-y slice (z vs x)", cmap="RdBu_r")
    axes[1, 2].set_xlabel("x")
    axes[1, 2].set_ylabel("z")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_slices.png"), dpi=150)
    plt.close()

    # ---- Fig 2: Thermal velocity proxy (temperature) mid-z slice (3×1) ---- #
    fig, axes = plt.subplots(1, 3, figsize=(13, 4))
    fig.suptitle(f"Thermal proxy Ti = Ekin_i/N: mid-z slice (last t={t_last})")
    for ax, arr, lbl, cmap in zip(
        axes,
        (tx[zc], ty[zc], tz[zc]),
        ("Tx = Ekin_x/N", "Ty = Ekin_y/N", "Tz = Ekin_z/N"),
        ("inferno", "inferno", "inferno"),
    ):
        _imshow_pos(ax, arr, lbl, cmap=cmap)
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "temperature_slices.png"), dpi=150)
    plt.close()

    # ---- Fig 3: X-direction radial profiles (y,z averaged) ---- #
    fig, axes = plt.subplots(2, 3, figsize=(14, 8))
    fig.suptitle(f"Radial (x) profiles: y,z-averaged (last t={t_last})")
    x_idx = np.arange(EN_last.shape[2])

    for ax, arr, lbl, color in zip(
        axes[0],
        (vx, vy, vz),
        ("mean vx(x)", "mean vy(x)", "mean vz(x)"),
        ("C0", "C1", "C2"),
    ):
        profile = float_profile = arr.mean(axis=(0, 1))  # average over z,y → shape (X,)
        ax.plot(x_idx, profile, color=color)
        ax.axhline(0, color="k", linewidth=0.6, linestyle="--")
        ax.set_xlabel("x index")
        ax.set_ylabel("mean velocity")
        ax.set_title(lbl, fontsize=9)
        ax.grid(True, alpha=0.3)

    for ax, arr, lbl, color in zip(
        axes[1],
        (tx, ty, tz),
        ("Tx(x) = Ekin_x/N", "Ty(x) = Ekin_y/N", "Tz(x) = Ekin_z/N"),
        ("C3", "C4", "C5"),
    ):
        profile = arr.mean(axis=(0, 1))
        ax.plot(x_idx, profile, color=color)
        ax.set_xlabel("x index")
        ax.set_ylabel("Ekin_i / N")
        ax.set_title(lbl, fontsize=9)
        ax.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_profiles.png"), dpi=150)
    plt.close()

    # ---- Fig 4: Velocity anisotropy T_parallel / T_perp  ---- #
    # Define Tx as parallel (x is radial), Ty+Tz as perpendicular proxy
    T_par = tx
    T_perp = (ty + tz) * 0.5
    aniso = _safe_div(T_par, T_perp + 1e-300)
    fig, axes = plt.subplots(1, 2, figsize=(10, 4))
    fig.suptitle(f"Velocity anisotropy: mid-z slice (last t={t_last})")
    _imshow_pos(axes[0], aniso[zc], "Tx / T_perp (par/perp anisotropy)", cmap="coolwarm")
    diff = T_par - T_perp
    _imshow_sym(axes[1], diff[zc], "Tx - T_perp", cmap="RdBu_r")
    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_anisotropy.png"), dpi=150)
    plt.close()

    # ---- Fig 5: Time series of domain-mean velocities ---- #
    ts_idx, mean_vx_t, mean_vy_t, mean_vz_t = [], [], [], []
    ts_idx2, mean_tx_t, mean_ty_t, mean_tz_t = [], [], [], []
    for t, a in valid:
        vxt, vyt, vzt = _mean_velocities(a)
        txt, tyt, tzt = _thermal_velocities(a)
        ts_idx.append(t)
        mean_vx_t.append(float(np.mean(vxt)))
        mean_vy_t.append(float(np.mean(vyt)))
        mean_vz_t.append(float(np.mean(vzt)))
        ts_idx2.append(t)
        mean_tx_t.append(float(np.mean(txt)))
        mean_ty_t.append(float(np.mean(tyt)))
        mean_tz_t.append(float(np.mean(tzt)))

    fig, (ax_v, ax_t) = plt.subplots(1, 2, figsize=(13, 4))

    ax_v.plot(ts_idx, mean_vx_t, "o-", label="<vx>")
    ax_v.plot(ts_idx, mean_vy_t, "s-", label="<vy>")
    ax_v.plot(ts_idx, mean_vz_t, "^-", label="<vz>")
    ax_v.axhline(0, color="k", linewidth=0.6, linestyle="--")
    ax_v.set_xlabel("timestep index")
    ax_v.set_ylabel("domain-mean drift velocity")
    ax_v.set_title("Mean bulk drift velocity vs time")
    ax_v.legend()
    ax_v.grid(True, alpha=0.3)

    ax_t.plot(ts_idx2, mean_tx_t, "o-", label="Tx = Ekin_x/N")
    ax_t.plot(ts_idx2, mean_ty_t, "s-", label="Ty = Ekin_y/N")
    ax_t.plot(ts_idx2, mean_tz_t, "^-", label="Tz = Ekin_z/N")
    ax_t.set_xlabel("timestep index")
    ax_t.set_ylabel("Ekin_i / N (temperature proxy)")
    ax_t.set_title("Thermal temperature proxy vs time")
    ax_t.legend()
    ax_t.grid(True, alpha=0.3)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_timeseries.png"), dpi=150)
    plt.close()

    # ---- Fig 6: Phase-space proxy — vx vs x (scatter of per-cell mean) ---- #
    fig, axes = plt.subplots(1, 3, figsize=(14, 4))
    fig.suptitle(f"Phase-space proxy: per-cell mean v vs position (last t={t_last}, mid-z row)")
    x_coords = np.tile(x_idx, EN_last.shape[1])   # broadcast over y
    vx_flat = vx[zc].ravel()
    vy_flat = vy[zc].ravel()
    vz_flat = vz[zc].ravel()
    x_flat  = np.broadcast_to(
        x_idx[np.newaxis, :], (EN_last.shape[1], EN_last.shape[2])
    ).ravel()

    for ax, v_flat, lbl in zip(
        axes,
        (vx_flat, vy_flat, vz_flat),
        ("mean vx vs x", "mean vy vs x", "mean vz vs x"),
    ):
        ax.scatter(x_flat, v_flat, s=4, alpha=0.5, rasterized=True)
        ax.axhline(0, color="r", linewidth=0.7, linestyle="--")
        ax.set_xlabel("x index")
        ax.set_ylabel("mean velocity")
        ax.set_title(lbl, fontsize=9)
        ax.grid(True, alpha=0.2)

    plt.tight_layout()
    plt.savefig(os.path.join(out_dir, "velocity_phase_proxy.png"), dpi=150)
    plt.close()


def main() -> None:
    here = os.path.dirname(os.path.abspath(__file__))
    default_post = os.path.join(here, "post")

    ap = argparse.ArgumentParser(description="Visualize post/*.npy field data")
    ap.add_argument(
        "--post-dir",
        default=default_post,
        help="Directory containing tmpEB_t*.npy, tmpJ_t*.npy, tmpEN_t*.npy",
    )
    ap.add_argument(
        "--out-dir",
        default=None,
        help="Figure output directory (default: <post-dir>/figures)",
    )
    args = ap.parse_args()
    post_dir = os.path.expanduser(args.post_dir)
    out_dir = args.out_dir or os.path.join(post_dir, "figures")
    os.makedirs(out_dir, exist_ok=True)

    if not os.path.isdir(post_dir):
        print(f"Error: post directory not found: {post_dir}", file=sys.stderr)
        sys.exit(2)

    eb = load_series(post_dir, "tmpEB")
    jj = load_series(post_dir, "tmpJ")
    en = load_series(post_dir, "tmpEN")
    print_data_report(post_dir, out_dir, eb, jj, en)

    # --- tmpEB: E vs B by parity of timestep index ---
    if eb:
        fig, axes = plt.subplots(2, 2, figsize=(10, 9))
        fig.suptitle("tmpEB: mid-z slice (even t=E, odd t=B)")

        # Pick last E and last B snapshot if available
        e_snap = None
        b_snap = None
        for t, a in eb:
            if a.ndim != 4 or a.shape[-1] != 3:
                continue
            if t % 2 == 0:
                e_snap = a
            else:
                b_snap = a
        if e_snap is not None:
            Em = vec3_magnitude(e_snap)
            plot_field_magnitude_slice(
                axes[0, 0], Em, "|E| (last even t)", cmap="viridis", symmetric=False
            )
            plot_field_magnitude_slice(
                axes[0, 1],
                e_snap[:, :, :, 0],
                "Ex (last even t)",
                cmap="RdBu_r",
                symmetric=True,
            )
        if b_snap is not None:
            Bm = vec3_magnitude(b_snap)
            plot_field_magnitude_slice(
                axes[1, 0], Bm, "|B| (last odd t)", cmap="viridis", symmetric=False
            )
            plot_field_magnitude_slice(
                axes[1, 1],
                b_snap[:, :, :, 0],
                "Bx (last odd t)",
                cmap="RdBu_r",
                symmetric=True,
            )

        plt.tight_layout()
        plt.savefig(os.path.join(out_dir, "tmpEB_slices.png"), dpi=150)
        plt.close()

        # Time series: domain mean |E| and |B| when available
        means_e: list[tuple[int, float]] = []
        means_b: list[tuple[int, float]] = []
        for t, a in eb:
            if a.ndim != 4:
                continue
            m = float(np.mean(vec3_magnitude(a)))
            if t % 2 == 0:
                means_e.append((t, m))
            else:
                means_b.append((t, m))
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

    # --- tmpJ ---
    if jj:
        t_last, J = jj[-1]
        if J.ndim == 4 and J.shape[-1] == 3:
            fig, axes = plt.subplots(1, 3, figsize=(12, 4))
            fig.suptitle(f"tmpJ: mid-z slice (last t={t_last})")
            names = ("Jx", "Jy", "Jz")
            for i in range(3):
                plot_field_magnitude_slice(axes[i], J[:, :, :, i], names[i])
            plt.tight_layout()
            plt.savefig(os.path.join(out_dir, "tmpJ_slices.png"), dpi=150)
            plt.close()

            fig, ax = plt.subplots(figsize=(8, 4))
            xs, ys = [], []
            for t, a in jj:
                if a.ndim == 4:
                    xs.append(t)
                    ys.append(float(np.mean(vec3_magnitude(a))))
            ax.plot(xs, ys, "o-")
            ax.set_xlabel("timestep index")
            ax.set_ylabel("mean |J|")
            ax.set_title("tmpJ: domain mean |J|")
            ax.grid(True, alpha=0.3)
            plt.tight_layout()
            plt.savefig(os.path.join(out_dir, "tmpJ_timeseries.png"), dpi=150)
            plt.close()

    # --- tmpEN: kinetic channels + count + derived ---
    if en:
        t_last, EN = en[-1]
        if EN.ndim == 4 and EN.shape[-1] >= 7:
            zc = mid_index(EN.shape[0])
            N = np.maximum(EN[:, :, :, 6], 0.0)
            Ekin = EN[:, :, :, 0] + EN[:, :, :, 1] + EN[:, :, :, 2]
            vx_m = np.divide(
                EN[:, :, :, 3],
                N,
                out=np.zeros_like(N),
                where=N > 1e-30,
            )

            fig, axes = plt.subplots(2, 2, figsize=(10, 9))
            fig.suptitle(f"tmpEN: mid-z slice (last t={t_last})")

            im0 = axes[0, 0].imshow(
                np.log10(N[zc, :, :] + 1e-30),
                origin="lower",
                aspect="auto",
                cmap="inferno",
            )
            axes[0, 0].set_title("log10(N+eps) particle count sum")
            axes[0, 0].set_xlabel("x")
            axes[0, 0].set_ylabel("y")
            plt.colorbar(im0, ax=axes[0, 0], fraction=0.046)

            im1 = axes[0, 1].imshow(
                Ekin[zc, :, :],
                origin="lower",
                aspect="auto",
                cmap="viridis",
            )
            axes[0, 1].set_title("Ekin = sum 0.5 m (vx^2+vy^2+vz^2)")
            plt.colorbar(im1, ax=axes[0, 1], fraction=0.046)

            im2 = axes[1, 0].imshow(
                vx_m[zc, :, :],
                origin="lower",
                aspect="auto",
                cmap="RdBu_r",
            )
            axes[1, 0].set_title("mean vx (sum vx / N)")
            plt.colorbar(im2, ax=axes[1, 0], fraction=0.046)

            # Per-direction kinetic share: Ex/(Ex+Ey+Ez) etc.
            s = Ekin + 1e-300
            fxs = EN[:, :, :, 0] / s
            im3 = axes[1, 1].imshow(
                fxs[zc, :, :],
                origin="lower",
                aspect="auto",
                cmap="coolwarm",
                vmin=0,
                vmax=1,
            )
            axes[1, 1].set_title("Kinetic fraction: Ex / Ekin")
            plt.colorbar(im3, ax=axes[1, 1], fraction=0.046)

            plt.tight_layout()
            plt.savefig(os.path.join(out_dir, "tmpEN_slices.png"), dpi=150)
            plt.close()

            # Scalar time series: total kinetic and total N
            fig, ax1 = plt.subplots(figsize=(8, 4))
            ts, tEkin, tN = [], [], []
            for t, a in en:
                if a.ndim != 4 or a.shape[-1] < 7:
                    continue
                ts.append(t)
                ek = float(np.sum(a[:, :, :, 0] + a[:, :, :, 1] + a[:, :, :, 2]))
                nn = float(np.sum(a[:, :, :, 6]))
                tEkin.append(ek)
                tN.append(nn)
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

    # ------------------------------------------------------------------ #
    # Velocity figures derived from tmpEN (channels 3-5: sum v; 6: N)   #
    # ------------------------------------------------------------------ #
    if en:
        _plot_velocity_figures(en, out_dir)

    print(f"Figures written to: {out_dir}")
    if not any(
        os.path.exists(os.path.join(post_dir, p))
        for p in ["tmpEB_t0000.npy", "tmpJ_t0000.npy", "tmpEN_t0000.npy"]
    ) and not glob.glob(os.path.join(post_dir, "tmp*_t*.npy")):
        print(
            "Warning: no tmp*_t*.npy found. Run postprocess.py first (with merged tmpEB/tmpJ/tmpEN).",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
