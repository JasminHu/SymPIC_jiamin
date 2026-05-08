#!/usr/bin/env python3
"""Merge GAPSIO v2 PROC/META shards in this directory and compare the
resulting timesteps against reference .npy files produced by
`ibw_fast_test/postprocess.py` at a fixed reference location.

Workflow:
    1. Auto-detect every variable that has shards named ``<name>_PROC_*``
       in the script directory.
    2. Call ``../cgapsio/gapsio2to0`` (built from ``cgapsio/main2.c``) via
       ``mpirun -n 1`` to merge each variable into a single GAPSIO v0 file
       named ``<name>`` alongside the shards.
    3. For every timestep of every merged variable, load with
       ``pygapsio3.GAPS_IO_Load_TimeStep`` and diff against
       ``<REF_DIR>/<name>_t####.npy``.
    4. Print a per-timestep table plus a pass/fail summary.

Run it from any working directory:
    python3 ibw_fast_test_condense/merge_and_compare.py
"""
from __future__ import annotations

import contextlib
import glob
import io
import os
import shutil
import subprocess
import sys
from typing import List, Tuple

import numpy as np

HERE = os.path.abspath(os.path.dirname(__file__))
REPO = os.path.abspath(os.path.join(HERE, os.pardir, os.pardir, os.pardir, os.pardir))
CGAPSIO_DIR = os.path.join(REPO, "cgapsio")
MERGER = os.path.join(CGAPSIO_DIR, "gapsio2to0")
REF_DIR = os.environ.get(
    "REF_DIR",
    "/teamspace/studios/this_studio/symPIC/runCases/ibw_fast_test_mpi_ref/post",
)
REL_TOL = 1e-10
FIG_DIR = os.path.join(HERE, "figures_compare")

sys.path.insert(0, CGAPSIO_DIR)
from pygapsio3 import (  # noqa: E402
    GAPS_IO_GetNumTimesteps,
    GAPS_IO_Load_TimeStep,
)


def find_variables() -> List[str]:
    names = []
    for p in sorted(glob.glob(os.path.join(HERE, "*_PROC_0"))):
        names.append(os.path.basename(p)[: -len("_PROC_0")])
    return names


def ensure_merger() -> None:
    if os.path.isfile(MERGER) and os.access(MERGER, os.X_OK):
        return
    print(f"[build] {MERGER} not found; running 'make gapsio2to0' in {CGAPSIO_DIR}")
    r = subprocess.run(
        ["make", "-C", CGAPSIO_DIR, "gapsio2to0"],
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
    )
    if r.returncode != 0 or not os.path.isfile(MERGER):
        sys.stderr.write(r.stdout)
        sys.exit(f"[fatal] cannot build {MERGER}")


def pick_mpi_launcher() -> Tuple[List[str], dict]:
    for cand in ("mpirun", "mpiexec"):
        path = shutil.which(cand)
        if not path:
            continue
        cmd = [path, "-n", "1"]
        env_extra: dict = {}
        vendor = _probe_mpi_version(path).lower()
        is_openmpi = "open mpi" in vendor or "openrte" in vendor
        if is_openmpi:
            # restrict OpenMPI to loopback; WSL / containers often have no
            # usable external interface for ORTE OOB and mpirun then refuses
            # to start. These are harmless on normal hosts.
            env_extra.setdefault("OMPI_MCA_oob_tcp_if_include", "lo")
            env_extra.setdefault("OMPI_MCA_btl_tcp_if_include", "lo")
            env_extra.setdefault("OMPI_MCA_plm_rsh_agent", "false")
            if os.geteuid() == 0:
                cmd.insert(1, "--allow-run-as-root")
                env_extra["OMPI_ALLOW_RUN_AS_ROOT"] = "1"
                env_extra["OMPI_ALLOW_RUN_AS_ROOT_CONFIRM"] = "1"
        return cmd, env_extra
    sys.exit("[fatal] neither mpirun nor mpiexec found in PATH")


def _probe_mpi_version(path: str) -> str:
    try:
        r = subprocess.run([path, "--version"], capture_output=True, text=True,
                           timeout=5)
        return (r.stdout or "") + (r.stderr or "")
    except Exception:
        return ""


def merge_variable(var: str, mpi_cmd: List[str], env_extra: dict) -> bool:
    shards = sorted(glob.glob(os.path.join(HERE, f"{var}_PROC_*")))
    if not shards:
        print(f"[skip ] {var}: no PROC shards")
        return False
    out = os.path.join(HERE, var)
    if os.path.exists(out):
        os.remove(out)
    cmd = mpi_cmd + [MERGER, *shards, out]
    print(f"[merge] {var}: {len(shards)} shards -> {os.path.relpath(out, HERE)}")
    env = {**os.environ, **env_extra}
    r = subprocess.run(cmd, cwd=HERE, capture_output=True, text=True, env=env)
    if r.returncode != 0 or not os.path.isfile(out):
        sys.stderr.write(r.stdout)
        sys.stderr.write(r.stderr)
        print(f"[fail ] {var}: merger returned {r.returncode}")
        return False
    return True


def _quiet_load_timestep(path: str, t: int) -> np.ndarray:
    """pygapsio3 prints diagnostics; silence them."""
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        arr = GAPS_IO_Load_TimeStep(path, t)
    return np.asarray(arr)


def _quiet_num_timesteps(path: str) -> int:
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        return int(GAPS_IO_GetNumTimesteps(path))


def _component_labels(var: str, n: int) -> List[str]:
    if var == "tmpEB":
        base = ("Ex/Bx", "Ey/By", "Ez/Bz")
        return list(base[:n]) if n <= 3 else [f"c{i}" for i in range(n)]
    if var == "tmpJ":
        base = ("Jx", "Jy", "Jz")
        return list(base[:n]) if n <= 3 else [f"c{i}" for i in range(n)]
    if var == "tmpEN":
        base = (
            "0.5 m vx^2", "0.5 m vy^2", "0.5 m vz^2",
            "sum vx", "sum vy", "sum vz", "N (count)",
        )
        return list(base[:n]) if n <= 7 else [f"ch{i}" for i in range(n)]
    return [f"c{i}" for i in range(n)]


def _plot_slice_compare(var: str, t_idx: int, ref: np.ndarray,
                        cur: np.ndarray, out_path: str) -> None:
    """ref/cur: (Z, Y, X, C); draw mid-Z slice, 2 columns (ref, cur) per component."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    assert ref.shape == cur.shape and ref.ndim == 4, \
        f"unexpected shape ref={ref.shape} cur={cur.shape}"
    Z, Y, X, C = ref.shape
    zc = Z // 2
    labels = _component_labels(var, C)

    fig_h = max(3.0 * C, 3.0)
    fig, axes = plt.subplots(C, 2, figsize=(8.5, fig_h), squeeze=False)
    fig.suptitle(
        f"{var}  last timestep t={t_idx}  mid-z slice (z={zc})   "
        f"left: ref   right: current ({os.path.basename(HERE)})",
        fontsize=11,
    )

    for i in range(C):
        sl_ref = ref[zc, :, :, i]
        sl_cur = cur[zc, :, :, i]
        stack = np.stack([sl_ref, sl_cur])
        vmax = float(np.max(np.abs(stack)))
        signed = (float(stack.min()) < 0.0 < float(stack.max()))
        if signed:
            vmin = -vmax if vmax > 0 else -1.0
            cmap = "RdBu_r"
        elif vmax > 0:
            vmin = float(stack.min())
            cmap = "viridis"
        else:
            vmin, vmax, cmap = 0.0, 1.0, "viridis"

        for ax, sl, side in (
            (axes[i, 0], sl_ref, "ref"),
            (axes[i, 1], sl_cur, "current"),
        ):
            im = ax.imshow(sl, origin="lower", aspect="auto",
                           cmap=cmap, vmin=vmin, vmax=vmax)
            ax.set_title(f"{labels[i]} ({side})", fontsize=9)
            ax.set_xlabel("x")
            ax.set_ylabel("y")
            plt.colorbar(im, ax=ax, fraction=0.046)

    plt.tight_layout(rect=(0, 0, 1, 0.97))
    plt.savefig(out_path, dpi=140)
    plt.close(fig)


def plot_last_timestep_comparisons(merged: List[str]) -> List[str]:
    """For each merged variable, plot the last timestep mid-z slice:
    left=ref, right=current. Returns list of generated paths."""
    try:
        import matplotlib  # noqa: F401
    except ImportError:
        print("[plot ] matplotlib not available, skipping figures")
        return []

    os.makedirs(FIG_DIR, exist_ok=True)
    out_paths: List[str] = []
    for var in merged:
        path = os.path.join(HERE, var)
        try:
            nt = _quiet_num_timesteps(path)
        except Exception as exc:
            print(f"[plot ] {var}: cannot read merged file ({exc})")
            continue
        if nt <= 0:
            print(f"[plot ] {var}: no timesteps to plot")
            continue
        t_last = nt - 1
        ref_path = os.path.join(REF_DIR, f"{var}_t{t_last:04d}.npy")
        if not os.path.isfile(ref_path):
            print(f"[plot ] {var}: ref file missing ({ref_path})")
            continue
        cur = _quiet_load_timestep(path, t_last)
        ref = np.load(ref_path)
        if cur.shape != ref.shape:
            print(f"[plot ] {var}: shape mismatch ref={ref.shape} cur={cur.shape}")
            continue
        if cur.ndim != 4:
            print(f"[plot ] {var}: need 4-D (Z,Y,X,C), got {cur.shape}")
            continue
        out = os.path.join(FIG_DIR, f"{var}_t{t_last:04d}_compare.png")
        _plot_slice_compare(var, t_last, ref, cur, out)
        print(f"[plot ] {var}: wrote {os.path.relpath(out, HERE)}  "
              f"(t={t_last}, shape={cur.shape})")
        out_paths.append(out)
    return out_paths


def compare_variable(var: str) -> List[Tuple]:
    path = os.path.join(HERE, var)
    nt = _quiet_num_timesteps(path)
    rows: List[Tuple] = []
    for t in range(nt):
        ref_path = os.path.join(REF_DIR, f"{var}_t{t:04d}.npy")
        if not os.path.isfile(ref_path):
            rows.append((t, None, float("nan"), float("nan"), "REF MISSING"))
            continue
        a = _quiet_load_timestep(path, t)
        b = np.load(ref_path)
        if a.shape != b.shape:
            rows.append((t, (a.shape, b.shape), float("nan"), float("nan"),
                         "SHAPE MISMATCH"))
            continue
        diff = np.abs(a - b)
        max_abs = float(diff.max())
        scale = max(float(np.max(np.abs(b))), 1.0)
        rel = max_abs / scale
        if np.array_equal(a, b):
            status = "EQUAL"
        elif rel < REL_TOL:
            status = "OK"
        else:
            status = "DIFF"
        rows.append((t, a.shape, max_abs, rel, status))
    return rows


def main() -> int:
    ensure_merger()
    mpi_cmd, env_extra = pick_mpi_launcher()
    variables = find_variables()
    if not variables:
        print(f"[fatal] no *_PROC_0 shards found in {HERE}")
        return 2
    print(f"[info ] variables: {variables}")
    print(f"[info ] reference dir: {REF_DIR}")
    print(f"[info ] relative tolerance: {REL_TOL:.1e}")
    print(f"[info ] mpi launcher: {' '.join(mpi_cmd)}\n")

    merged = [v for v in variables if merge_variable(v, mpi_cmd, env_extra)]
    print()

    header = (f"{'variable':<10}{'t':>4}  {'shape':<22}"
              f"{'max|Δ|':>12}  {'rel':>11}  status")
    print(header)
    print("-" * len(header))
    n_pass = n_fail = n_skip = 0
    bad_items: List[str] = []
    for v in merged:
        for t, shape, mxabs, rel, status in compare_variable(v):
            shape_str = str(shape) if shape is not None else "-"
            if status in ("EQUAL", "OK"):
                line = (f"{v:<10}{t:>4}  {shape_str:<22}"
                        f"{mxabs:>12.3e}  {rel:>11.3e}  {status}")
                n_pass += 1
            elif status == "DIFF":
                line = (f"{v:<10}{t:>4}  {shape_str:<22}"
                        f"{mxabs:>12.3e}  {rel:>11.3e}  {status}")
                n_fail += 1
                bad_items.append(f"{v}[t={t}] rel={rel:.3e}")
            else:
                line = (f"{v:<10}{t:>4}  {shape_str:<22}"
                        f"{'-':>12}  {'-':>11}  {status}")
                n_skip += 1
                bad_items.append(f"{v}[t={t}] {status}")
            print(line)

    print()
    figs = plot_last_timestep_comparisons(merged)
    if figs:
        print(f"[plot ] {len(figs)} figure(s) written under "
              f"{os.path.relpath(FIG_DIR, HERE)}/")
    print()
    print(f"[summary] merged={len(merged)}/{len(variables)}  "
          f"pass={n_pass}  fail={n_fail}  skip={n_skip}")
    merge_ok = len(merged) == len(variables)
    if not merge_ok:
        print(f"[summary] merge failed for "
              f"{[v for v in variables if v not in merged]}")
    if n_fail or n_skip or not merge_ok:
        if bad_items:
            print("[summary] failing / skipped items:")
            for item in bad_items:
                print(f"   - {item}")
        return 1
    print(f"[summary] all timesteps agree with {REF_DIR} within "
          f"rel<{REL_TOL:.0e}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
