import os, sys
import numpy as np
repo_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
sys.path.insert(0, os.path.join(repo_root, "cgapsio"))

from pygapsio3 import GAPS_IO_GetDim, GAPS_IO_GetNumTimesteps, GAPS_IO_Load_TimeStep

def dump_all(fname, outdir="post"):
    os.makedirs(outdir, exist_ok=True)
    print("file:", fname)
    print("dim:", GAPS_IO_GetDim(fname))
    nt = GAPS_IO_GetNumTimesteps(fname)
    print("num timesteps:", nt)

    for t in range(nt):
        a = GAPS_IO_Load_TimeStep(fname, t)
        np.save(os.path.join(outdir, f"{fname}_t{t:04d}.npy"), a)
        # 你也可以在这里做 quick stats
        print(f"  t={t}: shape={a.shape} min={a.min()} max={a.max()} mean={a.mean()}")

if __name__ == "__main__":
    for f in ["tmpEB", "tmpJ", "tmpEN"]:
        if os.path.exists(f):
            dump_all(f)
        else:
            print("skip (not found):", f)
