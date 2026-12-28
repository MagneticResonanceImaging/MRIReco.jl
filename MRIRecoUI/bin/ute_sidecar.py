"""Prepare an indexed nominal trajectory from a trusted Pulseq NPZ export."""
import argparse
import math
from pathlib import Path

import numpy as np


def export(args):
    nx, ny = args.grid
    fx, fy, fz = args.fov
    ns, npf = args.samples, args.profiles
    dt = args.dwell
    if not (2 <= ns <= 65535 and 1 <= npf <= 65536 and ns * npf <= 4_000_000
            and 1 <= args.measurement <= 64 and 1 <= nx <= 65535 and 1 <= ny <= 65535
            and all(math.isfinite(a) and 0 < a <= 1e6 for a in (fx, fy, fz, dt))):
        raise ValueError("Check dimensions, measurement, FOV and dwell")
    if args.dat.suffix.lower() != ".dat" or not args.dat.is_file():
        raise ValueError("Choose an existing Siemens file")
    with np.load(args.npz, allow_pickle=False) as data:
        keys = ("ktraj_adc_x", "ktraj_adc_y", "t_adc")
        if not all(k in data for k in keys):
            keys = ("x", "y", "t")
        arrays = [data[k] for k in keys]
        if any(a.dtype.kind not in "fi" or a.shape not in ((ns*npf,), (npf, ns))
               or not np.isfinite(a).all() for a in arrays):
            raise ValueError("Expected finite profile-major arrays or flat ADC vectors")
        x, y, t = (a.astype(float).reshape(npf, ns) for a in arrays)
    if not (np.all(np.diff(t.ravel()) > 0) and
            np.allclose(np.diff(t, axis=1)*1e6, dt, rtol=1e-6, atol=1e-7)):
        raise ValueError("Check ADC time order and dwell in seconds")
    if np.max(np.abs(x))*fx/(1000*nx) > .5 or np.max(np.abs(y))*fy/(1000*ny) > .5:
        raise ValueError("Coordinates exceed normalized limits")
    target = Path(f"{args.dat}.{args.measurement}.trajectory.csv")
    with target.open("x", encoding="ascii", newline="\n") as out:
        print("source,units,nx,ny,fx_mm,fy_mm,fz_mm,dwell_us,rate,origin", file=out)
        print(f"nominal,cycles/m,{nx},{ny},{fx},{fy},{fz},{dt},0,0", file=out)
        print("profile,sample,kx,ky", file=out)
        for p in range(npf):
            for i in range(ns):
                print(p+1, i+1, x[p, i], y[p, i], sep=",", file=out)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dat", type=Path)
    parser.add_argument("npz", type=Path, help="ADC coordinates in cycles/m and times in seconds")
    parser.add_argument("--measurement", type=int, required=True)
    parser.add_argument("--profiles", type=int, required=True)
    parser.add_argument("--samples", type=int, required=True)
    parser.add_argument("--grid", type=int, nargs=2, required=True)
    parser.add_argument("--fov", type=float, nargs=3, required=True, help="Millimeters")
    parser.add_argument("--dwell", type=float, required=True, help="Microseconds")
    export(parser.parse_args())
    print("Trajectory CSV created. In MRIRecoUI, select Check trajectory.")
