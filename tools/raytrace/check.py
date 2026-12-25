#!/usr/bin/env python3
"""Whether the ray tracing draws what it should, for some small scenes of mdlib's test data.

    check.py <viamd> [<viamd of before>] [--out <dir>] [--only <scene>,...] [--keys <key=value>,...]

Each scene is drawn from a few samples, filtered as in use, and from many and unfiltered, which is right but for a little noise:
their root mean square difference (of 255, where something is drawn) is to be below the limit of the scene. That finds coarse errors
of the filters, and none that both have. The finer check is another application to compare with, as of before a change: what is not to
change the images is to be below the limit there. What is to change them can be switched off for it by further keys, of
src/raytrace_measure.inl: those that the other one does not know, it leaves alone. The images stay in <dir>. Takes about a minute, with a display. Exit code 1: something
is off.
"""
import argparse
import os
import pathlib
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from PIL import Image

HERE = pathlib.Path(__file__).resolve().parent
DATA = HERE.parents[1] / "ext/mdlib/test_data"

PROTEIN, MOLECULE = "tubulin-A-B.pdb", "vlx/mol.h5"
DENSITY = "Type=5\nElectronicStructure.Path=es/density\nElectronicStructure.Rendering=Mesh\n"
ISO = DENSITY + "ElectronicStructure.Display=Isosurface\nElectronicStructure.Iso=0.05\nElectronicStructure.Color.Density=0.2,0.5,0.9,"

# The structure, its representations, the distance of the camera, the limit
SCENES = {
    "spheres":     (PROTEIN,  ["Type=0"], 110, 4.3),
    "licorice":    (PROTEIN,  ["Type=1"], 60, 5.4),
    "cartoon":     (PROTEIN,  ["Type=4\nColorMapping=6"], 90, 3.3),
    "opaque":      (MOLECULE, ["Type=2", ISO + "1"], 14, 1.4),
    "translucent": (MOLECULE, ["Type=2", ISO + "0.5"], 14, 2.3),
    "volume":      (MOLECULE, ["Type=2", DENSITY + "ElectronicStructure.Display=Volume"], 14, 2.3),
}

CHANGE = 2.0    # From the other application, of the same samples: 1 is of the order of the calculations


def draw(app, name, out, keys="", few_only=False):
    path, representations, distance, _ = SCENES[name]
    out.mkdir(parents=True, exist_ok=True)
    workspace = out / f"{name}.via"
    sections = ["[Workspace]\nVersion=3", "[System]\nId=0\nAtomCount=0", f"[Input]\nSystem=0\nPath={DATA / path}",
                "[RenderSettings]\nBackgroundColor=1,1,1"]
    sections += [f"[Representation]\nName=r{i}\nFilter=\nEnabled=1\n{r}" for i, r in enumerate(representations)]
    workspace.write_text("\n\n".join(sections) + "\n")
    view = f"dist={distance},yaw=20" + (f",{keys}" if keys else "")
    images = [f"few:n=4,quick=1,{view}"] + ([] if few_only else [f"many:n=160,denoise=0,quick=1,{view}"])
    subprocess.run([HERE / "measure.sh", app, workspace, out / name, *images], capture_output=True, env={**os.environ, "T": "90"})
    log = (out / name / "run/log.txt").read_text(errors="replace")
    errors = [line[:160] for line in log.splitlines() if "GPU Hang" in line or "GL_INVALID" in line or "Failed to" in line]
    return errors + ([] if "Ray tracing: " in log else ["nothing was ray traced"])


def image(out, name, which):
    return np.asarray(Image.open(out / name / f"{which}.png").convert("RGB")).astype(float)


def difference(a, b):
    drawn = (a.min(2) < 254) | (b.min(2) < 254)
    return np.sqrt(((a - b)[drawn] ** 2).mean()) if drawn.any() else float("nan")


def main():
    args = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    args.add_argument("viamd", type=pathlib.Path)
    args.add_argument("before", type=pathlib.Path, nargs="?")
    args.add_argument("--out", type=pathlib.Path)
    args.add_argument("--only")
    args.add_argument("--keys", default="")
    args = args.parse_args()
    out = (args.out or pathlib.Path(tempfile.mkdtemp(prefix="raytrace_"))).resolve()
    names = args.only.split(",") if args.only else list(SCENES)

    with ThreadPoolExecutor(3) as pool:
        errors = {n: pool.submit(draw, args.viamd.resolve(), n, out / "now", args.keys) for n in names}
        if args.before:
            errors |= {f"{n} before": pool.submit(draw, args.before.resolve(), n, out / "before", args.keys, True) for n in names}
    off = False
    for n in names:
        limit = SCENES[n][3]
        try:
            rms = difference(image(out / "now", n, "few"), image(out / "now", n, "many"))
            text = f"{rms:5.2f} from the converged image (limit {limit})"
            bad = not rms < limit
            if args.before:
                rms = difference(image(out / "now", n, "few"), image(out / "before", n, "few"))
                text += f", {rms:5.2f} from before (limit {CHANGE})"
                bad |= not rms < CHANGE
        except FileNotFoundError as e:
            text, bad = f"no image: {e.filename}", True
        lines = [line for key in (n, f"{n} before") if key in errors for line in errors[key].result()]
        off |= bad or bool(lines)
        print(f"{'OFF ' if bad or lines else 'fine'} {n:12} {text}", *lines, sep="\n     " if lines else "")
    print(f"The images are in {out}")
    return 1 if off else 0


if __name__ == "__main__":
    sys.exit(main())
