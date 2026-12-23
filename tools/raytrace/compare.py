#!/usr/bin/env python3
"""How far the traced light of some images is from that of a reference (measure.sh), over the pixels of a surface.

    compare.py <dir> <reference> <name> ...

Root mean square errors of the light (its luminance), the ambient occlusion and the shadow, each with its bias in parentheses.
The share of the traced light is applied as it would be, against nothing: compare images made with prior=0.
"""
import sys
import numpy as np

directory, reference, names = sys.argv[1], sys.argv[2], sys.argv[3:]


def load(name):
    width, height = np.fromfile(f"{directory}/{name}.view", np.int32, 2)
    view = np.fromfile(f"{directory}/{name}.view", np.float32)[2:]
    light, seen = (np.fromfile(f"{directory}/{name}.{e}", np.float32).reshape(height, width, 4) for e in ("light", "visibility"))
    values = np.dstack([light[..., :3] @ np.float32([0.2126, 0.7152, 0.0722]), seen[..., :2]])
    return view, values, light[..., 3] > 0


view, ref, mask = load(reference)
print(f"{'':12} {'light':>16} {'occlusion':>16} {'shadow':>16}   ({mask.mean():.0%} of the image)")
for name in names:
    v, values, m = load(name)
    if v.shape != view.shape or np.abs(v - view).max() > 1e-4:
        print(f"{name:12} another view")
        continue
    d = (values - ref)[mask & m]
    print(f"{name:12} " + " ".join(f"{np.sqrt((d[:, k] ** 2).mean()):7.4f} ({d[:, k].mean():+.4f})" for k in range(3)))
