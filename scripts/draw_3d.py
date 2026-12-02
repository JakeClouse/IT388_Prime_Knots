import os
import re
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import cm
import spherogram
from spherogram.links import orthogonal

# Usage: python3 scripts/draw_3d.py results/examples_16.txt
# Draws each example as a 3D tube into FILE_3d/ (needs: pip install snappy matplotlib)

STEP = 0.5        # distance between points along the curve
HEIGHT = 3.0      # how far strands go up or down at a crossing
WIDTH = 4.0       # how long each bump is
RADIUS = 1.2      # tube thickness


def read_pd(text):
    return [[int(x) for x in m] for m in re.findall(r"\[(\d+), (\d+), (\d+), (\d+)\]", text)]


# Follows the arrows of the plink layout around the knot and returns points
# (x, y) every STEP, plus which arrow each point came from.
def trace(verts, arrows):
    order = [0]
    while len(order) < len(arrows):
        end = arrows[order[-1]][1]
        order.append(next(i for i, a in enumerate(arrows) if a[0] == end and i not in order))
    points, owner = [], []
    for i in order:
        (x0, y0), (x1, y1) = verts[arrows[i][0]], verts[arrows[i][1]]
        length = abs(x1 - x0) + abs(y1 - y0)
        steps = max(int(length / STEP), 1)
        for k in range(steps):
            t = k / steps
            points.append((x0 + t * (x1 - x0), y0 + t * (y1 - y0)))
            owner.append(i)
    return np.array(points, dtype=float), np.array(owner)


def smooth(values, passes=6, width=5):
    kernel = np.ones(width) / width
    for _ in range(passes):
        padded = np.concatenate([values[-width:], values, values[:width]])
        values = np.convolve(padded, kernel, mode="same")[width:-width]
    return values


def knot_curve(pd):
    verts, arrows, crossings = orthogonal.OrthogonalLinkDiagram(spherogram.Link(pd)).plink_data()
    pts, owner = trace(verts, arrows)
    n = len(pts)
    z = np.zeros(n)
    for c in crossings:
        # Same convention as draw_examples.py: with y pointing up, c[0] is the over strand.
        over, under = c[0], c[1]
        a, b = verts[arrows[under][0]], verts[arrows[under][1]]
        if verts[arrows[over][0]][0] == verts[arrows[over][1]][0]:
            cx, cy = verts[arrows[over][0]][0], a[1]
        else:
            cx, cy = a[0], verts[arrows[over][0]][1]
        for arrow, sign in [(over, 1), (under, -1)]:
            idx = np.where(owner == arrow)[0]
            near = idx[np.argmin(np.hypot(pts[idx, 0] - cx, pts[idx, 1] - cy))]
            d = np.abs(np.arange(n) - near)
            d = np.minimum(d, n - d) * STEP
            z += sign * HEIGHT * np.exp(-(d / WIDTH) ** 2)
    return np.column_stack([smooth(pts[:, 0]), smooth(pts[:, 1]), smooth(z, passes=2)])


# Builds a tube around the closed curve using frames carried along it.
def tube(curve, sides=16):
    n = len(curve)
    tangent = np.roll(curve, -1, axis=0) - np.roll(curve, 1, axis=0)
    tangent /= np.linalg.norm(tangent, axis=1)[:, None]
    normal = np.zeros_like(curve)
    start = np.cross(tangent[0], [0, 0, 1])
    if np.linalg.norm(start) < 1e-6:
        start = np.cross(tangent[0], [1, 0, 0])
    normal[0] = start / np.linalg.norm(start)
    for i in range(1, n):
        v = normal[i - 1] - np.dot(normal[i - 1], tangent[i]) * tangent[i]
        normal[i] = v / np.linalg.norm(v)
    binormal = np.cross(tangent, normal)
    angle = np.linspace(0, 2 * np.pi, sides)
    ring = np.append(np.arange(n), 0)
    c, nn, bb = curve[ring], normal[ring], binormal[ring]
    x = c[:, 0, None] + RADIUS * (np.cos(angle) * nn[:, 0, None] + np.sin(angle) * bb[:, 0, None])
    y = c[:, 1, None] + RADIUS * (np.cos(angle) * nn[:, 1, None] + np.sin(angle) * bb[:, 1, None])
    z = c[:, 2, None] + RADIUS * (np.cos(angle) * nn[:, 2, None] + np.sin(angle) * bb[:, 2, None])
    return x, y, z


def draw(pd, title, path):
    x, y, z = tube(knot_curve(pd))
    colors = cm.viridis(np.linspace(0, 1, x.shape[0]))[:, None, :].repeat(x.shape[1], axis=1)
    fig = plt.figure(figsize=(5, 5))
    ax = fig.add_subplot(projection="3d")
    ax.plot_surface(x, y, z, facecolors=colors, shade=True, linewidth=0, antialiased=True)
    ax.set_box_aspect((np.ptp(x), np.ptp(y), np.ptp(z) * 1.5))
    ax.view_init(elev=55, azim=-60)
    ax.axis("off")
    ax.set_title(title, fontsize=10)
    fig.savefig(path, dpi=130, bbox_inches="tight")
    plt.close(fig)


out_dir = os.path.splitext(sys.argv[1])[0] + "_3d"   # e.g. results/final/examples_14_3d/
os.makedirs(out_dir, exist_ok=True)
with open(sys.argv[1]) as f:
    lines = [line.rstrip("\n").split("\t") for line in f if line.strip()]

for number, parts in enumerate(lines):
    step, n, pd = parts[0], parts[1], parts[2]
    name = re.sub(r"[^a-z0-9]+", "_", step.lower()).strip("_")
    draw(read_pd(pd), f"{step} ({n} crossings)", os.path.join(out_dir, f"{number:03d}_{name}.png"))
    print("drew", step, n)
