import os
import re
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import spherogram
from spherogram.links import orthogonal

# Usage: python3 scripts/draw_examples.py results/final/examples_14.txt
# Draws every example into a folder named after the file (needs: pip install snappy matplotlib)

GAP = 2.5


def read_pd(text):
    return [[int(x) for x in m] for m in re.findall(r"\[(\d+), (\d+), (\d+), (\d+)\]", text)]


def draw_diagram(ax, pd):
    verts, arrows, crossings = orthogonal.OrthogonalLinkDiagram(spherogram.Link(pd)).plink_data()
    unders = {}
    # plink_data is (under, over) with y pointing down, matplotlib flips y, so c[1] gets the gap.
    for c in crossings:
        unders.setdefault(c[1], []).append(c[0])

    for i, (s, e) in enumerate(arrows):
        pieces = [(verts[s], verts[e])]
        for j in unders.get(i, []):
            a, b = verts[arrows[j][0]], verts[arrows[j][1]]
            if verts[s][0] == verts[e][0]:
                cx, cy = verts[s][0], a[1]
            else:
                cx, cy = a[0], verts[s][1]
            new = []
            for (p, q) in pieces:
                inside = min(p[0], q[0]) <= cx <= max(p[0], q[0]) and min(p[1], q[1]) <= cy <= max(p[1], q[1])
                if not inside:
                    new.append((p, q))
                    continue
                length = abs(q[0] - p[0]) + abs(q[1] - p[1])
                dx, dy = (q[0] - p[0]) / length, (q[1] - p[1]) / length
                new.append((p, (cx - dx * GAP, cy - dy * GAP)))
                new.append(((cx + dx * GAP, cy + dy * GAP), q))
            pieces = new
        for (p, q) in pieces:
            ax.plot([p[0], q[0]], [p[1], q[1]], "k-", lw=2, solid_capstyle="round")
    ax.set_aspect("equal")
    ax.axis("off")


out_dir = os.path.splitext(sys.argv[1])[0]   # e.g. results/final/examples_14/
os.makedirs(out_dir, exist_ok=True)
with open(sys.argv[1]) as f:
    lines = [line.rstrip("\n").split("\t") for line in f if line.strip()]

for number, parts in enumerate(lines):
    step, n, pd = parts[0], parts[1], parts[2]
    other = parts[3] if len(parts) > 3 else ""
    panels = 2 if other else 1
    fig, axes = plt.subplots(1, panels, figsize=(4 * panels, 4))
    if panels == 1:
        axes = [axes]
    draw_diagram(axes[0], read_pd(pd))
    if other:
        draw_diagram(axes[1], read_pd(other))
        axes[0].set_title("this diagram")
        axes[1].set_title("same knot as")
    fig.suptitle(f"{step} ({n} crossings)")
    name = re.sub(r"[^a-z0-9]+", "_", step.lower()).strip("_")
    fig.savefig(os.path.join(out_dir, f"{number:03d}_{name}.png"), dpi=120, bbox_inches="tight")
    plt.close(fig)
    print("drew", step, n)
