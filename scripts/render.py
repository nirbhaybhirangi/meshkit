"""Render before/after images for the README by running the meshkit CLI.

Every mesh shown is produced by the meshkit executable; this script only calls
it, reads the resulting OBJ files and draws them with matplotlib.

usage: python scripts/render.py [--meshkit build/release/meshkit] [--out docs]
"""

from __future__ import annotations

import argparse
import subprocess
import sys
import tempfile
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from mpl_toolkits.mplot3d.art3d import Poly3DCollection  # noqa: E402

LIGHT = np.array([0.4, -0.5, 0.75])
LIGHT /= np.linalg.norm(LIGHT)
BASE_COLOR = np.array([0.36, 0.55, 0.78])


def run(meshkit: Path, *args: str) -> str:
    result = subprocess.run([str(meshkit), *args], check=True, capture_output=True, text=True)
    return result.stdout.strip()


def read_obj(path: Path) -> tuple[np.ndarray, np.ndarray]:
    """Minimal OBJ reader for the triangle files that meshkit writes."""
    verts, faces = [], []
    for line in path.read_text().splitlines():
        parts = line.split()
        if not parts:
            continue
        if parts[0] == "v":
            verts.append([float(x) for x in parts[1:4]])
        elif parts[0] == "f":
            faces.append([int(p.split("/")[0]) - 1 for p in parts[1:4]])
    return np.asarray(verts), np.asarray(faces, dtype=np.int64)


def draw(ax, V: np.ndarray, F: np.ndarray, title: str, edges: bool) -> None:
    tris = V[F]
    normals = np.cross(tris[:, 1] - tris[:, 0], tris[:, 2] - tris[:, 0])
    normals /= np.linalg.norm(normals, axis=1, keepdims=True) + 1e-300
    # Painter's algorithm: matplotlib does not z-buffer, so drop back faces.
    view = np.array([0.0, -1.0, 0.35])
    view /= np.linalg.norm(view)
    front = normals @ view > 0
    shade = 0.25 + 0.75 * np.clip(normals[front] @ LIGHT, 0.0, 1.0)
    colors = np.clip(shade[:, None] * BASE_COLOR, 0, 1)
    poly = Poly3DCollection(
        tris[front],
        facecolors=colors,
        edgecolors=(0.1, 0.1, 0.15, 0.6) if edges else colors,
        linewidths=0.25 if edges else 0.0,
    )
    ax.add_collection3d(poly)
    r = 1.05  # same scale in every panel, so shrinkage is visible
    ax.set_xlim(-r, r)
    ax.set_ylim(-r, r)
    ax.set_zlim(-r, r)
    ax.set_box_aspect((1, 1, 1))
    ax.view_init(elev=20, azim=-90)
    ax.set_axis_off()
    ax.set_title(title, fontsize=10)


def signed_volume(V: np.ndarray, F: np.ndarray) -> float:
    a, b, c = V[F[:, 0]], V[F[:, 1]], V[F[:, 2]]
    return float(np.einsum("ij,ij->i", a, np.cross(b, c)).sum() / 6.0)


def panel(out: Path, items: list[tuple[Path, str, bool]], volume: bool = False) -> None:
    fig = plt.figure(figsize=(3.2 * len(items), 3.4), dpi=110)
    for i, (path, title, edges) in enumerate(items, start=1):
        V, F = read_obj(path)
        ax = fig.add_subplot(1, len(items), i, projection="3d")
        label = f"{title}\n{len(F):,} faces"
        if volume:
            label += f", volume {signed_volume(V, F):.3f}"
        draw(ax, V, F, label, edges)
    fig.subplots_adjust(left=0, right=1, bottom=0, top=0.88, wspace=0)
    fig.savefig(out, facecolor="white")
    plt.close(fig)
    print(f"wrote {out}")


def main() -> int:
    exe = "meshkit.exe" if sys.platform == "win32" else "meshkit"
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--meshkit", type=Path, default=Path("build/release") / exe)
    parser.add_argument("--out", type=Path, default=Path("docs"))
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    mk = args.meshkit

    with tempfile.TemporaryDirectory() as tmp:
        t = Path(tmp)
        ico = t / "ico5.obj"
        print(run(mk, "generate", "icosphere", "--level", "5", str(ico)))
        for ratio, name in [("0.1", "s10.obj"), ("0.02", "s02.obj")]:
            print(run(mk, "simplify", str(ico), str(t / name), "--ratio", ratio))
        panel(
            args.out / "simplify.png",
            [
                (ico, "icosphere level 5", True),
                (t / "s10.obj", "QEM, 10%", True),
                (t / "s02.obj", "QEM, 2%", True),
            ],
        )

        clean = t / "ico4.obj"
        noisy = t / "noisy.obj"
        print(run(mk, "generate", "icosphere", "--level", "4", str(clean)))
        print(run(mk, "noise", str(clean), str(noisy), "--sigma", "0.01", "--seed", "1"))
        for method in ("laplacian", "taubin"):
            out = t / f"{method}.obj"
            print(run(mk, "smooth", str(noisy), str(out), "--method", method, "--iters", "20"))
        panel(
            args.out / "smooth.png",
            [
                (noisy, "noisy sphere (sigma 0.01)", False),
                (t / "laplacian.obj", "Laplacian, 20 iterations", False),
                (t / "taubin.obj", "Taubin, 20 iterations", False),
            ],
            volume=True,
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
