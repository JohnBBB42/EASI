"""Rebuild the illustrated README and distributable synthetic CSV examples."""

from pathlib import Path
import shutil
import subprocess
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import numpy as np


def main():
    root = Path(__file__).resolve().parents[1]
    assets = root / "docs" / "assets"
    assets.mkdir(parents=True, exist_ok=True)
    examples = root / "examples" / "mixture"
    examples.mkdir(parents=True, exist_ok=True)
    generated = root / "output" / "mixture-demo"
    subprocess.run([sys.executable, str(root / "examples" / "generate_mixture_demo.py"),
                    "--output", str(generated)], check=True, cwd=root)
    for path in (generated / "inputs").glob("*.csv"):
        shutil.copyfile(path, examples / path.name)
    shutil.copyfile(generated / "expected.json", examples / "expected.json")
    shutil.copyfile(generated / "synthetic-mixture-fit.png", assets / "mixture-demo.png")

    navy, teal, amber, white = "#101c33", "#62dfcf", "#ffc181", "#edf5ff"
    fig = plt.figure(figsize=(12, 3.2), facecolor=navy)
    fig.text(0.055, 0.70, "EASI", color=white, fontsize=49, weight="bold")
    fig.text(0.058, 0.55, "Electrochemical Analysis Software Interface", color=teal, fontsize=15)
    fig.text(0.058, 0.40, "From electrode signals to analysis you can inspect.", color=white, fontsize=12)
    for left, word, width in ((0.058, "CV", 0.055), (0.125, "DPV", 0.065),
                              (0.202, "EIS", 0.06), (0.274, "MIXTURES", 0.115)):
        fig.add_artist(FancyBboxPatch((left, 0.16), width, 0.11, transform=fig.transFigure,
                                      boxstyle="round,pad=0.005,rounding_size=0.015",
                                      linewidth=0.8, edgecolor="#3b6078", facecolor="#19344a"))
        fig.text(left + width / 2, 0.193, word, ha="center", color=white, fontsize=10)
    ax = fig.add_axes((0.66, 0.20, 0.29, 0.66), facecolor=navy)
    x = np.linspace(0, 1, 200)
    a = 0.8 * np.exp(-0.5 * ((x - 0.39) / 0.13) ** 2)
    b = 1.15 * np.exp(-0.5 * ((x - 0.60) / 0.14) ** 2)
    ax.fill_between(x, a, color=teal, alpha=0.10)
    ax.fill_between(x, b, color=amber, alpha=0.10)
    ax.plot(x, a, color=teal, linewidth=2, linestyle="--")
    ax.plot(x, b, color=amber, linewidth=2, linestyle="--")
    ax.plot(x, a + b, color=white, linewidth=2.8)
    ax.set_ylim(-0.04, 1.65)
    ax.axis("off")
    fig.text(0.80, 0.12, "Illustrative overlapping responses", ha="center", color="#a6bace", fontsize=9)
    fig.savefig(assets / "easi-banner.png", dpi=150, facecolor=navy,
                metadata={"Title": "EASI - illustrative analysis banner"})
    fig.savefig(assets / "easi-banner.svg", facecolor=navy,
                metadata={"Title": "EASI - Electrochemical Analysis Software Interface",
                          "Description": "Illustrative overlapping responses, not experimental measurements.",
                          "Date": None})
    svg_path = assets / "easi-banner.svg"
    svg_path.write_text("\n".join(line.rstrip() for line in svg_path.read_text(encoding="utf-8").splitlines()) + "\n",
                        encoding="utf-8")
    plt.close(fig)
    print("Documentation assets and synthetic CSV examples written.")


if __name__ == "__main__":
    main()
