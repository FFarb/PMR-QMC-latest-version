#!/usr/bin/env python3
from pathlib import Path
from PIL import Image
import matplotlib.pyplot as plt

MOLECULES = ["C2H4", "H2O", "LiH", "H2"]
BASE = Path("/mnt/data")

ENERGY_FILES = {
    "C2H4": BASE / "energy_vs_betaC2H4.png",
    "H2O": BASE / "energy_vs_betaH2O.png",
    "LiH": BASE / "energy_vs_betaLiH.png",
    "H2": BASE / "energy_vs_betaH2.png",
}
SIGN_FILES = {
    "C2H4": BASE / "avg_sign_vs_betaC2H4.png",
    "H2O": BASE / "avg_sign_vs_betaH2O.png",
    "LiH": BASE / "avg_sign_vs_betaLiH.png",
    "H2": BASE / "avg_sign_vs_betaH2.png",
}

OUT_PNG = BASE / "PMRQMC_combined_figure.png"
OUT_PDF = BASE / "PMRQMC_combined_figure.pdf"


def load_image(path: Path) -> Image.Image:
    if not path.exists():
        raise FileNotFoundError(f"Missing input panel: {path}")
    return Image.open(path).convert("RGB")


def main() -> None:
    base_missing = [str(p) for p in [BASE] if not p.exists()]
    if base_missing:
        raise FileNotFoundError(f"Base directory not found: {BASE}")

    energy_imgs = {mol: load_image(ENERGY_FILES[mol]) for mol in MOLECULES}
    sign_imgs = {mol: load_image(SIGN_FILES[mol]) for mol in MOLECULES}

    max_w = max([img.width for img in energy_imgs.values()] + [img.width for img in sign_imgs.values()])
    max_h = max([img.height for img in energy_imgs.values()] + [img.height for img in sign_imgs.values()])

    target_w = max_w
    target_h = max_h

    dpi = 300
    fig_w = (2 * target_w) / dpi + 1.2
    fig_h = (4 * target_h) / dpi + 1.4

    fig, axes = plt.subplots(4, 2, figsize=(fig_w, fig_h), dpi=dpi, constrained_layout=True)

    for r, mol in enumerate(MOLECULES):
        e_img = energy_imgs[mol]
        s_img = sign_imgs[mol]

        axes[r, 0].imshow(e_img)
        axes[r, 1].imshow(s_img)

        for c in range(2):
            ax = axes[r, c]
            ax.set_xticks([])
            ax.set_yticks([])
            for spine in ax.spines.values():
                spine.set_visible(False)

        axes[r, 0].set_ylabel(mol, rotation=0, labelpad=38, va="center", fontsize=12, fontweight="bold")

    axes[0, 0].set_title("Energy vs Beta", fontsize=12, fontweight="bold", pad=8)
    axes[0, 1].set_title("Average Sign vs Beta", fontsize=12, fontweight="bold", pad=8)

    fig.suptitle("PMR-QMC: Energy and Average Sign vs Beta", fontsize=16, fontweight="bold")

    OUT_PNG.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT_PNG, dpi=600, bbox_inches="tight", pad_inches=0.03)
    fig.savefig(OUT_PDF, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)

    print(f"Composite figure saved:\n- {OUT_PNG}\n- {OUT_PDF}")


if __name__ == "__main__":
    main()
