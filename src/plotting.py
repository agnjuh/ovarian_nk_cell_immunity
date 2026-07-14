from pathlib import Path


def save_figure(fig, filename: str, figures_dir: Path) -> None:
    figures_dir.mkdir(parents=True, exist_ok=True)
    fig.savefig(figures_dir / filename, bbox_inches="tight", dpi=300)
