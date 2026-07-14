from pathlib import Path


def get_project_root() -> Path:
    return Path(__file__).resolve().parents[1]


def make_directory(path: Path) -> None:
    path.mkdir(parents=True, exist_ok=True)
