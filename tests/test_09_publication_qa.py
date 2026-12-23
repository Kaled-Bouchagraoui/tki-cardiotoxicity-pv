from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))

from build_publication_package import sanitize  # noqa: E402


def test_sanitize_redacts_all_four_local_path_formats() -> None:
    samples = [
        r"See C:\Users\KALED.BOUCHAGRAOUI\projects\tki-cardiotoxicity-pv\manuscript\manuscript.md for details.",
        "See C:/Users/KALED.BOUCHAGRAOUI/projects/tki-cardiotoxicity-pv/artifacts/out.json for details.",
        "Link: [audit](file:///C:/Users/KALED.BOUCHAGRAOUI/.gemini/antigravity/scratch/tki-cardiotoxicity-pv/PROTOCOL.md)",
        r"Metadata: D:\home\researcher\.gemini\config\secret.json",
    ]
    for s in samples:
        cleaned = sanitize(s)
        assert "KALED.BOUCHAGRAOUI" not in cleaned
        assert "C:\\Users" not in cleaned
        assert "C:/Users" not in cleaned
        assert "file:///C:" not in cleaned
        assert "<REDACTED_LOCAL_PATH>" in cleaned


def test_license_and_zenodo_metadata_present_and_consistent() -> None:
    lic = ROOT / "LICENSE"
    assert lic.is_file()
    assert "MIT License" in lic.read_text(encoding="utf-8")

    zen = ROOT / "publication" / ".zenodo.json"
    if zen.is_file():
        data = json.loads(zen.read_text(encoding="utf-8"))
        assert data.get("license") == "MIT"
        raw_upper = json.dumps(data).upper()
        assert "KALED.BOUCHAGRAOUI" not in raw_upper
        assert "C:\\\\USERS" not in raw_upper
        assert "C:/USERS" not in raw_upper
        assert "FILE:///" not in raw_upper


def test_artifacts_contain_no_local_user_paths() -> None:
    import re
    artifacts_dir = ROOT / "artifacts"
    user_path_re = re.compile(r"[A-Za-z]:[/\\]{1,2}Users[/\\]{1,2}", re.IGNORECASE)
    for path in sorted(artifacts_dir.iterdir()):
        if path.suffix.lower() not in {".json", ".md", ".csv"}:
            continue
        raw = path.read_text(encoding="utf-8")
        assert not user_path_re.search(raw), f"Local user path exposed in {path.name}"
        assert "file:///C:" not in raw and "file:///c:" not in raw, f"file:/// URI exposed in {path.name}"
