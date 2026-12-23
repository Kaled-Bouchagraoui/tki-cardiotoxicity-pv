"""Data integrity, SHA-256 verification, schema validation, and environment metadata."""

from __future__ import annotations

import hashlib
import importlib.metadata
import platform
import re
import sys
from pathlib import Path
from typing import Iterable

_LOCAL_PATH_PATTERNS = [
    re.compile(r"file:///([A-Za-z]:[/\\][^\s)\"'`>]+)", re.IGNORECASE),
    re.compile(r"[A-Za-z]:\\(?:Users|home|Documents and Settings)\\[^\s)\"'`>]+", re.IGNORECASE),
    re.compile(r"[A-Za-z]:/(?:Users|home)/[^\s)\"'`>]+", re.IGNORECASE),
    re.compile(r"[A-Za-z]:[/\\][^\s)\"'`>]*\.gemini[/\\][^\s)\"'`>]+", re.IGNORECASE),
]


def sanitize_local_paths(text: str) -> str:
    """Redact Windows/local user-specific paths while preserving relative paths."""
    out = text
    for pat in _LOCAL_PATH_PATTERNS:
        out = pat.sub("<REDACTED_LOCAL_PATH>", out)
    return out


def to_rel_posix(path: Path, root: Path | None = None) -> str:
    """Return a repository-relative POSIX path when under root, else a redacted string."""
    if root is not None:
        try:
            return path.resolve().relative_to(root.resolve()).as_posix()
        except ValueError:
            pass
    return sanitize_local_paths(path.as_posix())


class IntegrityError(RuntimeError):
    """Raised when a file hash, provenance check, or manifest integrity check fails."""


class SchemaValidationError(ValueError):
    """Raised when an input table or record fails required schema validation."""


def sha256_file(path: Path, chunk_size: int = 1024 * 1024) -> str:
    """Compute the SHA-256 hex digest of a file using streaming reads."""
    if not path.is_file():
        raise IntegrityError(f"Expected file does not exist: {path}")
    digest = hashlib.sha256()
    with path.open("rb") as fh:
        while True:
            chunk = fh.read(chunk_size)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def verify_sha256(path: Path, expected_sha256: str) -> str:
    """Verify a file's SHA-256 digest against an expected hex string (fail-closed)."""
    if not expected_sha256 or len(expected_sha256.strip()) != 64:
        raise IntegrityError(f"Invalid expected SHA-256 digest for {path}: {expected_sha256!r}")
    actual = sha256_file(path)
    expected = expected_sha256.strip().lower()
    if actual != expected:
        raise IntegrityError(
            f"SHA-256 mismatch for {path}: expected={expected}, actual={actual}"
        )
    return actual


def count_lines(path: Path) -> int:
    """Count newline-delimited lines in a binary-safe streaming pass."""
    if not path.is_file():
        raise IntegrityError(f"Expected file does not exist: {path}")
    count = 0
    last_byte = b""
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            count += chunk.count(b"\n")
            last_byte = chunk[-1:]
    if last_byte and last_byte != b"\n":
        count += 1
    return count


def validate_required_columns(
    actual_columns: Iterable[str],
    required_columns: Iterable[str],
    table_name: str,
) -> list[str]:
    """Validate that all required columns exist (case-insensitive check, fail-closed)."""
    actual_list = [c.strip() for c in actual_columns]
    actual_lower = {c.lower() for c in actual_list}
    missing = [c for c in required_columns if c.lower() not in actual_lower]
    if missing:
        raise SchemaValidationError(
            f"Table '{table_name}' is missing required columns: {missing}. "
            f"Observed columns: {actual_list}"
        )
    return actual_list


def collect_software_versions(
    packages: Iterable[str] = ("duckdb", "pandas", "pyarrow", "scipy", "requests", "pytest"),
) -> dict[str, str]:
    """Collect exact Python, OS, and installed package versions for lineage logging."""
    versions: dict[str, str] = {
        "python": sys.version.split()[0],
        "python_full": sys.version,
        "platform": platform.platform(),
    }
    for pkg in packages:
        try:
            versions[pkg] = importlib.metadata.version(pkg)
        except importlib.metadata.PackageNotFoundError:
            versions[pkg] = "not_installed"
    return versions
