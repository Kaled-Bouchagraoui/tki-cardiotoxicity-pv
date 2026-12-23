"""Dual-route 3D structural analysis package (Route A kinases; Route B non-kinase hERG)."""

__version__ = "0.2.0"


class StructuralRoutingError(RuntimeError):
    """Raised when a non-kinase target (e.g., hERG/KCNH2) is routed to KLIFS."""


class AlignmentCorrespondenceError(ValueError):
    """Raised when structural residue/atom correspondence is invalid or corrupted."""


def assert_klifs_eligible(target_id: str) -> None:
    """Fail-closed guard preventing hERG/KCNH2 from entering KLIFS code paths."""
    token = target_id.strip().upper()
    if token in {"KCNH2", "HERG", "Q12809", "AF-Q12809-F1"}:
        raise StructuralRoutingError(
            f"KLIFS routing forbidden for non-kinase ion channel target '{target_id}'. "
            "Route hERG/KCNH2 exclusively through src.structural_layer.route_b_herg."
        )
