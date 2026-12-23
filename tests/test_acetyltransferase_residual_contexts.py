"""Focused tests for broad acetyltransferase residual contexts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.acetyltransferase import Acetyltransferase
from autarch.ontology.c_acyltransferase_activity import CAcyltransferaseActivity


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master identifier."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        return Reaction.model_validate(
            {
                **term["reaction"],
                "label": term.get("label", ""),
            }
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11048",
        "RHEA:11844",
        "RHEA:16625",
        "RHEA:20393",
        "RHEA:20736",
        "RHEA:21036",
    ],
)
def test_acetyltransferase_accepts_narrow_residual_contexts(
    rhea_id: str,
) -> None:
    """Accept exact acetyl-specific residual contexts."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acetyltransferase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11844", "RHEA:20736"])
def test_c_acyltransferase_accepts_small_acceptor_c_acetylation(
    rhea_id: str,
) -> None:
    """Accept small carbon acceptor acetyl-CoA condensations as C-acylation."""
    reaction = _load_rhea_reaction(rhea_id)

    result = CAcyltransferaseActivity().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:12765", "RHEA:21912"])
def test_c_acyltransferase_rejects_oxidative_acetyl_coa_formation(
    rhea_id: str,
) -> None:
    """Reject reverse-oriented oxidative acetyl-CoA formation."""
    reaction = _load_rhea_reaction(rhea_id)

    result = CAcyltransferaseActivity().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:12765", "RHEA:21912"])
def test_acetyltransferase_rejects_oxidative_acetyl_coa_formation(
    rhea_id: str,
) -> None:
    """Keep oxidative acetyl-CoA formation out of the broad parent."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acetyltransferase().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:11552", "RHEA:36183"])
def test_acetyltransferase_rejects_lipid_acetyl_hydrolysis_and_assembly(
    rhea_id: str,
) -> None:
    """Keep lipid acetyl hydrolysis and phosphocholine assembly out."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acetyltransferase().check_membership(reaction)

    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:28042", "RHEA:61020"])
def test_acetyltransferase_rejects_mixed_c_acetyl_redox_and_sam_contexts(
    rhea_id: str,
) -> None:
    """Keep mixed C-acetyl, redox, and SAM contexts out of the broad parent."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acetyltransferase().check_membership(reaction)

    assert result.is_member is False
