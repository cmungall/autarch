"""Focused tests for acid-anhydride parent direct hydrolysis contexts."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.hydrolase_acting_on_acid_anhydrides import (
    HydrolaseActingOnAcidAnhydrides,
)

CHEBI_SMILES = json.loads(Path("cache/chebi_smiles.json").read_text())


def _participant_from_cache(participant: dict[str, Any]) -> Participant:
    """Build participants the same way the evaluator does."""
    chebi_id = participant.get("chebi_id")
    return Participant(
        chebi_id=chebi_id,
        smiles=participant.get("smiles")
        or (CHEBI_SMILES.get(chebi_id) if chebi_id else None),
        inchi=participant.get("inchi"),
        location=participant.get("location"),
        name=participant.get("name"),
        polymer_index=participant.get("polymer_index"),
        polymer_type=participant.get("polymer_type"),
    )


def _load_evaluation_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction using evaluator-style ChEBI fallback."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue

        reaction = term["reaction"]
        return Reaction(
            left_participants=[
                _participant_from_cache(participant)
                for participant in reaction["left_participants"]
            ],
            right_participants=[
                _participant_from_cache(participant)
                for participant in reaction["right_participants"]
            ],
            label=term.get("label", ""),
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11232",
        "RHEA:14965",
        "RHEA:15221",
        "RHEA:16837",
        "RHEA:17041",
        "RHEA:23680",
        "RHEA:27449",
        "RHEA:22452",
        "RHEA:36795",
        "RHEA:36799",
    ],
)
def test_acid_anhydride_parent_accepts_direct_hydrolysis_residuals(
    rhea_id: str,
) -> None:
    """Accept parent acid-anhydride hydrolysis rows missed by child wrappers."""
    reaction = _load_evaluation_reaction(rhea_id)
    result = HydrolaseActingOnAcidAnhydrides().check_membership(reaction)
    assert result.is_member is True
    assert "acid anhydride" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13973",
        "RHEA:15181",
        "RHEA:20852",
    ],
)
def test_acid_anhydride_parent_rejects_transport_coupled_hydrolysis(
    rhea_id: str,
) -> None:
    """Reject transport rows even when an ATP or diphosphate hydrolysis subreaction is present."""
    reaction = _load_evaluation_reaction(rhea_id)
    assert (
        HydrolaseActingOnAcidAnhydrides().check_membership(reaction).is_member is False
    )
