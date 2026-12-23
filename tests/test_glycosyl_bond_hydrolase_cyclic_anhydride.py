"""Focused tests for cyclic glycosidic anhydride hydrolysis."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.hydrolase_acting_on_glycosyl_bonds import (
    HydrolaseActingOnGlycosylBonds,
)

CHEBI_SMILES = json.loads(Path("cache/chebi_smiles.json").read_text())


def _participant_from_cache(participant: dict[str, Any]) -> Participant:
    """Build participants using the same ChEBI fallback as the evaluator."""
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
    """Load a cached RHEA reaction using evaluator-style participants."""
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


def test_glycosyl_bond_hydrolase_accepts_cyclic_fructose_dianhydride() -> None:
    """Accept water opening of a cyclic glycosidic anhydride to a disaccharide."""
    reaction = _load_evaluation_reaction("RHEA:15041")
    result = HydrolaseActingOnGlycosylBonds().check_membership(reaction)
    assert result.is_member is True
    assert "cyclic glycosidic anhydride" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10440",
        "RHEA:10700",
        "RHEA:34795",
    ],
)
def test_glycosyl_bond_hydrolase_rejects_one_to_one_hydrolytic_neighbors(
    rhea_id: str,
) -> None:
    """Reject lactone, epoxide, and cyclic phosphate ring openings."""
    reaction = _load_evaluation_reaction(rhea_id)
    assert (
        HydrolaseActingOnGlycosylBonds().check_membership(reaction).is_member is False
    )
