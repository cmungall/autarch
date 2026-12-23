"""Focused tests for O-glycosyl hydrolase structural boundaries."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.hydrolase_hydrolyzing_o_glycosyl_compounds import (
    HydrolaseHydrolyzingOGlycosylCompounds,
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
        "RHEA:12252",
        "RHEA:15041",
        "RHEA:15049",
        "RHEA:17465",
        "RHEA:28102",
        "RHEA:28130",
        "RHEA:31347",
        "RHEA:34491",
        "RHEA:54540",
        "RHEA:56052",
    ],
)
def test_o_glycosyl_hydrolase_accepts_supported_residuals(
    rhea_id: str,
) -> None:
    """Accept aryl glycosides, nucleotide sugars, and named glucopyranosyl esters."""
    reaction = _load_evaluation_reaction(rhea_id)
    result = HydrolaseHydrolyzingOGlycosylCompounds().check_membership(reaction)
    assert result.is_member is True
    assert "glycos" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:25564",
        "RHEA:26180",
        "RHEA:27469",
        "RHEA:17793",
        "RHEA:25347",
        "RHEA:25351",
        "RHEA:53744",
        "RHEA:54448",
        "RHEA:11516",
        "RHEA:11948",
        "RHEA:19849",
        "RHEA:36307",
        "RHEA:12324",
    ],
)
def test_o_glycosyl_hydrolase_rejects_acyl_and_carrier_hydrolyses(
    rhea_id: str,
) -> None:
    """Reject nearby acyl, aminoacyl-tRNA, CoA, and redox carrier hydrolyses."""
    reaction = _load_evaluation_reaction(rhea_id)
    assert (
        HydrolaseHydrolyzingOGlycosylCompounds().check_membership(reaction).is_member
        is False
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:12296", "RHEA:15013", "RHEA:21756"])
def test_o_glycosyl_hydrolase_rejects_retained_glucoside_products(
    rhea_id: str,
) -> None:
    """Reject C-N hydrolyses where the glucoside remains intact in secologanin."""
    reaction = _load_evaluation_reaction(rhea_id)
    assert (
        HydrolaseHydrolyzingOGlycosylCompounds().check_membership(reaction).is_member
        is False
    )
