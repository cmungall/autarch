"""Boundary tests for nitrogenous-group phosphotransferases."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.phosphotransferase_nitrogenous_group_as_acceptor import (
    PhosphotransferaseNitrogenousGroupAsAcceptor,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction with evaluator-style ChEBI SMILES hydration."""
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        reaction = term["reaction"]
        left_participants = []
        right_participants = []
        for participant in reaction["left_participants"]:
            chebi_id = participant.get("chebi_id")
            smiles = participant.get("smiles") or (
                chebi_to_smiles.get(chebi_id) if chebi_id else None
            )
            left_participants.append({**participant, "smiles": smiles})
        for participant in reaction["right_participants"]:
            chebi_id = participant.get("chebi_id")
            smiles = participant.get("smiles") or (
                chebi_to_smiles.get(chebi_id) if chebi_id else None
            )
            right_participants.append({**participant, "smiles": smiles})
        return Reaction.model_validate(
            {
                **reaction,
                "left_participants": left_participants,
                "right_participants": right_participants,
                "label": term.get("label", ""),
            }
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:11860", "RHEA:22720", "RHEA:22940", "RHEA:23880", "RHEA:24008"],
)
def test_nitrogenous_phosphotransferase_accepts_ec_273_boundaries(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseNitrogenousGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is True


def test_nitrogenous_phosphotransferase_rejects_protein_arginine_kinase() -> None:
    reaction = _load_rhea_reaction("RHEA:43384")
    result = PhosphotransferaseNitrogenousGroupAsAcceptor().check_membership(reaction)

    assert result.is_member is False
