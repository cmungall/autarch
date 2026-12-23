"""Focused tests for acyl-CoA dehydrogenase boundaries."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.ontology.acyl_coa_dehydrogenase_activity import (
    AcylCoADehydrogenaseActivity,
)


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction with ChEBI SMILES filled in."""
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        reaction = term["reaction"]
        return Reaction(
            left_participants=[
                Participant(
                    chebi_id=participant.get("chebi_id"),
                    smiles=participant.get("smiles")
                    or chebi_to_smiles.get(participant.get("chebi_id")),
                    inchi=participant.get("inchi"),
                    location=participant.get("location"),
                    name=participant.get("name"),
                    polymer_index=participant.get("polymer_index"),
                    polymer_type=participant.get("polymer_type"),
                    count=participant.get("count") or 1,
                )
                for participant in reaction["left_participants"]
            ],
            right_participants=[
                Participant(
                    chebi_id=participant.get("chebi_id"),
                    smiles=participant.get("smiles")
                    or chebi_to_smiles.get(participant.get("chebi_id")),
                    inchi=participant.get("inchi"),
                    location=participant.get("location"),
                    name=participant.get("name"),
                    polymer_index=participant.get("polymer_index"),
                    polymer_type=participant.get("polymer_type"),
                    count=participant.get("count") or 1,
                )
                for participant in reaction["right_participants"]
            ],
            label=term.get("label", ""),
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize("rhea_id", ["RHEA:24004", "RHEA:13389", "RHEA:14477"])
def test_acyl_coa_dehydrogenase_accepts_fatty_acyl_coa_examples(rhea_id: str) -> None:
    """Accept ordinary fatty acyl-CoA dehydrogenase examples."""
    reaction = _load_rhea_reaction(rhea_id)

    result = AcylCoADehydrogenaseActivity().check_membership(reaction)

    assert result.is_member is True


def test_acyl_coa_dehydrogenase_rejects_aromatic_benzylsuccinyl_coa_boundary() -> None:
    """Reject the aryl-substituted benzylsuccinyl-CoA dehydrogenase branch."""
    reaction = _load_rhea_reaction("RHEA:20876")

    result = AcylCoADehydrogenaseActivity().check_membership(reaction)

    assert result.is_member is False
