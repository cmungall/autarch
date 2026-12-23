"""Residual context tests for acid-amino-acid ligase."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.acid_amino_acid_ligase import AcidAminoAcidLigase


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


def test_acid_amino_acid_ligase_accepts_udp_muramoyl_peptide_ligation() -> None:
    reaction = _load_rhea_reaction("RHEA:29563")

    result = AcidAminoAcidLigase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:21272", "RHEA:21532"])
def test_acid_amino_acid_ligase_rejects_glutathione_polyamine_ligations(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    result = AcidAminoAcidLigase().check_membership(reaction)

    assert result.is_member is False
