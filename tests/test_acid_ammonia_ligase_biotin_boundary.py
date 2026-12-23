"""Focused tests for acid-ammonia ligase biotin-protein boundaries."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.acid_ammonia_or_amide_ligase import AcidAmmoniaOrAmideLigase
from autarch.ontology.biotin_biotin_carboxyl_carrier_protein_ligase import (
    BiotinBiotinCarboxylCarrierProteinLigase,
)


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
    "rhea_id", ["RHEA:11204", "RHEA:11756", "RHEA:23668", "RHEA:24376"]
)
def test_acid_ammonia_ligase_rejects_specific_biotin_ligase_rows(
    rhea_id: str,
) -> None:
    """Biotin-protein ligation belongs to the specific biotin ligase branch."""
    reaction = _load_rhea_reaction(rhea_id)

    assert AcidAmmoniaOrAmideLigase().check_membership(reaction).is_member is False
    assert (
        BiotinBiotinCarboxylCarrierProteinLigase().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:21272", "RHEA:21532"])
def test_acid_ammonia_ligase_accepts_glutathione_polyamine_ligations(
    rhea_id: str,
) -> None:
    """Accept ATP-coupled glutathione addition to polyamine amine handles."""
    reaction = _load_rhea_reaction(rhea_id)

    result = AcidAmmoniaOrAmideLigase().check_membership(reaction)

    assert result.is_member is True
    assert "amide formation" in result.explanation


@pytest.mark.parametrize("rhea_id", ["RHEA:16085", "RHEA:28374"])
def test_acid_ammonia_ligase_rejects_udp_muramoyl_peptide_ligations(
    rhea_id: str,
) -> None:
    """Keep phosphorus-bearing UDP-muramoyl peptide ligations out of this child."""
    reaction = _load_rhea_reaction(rhea_id)

    result = AcidAmmoniaOrAmideLigase().check_membership(reaction)

    assert result.is_member is False
