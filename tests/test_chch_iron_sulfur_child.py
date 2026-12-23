"""Focused tests for CH-CH iron-sulfur oxidoreductase support."""

from __future__ import annotations

import json
from pathlib import Path

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.oxidoreductase_acting_on_the_ch_ch_group_of_donors_iron_sulfur_protein_as_acceptor import (
    CHEBI_FERREDOXIN_OXIDIZED,
    CHEBI_FERREDOXIN_REDUCED,
    OxidoreductaseActingOnTheCHCHGroupOfDonorsIronSulfurProteinAsAcceptor,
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


def test_chch_iron_sulfur_accepts_water_coupled_benzoyl_coa_oxygenation() -> None:
    """Accept ferredoxin-coupled water oxygenation of benzoyl-CoA."""
    reaction = _load_rhea_reaction("RHEA:29603")
    result = (
        OxidoreductaseActingOnTheCHCHGroupOfDonorsIronSulfurProteinAsAcceptor()
        .check_membership(reaction)
    )
    assert result.is_member is True


def test_chch_iron_sulfur_rejects_water_without_organic_oxygen_gain() -> None:
    """Do not treat water plus ferredoxin conversion alone as CH-CH redox."""
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_FERREDOXIN_OXIDIZED, name="oxidized ferredoxin"),
            Participant(smiles="O=C([O-])C1=CC=CC=C1", name="benzoyl substrate"),
            Participant(chebi_id=CHEBI_H2O, name="water"),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_FERREDOXIN_REDUCED, name="reduced ferredoxin"),
            Participant(smiles="O=C([O-])C1=CC=CC=C1", name="benzoyl product"),
            Participant(chebi_id=CHEBI_H_PLUS, name="hydron"),
        ],
    )

    result = (
        OxidoreductaseActingOnTheCHCHGroupOfDonorsIronSulfurProteinAsAcceptor()
        .check_membership(reaction)
    )
    assert result.is_member is False
