"""Focused tests for aldehyde/oxo oxidoreductase parent residual contexts."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_CO2, CHEBI_H_PLUS
from autarch.ontology.oxidoreductase_acting_on_the_aldehyde_or_oxo_group_of_donors import (
    OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors,
)
from autarch.ontology.oxidoreductase_acting_on_the_aldehyde_or_oxo_group_of_donors_iron_sulfur_protein_as_acceptor import (
    OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsIronSulfurProteinAsAcceptor,
)
from autarch.ontology.oxidoreductase_acting_on_the_aldehyde_or_oxo_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor,
)

CHEBI_FE_II = "CHEBI:29033"
CHEBI_FE_III = "CHEBI:29034"
CHEBI_FORMATE = "CHEBI:15740"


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
        "RHEA:15189",
        "RHEA:21520",
        "RHEA:19221",
        "RHEA:12188",
        "RHEA:13457",
        "RHEA:19189",
    ],
)
def test_aldehyde_oxo_parent_accepts_residual_ec12_contexts(rhea_id: str) -> None:
    """Accept cytochrome-formate and lipoyl 2-oxoacid EC 1.2 parent rows."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors().check_membership(
        reaction,
    )

    assert result.is_member is True


def test_aldehyde_oxo_parent_rejects_bare_iron_formate_without_cytochrome() -> None:
    """Do not treat plain iron bookkeeping as a cytochrome acceptor pair."""
    reaction = Reaction(
        label="Fe(III) + formate = Fe(II) + CO2 + H(+)",
        left_participants=[
            Participant(chebi_id=CHEBI_FE_III, name="iron(3+)"),
            Participant(
                chebi_id=CHEBI_FORMATE,
                name="formate",
                smiles="[H]C(=O)[O-]",
            ),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_FE_II, name="iron(2+)"),
            Participant(chebi_id=CHEBI_CO2, name="carbon dioxide"),
            Participant(chebi_id=CHEBI_H_PLUS, name="hydron"),
        ],
    )

    result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors().check_membership(
        reaction,
    )

    assert result.is_member is False


def test_iron_sulfur_aldehyde_oxo_accepts_aldehyde_to_carboxylate_oxidation() -> None:
    """Accept ferredoxin-linked aldehyde oxidation when a new carboxylate appears."""
    reaction = _load_rhea_reaction("RHEA:24148")

    child_result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsIronSulfurProteinAsAcceptor().check_membership(
        reaction
    )
    parent_result = (
        OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors().check_membership(
            reaction,
        )
    )

    assert child_result.is_member is True
    assert parent_result.is_member is True


def test_iron_sulfur_aldehyde_oxo_rejects_unchanged_aldehyde_chch_redox() -> None:
    """Reject ferredoxin CH-CH redox rows where aldehyde/carboxylate state is unchanged."""
    reaction = _load_rhea_reaction("RHEA:24752")

    child_result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsIronSulfurProteinAsAcceptor().check_membership(
        reaction
    )
    parent_result = (
        OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors().check_membership(
            reaction,
        )
    )

    assert child_result.is_member is False
    assert parent_result.is_member is False


def test_aldehyde_oxo_nadp_accepts_reverse_atp_semialdehyde_reduction() -> None:
    """Accept direction-neutral ATP/NADPH carboxylate reduction to semialdehyde."""
    reaction = _load_rhea_reaction("RHEA:33207")

    child_result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )
    parent_result = (
        OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors().check_membership(
            reaction,
        )
    )

    assert child_result.is_member is True
    assert parent_result.is_member is True


def test_aldehyde_oxo_nad_accepts_mycothiol_formaldehyde_adduct() -> None:
    """Accept mycothiol formaldehyde adduct oxidation to an S-formyl thioester."""
    reaction = _load_rhea_reaction("RHEA:28502")

    child_result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )
    parent_result = (
        OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonors().check_membership(
            reaction,
        )
    )

    assert child_result.is_member is True
    assert parent_result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:19981", "RHEA:19985"])
def test_aldehyde_oxo_nad_keeps_glutathione_hydroxymethyl_rows_negative(
    rhea_id: str,
) -> None:
    """Do not move glutathione S-hydroxymethyl dehydrogenases into EC 1.2."""
    reaction = _load_rhea_reaction(rhea_id)

    result = OxidoreductaseActingOnTheAldehydeOrOxoGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert result.is_member is False
