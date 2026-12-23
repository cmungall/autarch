"""Focused tests for carbon-phosphorus bond hydrolase classification."""

from __future__ import annotations

from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.hydrolase_acting_on_carbon_phosphorus_bonds import (
    HydrolaseActingOnCarbonPhosphorusBonds,
)

CHEBI_PHOSPHATE_RHEA = "CHEBI:16838"


class ParticipantInput(TypedDict, total=False):
    """Subset of participant fields used in classifier tests."""

    chebi_id: str
    smiles: str
    name: str


def _reaction(left: list[ParticipantInput], right: list[ParticipantInput]) -> Reaction:
    return Reaction(
        left_participants=[Participant(**participant) for participant in left],
        right_participants=[Participant(**participant) for participant in right],
    )


def test_cp_hydrolase_accepts_direct_cp_bond_cleavage() -> None:
    cls = HydrolaseActingOnCarbonPhosphorusBonds()
    reaction = _reaction(
        left=[
            {
                "smiles": "[H]C(=O)CP(=O)([O-])O",
                "name": "phosphonoacetaldehyde(1-)",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "[H]O[H]", "name": "water"},
        ],
        right=[
            {"smiles": "[H]C(C)=O", "name": "acetaldehyde"},
            {
                "chebi_id": CHEBI_PHOSPHATE_RHEA,
                "smiles": "O=P([O-])([O-])O",
                "name": "phosphate",
            },
            {"chebi_id": CHEBI_H_PLUS, "smiles": "[H+]", "name": "H(+)"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "carbon-phosphorus" in result.explanation.lower()


def test_cp_hydrolase_rejects_phosphoglycolate_phosphate_ester() -> None:
    cls = HydrolaseActingOnCarbonPhosphorusBonds()
    reaction = _reaction(
        left=[
            {
                "smiles": "O=C([O-])COP(=O)([O-])[O-]",
                "name": "2-phosphonatoglycolate(3-)",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "[H]O[H]", "name": "water"},
        ],
        right=[
            {"smiles": "O=C([O-])CO", "name": "glycolate"},
            {
                "chebi_id": CHEBI_PHOSPHATE_RHEA,
                "smiles": "O=P([O-])([O-])O",
                "name": "phosphate",
            },
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_cp_hydrolase_rejects_phosphoenolpyruvate_phosphate_ester() -> None:
    cls = HydrolaseActingOnCarbonPhosphorusBonds()
    reaction = _reaction(
        left=[
            {
                "smiles": "C=C(OP(=O)([O-])[O-])C(=O)[O-]",
                "name": "phosphonatoenolpyruvate",
            },
            {"chebi_id": CHEBI_H2O, "smiles": "[H]O[H]", "name": "water"},
        ],
        right=[
            {"smiles": "CC(=O)C(=O)[O-]", "name": "pyruvate"},
            {
                "chebi_id": CHEBI_PHOSPHATE_RHEA,
                "smiles": "O=P([O-])([O-])O",
                "name": "phosphate",
            },
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
