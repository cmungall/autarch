"""Focused tests for heme-group donor oxidoreductase classification."""

from __future__ import annotations

from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H2O2, CHEBI_H_PLUS, CHEBI_O2
from autarch.ontology.oxidoreductase_acting_on_a_heme_group_of_donors import (
    CHEBI_FE_II,
    CHEBI_FE_III,
    CHEBI_NITRATE,
    CHEBI_NITRITE,
    OxidoreductaseActingOnAHemeGroupOfDonors,
)


class ParticipantInput(TypedDict, total=False):
    """Subset of participant fields used in classifier tests."""

    chebi_id: str
    smiles: str
    name: str
    count: int


def _reaction(
    left: list[ParticipantInput],
    right: list[ParticipantInput],
    label: str,
) -> Reaction:
    return Reaction(
        left_participants=[Participant(**participant) for participant in left],
        right_participants=[Participant(**participant) for participant in right],
        label=label,
    )


def test_heme_group_parent_accepts_cytochrome_nitrate_reduction() -> None:
    cls = OxidoreductaseActingOnAHemeGroupOfDonors()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_FE_II, "name": "Fe(II)-[cytochrome]", "count": 2},
            {"chebi_id": CHEBI_NITRATE, "name": "nitrate"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 2},
        ],
        right=[
            {"chebi_id": CHEBI_FE_III, "name": "Fe(III)-[cytochrome]", "count": 2},
            {"chebi_id": CHEBI_NITRITE, "name": "nitrite"},
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        label="2 Fe(II)-[cytochrome] + nitrate + 2 H(+) = 2 Fe(III)-[cytochrome] + nitrite + H2O",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "nitrate" in result.explanation.lower()


def test_heme_group_parent_accepts_cytochrome_feiii_reduction() -> None:
    cls = OxidoreductaseActingOnAHemeGroupOfDonors()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_FE_III, "name": "Fe(3+)"},
            {"chebi_id": CHEBI_FE_II, "name": "Fe(II)-[cytochrome c]"},
        ],
        right=[
            {"chebi_id": CHEBI_FE_II, "name": "Fe(2+)"},
            {"chebi_id": CHEBI_FE_III, "name": "Fe(III)-[cytochrome c]"},
        ],
        label="Fe(3+) + Fe(II)-[cytochrome c] = Fe(2+) + Fe(III)-[cytochrome c]",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "fe(iii)" in result.explanation.lower()


def test_heme_group_parent_rejects_cytochrome_c_oxygen_acceptor() -> None:
    cls = OxidoreductaseActingOnAHemeGroupOfDonors()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_FE_II, "name": "Fe(II)-[cytochrome c]", "count": 4},
            {"chebi_id": CHEBI_O2, "name": "O2"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 8},
        ],
        right=[
            {"chebi_id": CHEBI_FE_III, "name": "Fe(III)-[cytochrome c]", "count": 4},
            {"chebi_id": CHEBI_H2O, "name": "water", "count": 2},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 4},
        ],
        label="4 Fe(II)-[cytochrome c] + O2 + 8 H(+)(in) = 4 Fe(III)-[cytochrome c] + 2 H2O + 4 H(+)(out)",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_heme_group_parent_rejects_cytochrome_as_lactate_acceptor() -> None:
    cls = OxidoreductaseActingOnAHemeGroupOfDonors()
    reaction = _reaction(
        left=[
            {"smiles": "CC(O)C(=O)[O-]", "name": "(R)-lactate"},
            {"chebi_id": CHEBI_FE_III, "name": "Fe(III)-[cytochrome c]", "count": 2},
        ],
        right=[
            {"chebi_id": CHEBI_FE_II, "name": "Fe(II)-[cytochrome c]", "count": 2},
            {"smiles": "CC(=O)C(=O)[O-]", "name": "pyruvate"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 2},
        ],
        label="(R)-lactate + 2 Fe(III)-[cytochrome c] = 2 Fe(II)-[cytochrome c] + pyruvate + 2 H(+)",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_heme_group_parent_rejects_cytochrome_peroxide_acceptor() -> None:
    cls = OxidoreductaseActingOnAHemeGroupOfDonors()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_FE_II, "name": "Fe(II)-[cytochrome c]", "count": 2},
            {"chebi_id": CHEBI_H2O2, "name": "H2O2"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 2},
        ],
        right=[
            {"chebi_id": CHEBI_FE_III, "name": "Fe(III)-[cytochrome c]", "count": 2},
            {"chebi_id": CHEBI_H2O, "name": "water", "count": 2},
        ],
        label="2 Fe(II)-[cytochrome c] + H2O2 + 2 H(+) = 2 Fe(III)-[cytochrome c] + 2 H2O",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
