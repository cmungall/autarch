"""Focused tests for molybdenum/tungsten transferase classification."""

from __future__ import annotations

from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_AMP, CHEBI_ATP, CHEBI_DIPHOSPHATE, CHEBI_H_PLUS
from autarch.ontology.molybdenum_tungsten_transferase import (
    CHEBI_ADENYLYL_MOLYBDOPTERIN,
    CHEBI_MOLYBDATE,
    CHEBI_MO_MOLYBDOPTERIN,
    MolybdenumTungstenTransferase,
)

CHEBI_MOLYBDOPTERIN = "CHEBI:58698"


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


def test_molybdenum_transferase_accepts_molybdate_insertion() -> None:
    cls = MolybdenumTungstenTransferase()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_ADENYLYL_MOLYBDOPTERIN, "name": "adenylyl-molybdopterin"},
            {"chebi_id": CHEBI_MOLYBDATE, "name": "molybdate"},
        ],
        right=[
            {"chebi_id": CHEBI_MO_MOLYBDOPTERIN, "name": "Mo-molybdopterin"},
            {"chebi_id": CHEBI_AMP, "name": "AMP"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "molybdate" in result.explanation.lower()


def test_molybdenum_transferase_rejects_molybdopterin_adenylylation() -> None:
    cls = MolybdenumTungstenTransferase()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_MOLYBDOPTERIN, "name": "molybdopterin"},
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)"},
        ],
        right=[
            {"chebi_id": CHEBI_ADENYLYL_MOLYBDOPTERIN, "name": "adenylyl-molybdopterin"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_molybdenum_transferase_rejects_molybdate_transport() -> None:
    cls = MolybdenumTungstenTransferase()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_MOLYBDATE, "name": "molybdate(out)"},
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
        ],
        right=[
            {"chebi_id": CHEBI_MOLYBDATE, "name": "molybdate(in)"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
