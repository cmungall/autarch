"""Focused tests for parent cyclase classification."""

from __future__ import annotations

from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
)
from autarch.ontology.cyclase import Cyclase

CHEBI_CYCLIC_GMP = "CHEBI:57746"
CHEBI_GMP = "CHEBI:58115"
CHEBI_AMP = "CHEBI:456215"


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


def test_cyclase_accepts_guanylate_cyclase() -> None:
    cls = Cyclase()
    reaction = _reaction(
        left=[{"chebi_id": CHEBI_GTP, "name": "GTP"}],
        right=[
            {"chebi_id": CHEBI_CYCLIC_GMP, "name": "3',5'-cyclic GMP"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
        ],
        label="GTP = 3',5'-cyclic GMP + diphosphate",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "cyclic nucleotide" in result.explanation.lower()


def test_cyclase_rejects_linear_gmp_product() -> None:
    cls = Cyclase()
    reaction = _reaction(
        left=[
            {"name": "XMP"},
            {"name": "L-glutamine"},
            {"chebi_id": CHEBI_ATP, "name": "ATP"},
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {"chebi_id": CHEBI_GMP, "name": "GMP"},
            {"name": "L-glutamate"},
            {"chebi_id": CHEBI_AMP, "name": "AMP"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 2},
        ],
        label="XMP + L-glutamine + ATP + H2O = GMP + L-glutamate + AMP + diphosphate + 2 H(+)",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_cyclase_rejects_cyclic_nucleotide_hydrolysis() -> None:
    cls = Cyclase()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_CYCLIC_GMP, "name": "3',5'-cyclic GMP"},
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {"chebi_id": CHEBI_GMP, "name": "GMP"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)"},
        ],
        label="3',5'-cyclic GMP + H2O = GMP + H(+)",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_cyclase_accepts_riboflavin_cyclic_phosphate_formation() -> None:
    cls = Cyclase()
    reaction = _reaction(
        left=[{"name": "FAD"}],
        right=[
            {"name": "riboflavin cyclic-4',5'-phosphate"},
            {"chebi_id": CHEBI_AMP, "name": "AMP"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)"},
        ],
        label="FAD = riboflavin cyclic-4',5'-phosphate + AMP + H(+)",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


def test_cyclase_accepts_supported_terpene_ring_closure_family() -> None:
    cls = Cyclase()
    reaction = _reaction(
        left=[{"name": "(2E,6E)-farnesyl diphosphate"}],
        right=[
            {"name": "(-)-(E)-beta-caryophyllene"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
        ],
        label="(2E,6E)-farnesyl diphosphate = (-)-(E)-beta-caryophyllene + diphosphate",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


def test_cyclase_rejects_oxidosqualene_neighbor() -> None:
    cls = Cyclase()
    reaction = _reaction(
        left=[{"name": "(S)-2,3-epoxysqualene"}],
        right=[{"name": "lanosterol"}],
        label="(S)-2,3-epoxysqualene = lanosterol",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
