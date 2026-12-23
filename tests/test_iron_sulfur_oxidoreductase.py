"""Focused tests for iron-sulfur donor oxidoreductase classification."""

from __future__ import annotations

from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH4,
    CHEBI_O2,
)
from autarch.ontology.oxidoreductase_acting_on_iron_sulfur_proteins import (
    CHEBI_DIHYDROGEN,
    CHEBI_DINITROGEN,
    CHEBI_FERREDOXIN_OXIDIZED,
    CHEBI_FERREDOXIN_REDUCED,
    CHEBI_RUBREDOXIN_OXIDIZED,
    CHEBI_RUBREDOXIN_REDUCED,
    OxidoreductaseActingOnIronSulfurProteins,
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


def test_iron_sulfur_parent_accepts_ferredoxin_nadp_acceptor() -> None:
    cls = OxidoreductaseActingOnIronSulfurProteins()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_FERREDOXIN_REDUCED, "name": "reduced [2Fe-2S]-[ferredoxin]", "count": 2},
            {"chebi_id": CHEBI_NADP_PLUS, "name": "NADP(+)"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)"},
        ],
        right=[
            {"chebi_id": CHEBI_FERREDOXIN_OXIDIZED, "name": "oxidized [2Fe-2S]-[ferredoxin]", "count": 2},
            {"chebi_id": CHEBI_NADPH, "name": "NADPH"},
        ],
        label="2 reduced [2Fe-2S]-[ferredoxin] + NADP(+) + H(+) = 2 oxidized [2Fe-2S]-[ferredoxin] + NADPH",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "nad" in result.explanation.lower()


def test_iron_sulfur_parent_accepts_rubredoxin_nad_acceptor() -> None:
    cls = OxidoreductaseActingOnIronSulfurProteins()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_RUBREDOXIN_REDUCED, "name": "iron(2+)", "count": 2},
            {"chebi_id": CHEBI_NAD_PLUS, "name": "NAD(+)"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)"},
        ],
        right=[
            {"chebi_id": CHEBI_RUBREDOXIN_OXIDIZED, "name": "iron(3+)", "count": 2},
            {"chebi_id": CHEBI_NADH, "name": "NADH"},
        ],
        label="2 reduced [rubredoxin] + NAD(+) + H(+) = 2 oxidized [rubredoxin] + NADH",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "nad" in result.explanation.lower()


def test_iron_sulfur_parent_accepts_nitrogenase_pattern() -> None:
    cls = OxidoreductaseActingOnIronSulfurProteins()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_DINITROGEN, "name": "N2"},
            {"chebi_id": CHEBI_FERREDOXIN_REDUCED, "name": "reduced [2Fe-2S]-[ferredoxin]", "count": 8},
            {"chebi_id": CHEBI_ATP, "name": "ATP", "count": 16},
            {"chebi_id": CHEBI_H2O, "name": "water", "count": 16},
        ],
        right=[
            {"chebi_id": CHEBI_DIHYDROGEN, "name": "H2"},
            {"chebi_id": CHEBI_FERREDOXIN_OXIDIZED, "name": "oxidized [2Fe-2S]-[ferredoxin]", "count": 8},
            {"chebi_id": CHEBI_NH4, "name": "NH4(+)", "count": 2},
            {"chebi_id": CHEBI_ADP, "name": "ADP", "count": 16},
        ],
        label="N2 + 8 reduced [2Fe-2S]-[ferredoxin] + 16 ATP + 16 H2O = H2 + 8 oxidized [2Fe-2S]-[ferredoxin] + 2 NH4(+) + 16 ADP",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "nitrogenase" in result.explanation.lower()


def test_iron_sulfur_parent_rejects_ferredoxin_oxygenase_branch() -> None:
    cls = OxidoreductaseActingOnIronSulfurProteins()
    reaction = _reaction(
        left=[
            {"smiles": "CCCCCCCCCCCCCCCCCC(=O)S", "name": "octadecanoyl-[ACP]"},
            {"chebi_id": CHEBI_FERREDOXIN_REDUCED, "name": "reduced [2Fe-2S]-[ferredoxin]", "count": 2},
            {"chebi_id": CHEBI_O2, "name": "O2"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 2},
        ],
        right=[
            {"smiles": "CCCCCCCC/C=C\\CCCCCCCC(=O)S", "name": "(9Z)-octadecenoyl-[ACP]"},
            {"chebi_id": CHEBI_FERREDOXIN_OXIDIZED, "name": "oxidized [2Fe-2S]-[ferredoxin]", "count": 2},
            {"chebi_id": CHEBI_H2O, "name": "H2O", "count": 2},
        ],
        label="octadecanoyl-[ACP] + 2 reduced [2Fe-2S]-[ferredoxin] + O2 = (9Z)-octadecenoyl-[ACP] + 2 oxidized [2Fe-2S]-[ferredoxin] + 2 H2O",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_iron_sulfur_parent_rejects_ferredoxin_as_acceptor() -> None:
    cls = OxidoreductaseActingOnIronSulfurProteins()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_DIHYDROGEN, "name": "H2", "count": 2},
            {"chebi_id": CHEBI_FERREDOXIN_OXIDIZED, "name": "oxidized [2Fe-2S]-[ferredoxin]", "count": 2},
            {"chebi_id": CHEBI_NAD_PLUS, "name": "NAD(+)"},
        ],
        right=[
            {"chebi_id": CHEBI_FERREDOXIN_REDUCED, "name": "reduced [2Fe-2S]-[ferredoxin]", "count": 2},
            {"chebi_id": CHEBI_NADH, "name": "NADH"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 3},
        ],
        label="2 H2 + 2 oxidized [2Fe-2S]-[ferredoxin] + NAD(+) = 2 reduced [2Fe-2S]-[ferredoxin] + NADH + 3 H(+)",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_iron_sulfur_parent_rejects_rubredoxin_superoxide_branch() -> None:
    cls = OxidoreductaseActingOnIronSulfurProteins()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_RUBREDOXIN_REDUCED, "name": "iron(2+)"},
            {"smiles": "[O][O-]", "name": "superoxide"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)", "count": 2},
        ],
        right=[
            {"chebi_id": CHEBI_RUBREDOXIN_OXIDIZED, "name": "iron(3+)"},
            {"chebi_id": CHEBI_H2O2, "name": "H2O2"},
        ],
        label="reduced [rubredoxin] + superoxide + 2 H(+) = oxidized [rubredoxin] + H2O2",
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
