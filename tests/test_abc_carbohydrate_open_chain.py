"""Tests for open-chain monosaccharide ABC transport."""

from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.abc_type_carbohydrate_transporter import (
    ABCTypeCarbohydrateTransporter,
)
from autarch.ontology.transport_utils import is_carbohydrate_or_derivative

CHEBI_ALDEHYDO_D_ALLOSE = "CHEBI:40822"
ALDEHYDO_D_ALLOSE_SMILES = "[H]C(=O)[C@H](O)[C@H](O)[C@H](O)[C@H](O)CO"


def test_open_chain_allose_is_carbohydrate_like() -> None:
    participant = Participant(
        chebi_id=CHEBI_ALDEHYDO_D_ALLOSE,
        smiles=ALDEHYDO_D_ALLOSE_SMILES,
        name="aldehydo-D-allose",
    )

    assert is_carbohydrate_or_derivative(participant) is True


def test_abc_carbohydrate_transporter_accepts_open_chain_allose() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(
                chebi_id=CHEBI_ALDEHYDO_D_ALLOSE,
                smiles=ALDEHYDO_D_ALLOSE_SMILES,
                location="out",
                name="aldehydo-D-allose",
            ),
            Participant(chebi_id=CHEBI_ATP),
            Participant(chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            Participant(
                chebi_id=CHEBI_ALDEHYDO_D_ALLOSE,
                smiles=ALDEHYDO_D_ALLOSE_SMILES,
                location="in",
                name="aldehydo-D-allose",
            ),
            Participant(chebi_id=CHEBI_ADP),
            Participant(chebi_id=CHEBI_PHOSPHATE),
            Participant(chebi_id=CHEBI_H_PLUS),
        ],
    )

    result = ABCTypeCarbohydrateTransporter().check_membership_impl(reaction)

    assert result.is_member is True
