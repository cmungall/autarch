"""Tests for generic hydroperoxide peroxidase chemistry."""

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_H2O
from autarch.ontology.oxidoreductase_acting_on_peroxide_as_acceptor import (
    OxidoreductaseActingOnPeroxideAsAcceptor,
)
from autarch.ontology.peroxidase import Peroxidase

CHEBI_ALCOHOL = "CHEBI:30879"
CHEBI_CYSTEINYL_PROTEIN = "CHEBI:29950"
CHEBI_HYDROPEROXIDE = "CHEBI:35924"
CHEBI_PROTEIN_DISULFIDE = "CHEBI:50058"


def test_peroxidase_accepts_hydroperoxide_dithiol_reduction() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(
                chebi_id=CHEBI_HYDROPEROXIDE,
                smiles="*OO",
                name="a hydroperoxide",
            ),
            Participant(
                chebi_id=CHEBI_CYSTEINYL_PROTEIN,
                smiles="*N[C@@H](CS)C(*)=O",
                count=2,
                name="[protein]-dithiol",
            ),
        ],
        right_participants=[
            Participant(
                chebi_id=CHEBI_PROTEIN_DISULFIDE,
                smiles="*N[C@@H](CSSC[C@H](N*)C(*)=O)C(*)=O",
                name="[protein]-disulfide",
            ),
            Participant(chebi_id=CHEBI_ALCOHOL, smiles="*O", name="an alcohol"),
            Participant(chebi_id=CHEBI_H2O, smiles="O", name="water"),
        ],
    )

    result = Peroxidase().check_membership_impl(reaction)
    parent_result = OxidoreductaseActingOnPeroxideAsAcceptor().check_membership_impl(
        reaction
    )

    assert result.is_member is True
    assert parent_result.is_member is True


def test_peroxidase_rejects_generic_hydroperoxide_without_dithiol_redox() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(
                chebi_id=CHEBI_HYDROPEROXIDE,
                smiles="CCOO",
                name="a hydroperoxide",
            ),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_ALCOHOL, smiles="CCO", name="an alcohol"),
            Participant(chebi_id=CHEBI_H2O, smiles="O", name="water"),
        ],
    )

    result = Peroxidase().check_membership_impl(reaction)
    parent_result = OxidoreductaseActingOnPeroxideAsAcceptor().check_membership_impl(
        reaction
    )

    assert result.is_member is False
    assert parent_result.is_member is False
