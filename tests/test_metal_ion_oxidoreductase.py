from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_O2,
)
from autarch.ontology.oxidoreductase_acting_on_metal_ions import (
    CHEBI_FE2,
    CHEBI_FE3,
    CHEBI_HG0,
    CHEBI_HG2,
    CHEBI_L_ASCORBATE,
    CHEBI_MONODEHYDRO_L_ASCORBATE,
    OxidoreductaseActingOnMetalIons,
)


def test_metal_ion_oxidoreductase_accepts_mercury_nadp_redox() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_HG0, name="mercury(0)"),
            Participant(chebi_id=CHEBI_NADP_PLUS, name="NADP(+)"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_HG2, name="mercury(2+)"),
            Participant(chebi_id=CHEBI_NADPH, name="NADPH"),
        ],
    )

    assert (
        OxidoreductaseActingOnMetalIons().check_membership(reaction).is_member is True
    )


def test_metal_ion_oxidoreductase_accepts_cobalamin_redox() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="2 cob(II)alamin"),
            Participant(chebi_id=CHEBI_NADP_PLUS, name="NADP(+)"),
        ],
        right_participants=[
            Participant(name="2 aquacob(III)alamin"),
            Participant(chebi_id=CHEBI_NADPH, name="NADPH"),
        ],
    )

    assert (
        OxidoreductaseActingOnMetalIons().check_membership(reaction).is_member is True
    )


def test_metal_ion_oxidoreductase_accepts_ascorbate_ferrireductase() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_FE3, name="iron(3+)"),
            Participant(chebi_id=CHEBI_L_ASCORBATE, name="L-ascorbate"),
        ],
        right_participants=[
            Participant(
                chebi_id=CHEBI_MONODEHYDRO_L_ASCORBATE,
                name="monodehydro-L-ascorbate radical",
            ),
            Participant(chebi_id=CHEBI_FE2, name="iron(2+)"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
    )

    assert (
        OxidoreductaseActingOnMetalIons().check_membership(reaction).is_member is True
    )


def test_metal_ion_oxidoreductase_rejects_protein_bound_cytochrome_carrier() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_FE2, name="iron(2+)"),
            Participant(chebi_id=CHEBI_O2, name="O2"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_FE3, name="iron(3+)"),
            Participant(chebi_id=CHEBI_H2O, name="H2O"),
        ],
        label="Fe(II)-[cytochrome c] + O2 = Fe(III)-[cytochrome c] + H2O",
    )

    assert (
        OxidoreductaseActingOnMetalIons().check_membership(reaction).is_member is False
    )
