from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_ACETYL_COA, CHEBI_COA, CHEBI_H_PLUS
from autarch.ontology.l_amino_acid_n_acetyltransferase_activity import (
    LAminoAcidNAcetyltransferaseActivity,
)

CHEBI_ACETYL_PHOSPHATE_CACHE = "CHEBI:22191"
CHEBI_CACHE_PHOSPHATE = "CHEBI:16838"


def test_l_amino_acid_n_acetyltransferase_accepts_acetyl_phosphate_lysine() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_ACETYL_PHOSPHATE_CACHE, name="acetyl phosphate"),
            Participant(
                name="L-lysine",
                smiles="[NH3+]CCCC[C@H]([NH3+])C(=O)[O-]",
            ),
        ],
        right_participants=[
            Participant(
                name="N(6)-acetyl-L-lysine",
                smiles="CC(=O)NCCCC[C@H]([NH3+])C(=O)[O-]",
            ),
            Participant(chebi_id=CHEBI_CACHE_PHOSPHATE, name="phosphate"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
        label="acetyl phosphate + L-lysine = N(6)-acetyl-L-lysine + phosphate + H(+)",
    )

    assert (
        LAminoAcidNAcetyltransferaseActivity().check_membership(reaction).is_member
        is True
    )


def test_l_amino_acid_n_acetyltransferase_accepts_ornithine_glutamate_transfer() -> (
    None
):
    reaction = Reaction(
        left_participants=[
            Participant(name="N(2)-acetyl-L-ornithine"),
            Participant(name="L-glutamate"),
        ],
        right_participants=[
            Participant(name="N-acetyl-L-glutamate"),
            Participant(name="L-ornithine"),
        ],
    )

    assert (
        LAminoAcidNAcetyltransferaseActivity().check_membership(reaction).is_member
        is True
    )


def test_l_amino_acid_n_acetyltransferase_rejects_o_acetyl_serine() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(
                name="L-serine",
                smiles="[NH3+][C@@H](CO)C(=O)[O-]",
            ),
            Participant(chebi_id=CHEBI_ACETYL_COA, name="acetyl-CoA"),
        ],
        right_participants=[
            Participant(
                name="O-acetyl-L-serine",
                smiles="CC(=O)OC[C@H]([NH3+])C(=O)[O-]",
            ),
            Participant(chebi_id=CHEBI_COA, name="CoA"),
        ],
    )

    assert (
        LAminoAcidNAcetyltransferaseActivity().check_membership(reaction).is_member
        is False
    )


def test_l_amino_acid_n_acetyltransferase_rejects_d_amino_acid_acetylation() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(
                name="D-tryptophan",
                smiles="[NH3+][C@H](CC1=CNC2=C1C=CC=C2)C(=O)[O-]",
            ),
            Participant(chebi_id=CHEBI_ACETYL_COA, name="acetyl-CoA"),
        ],
        right_participants=[
            Participant(
                name="N-acetyl-D-tryptophan",
                smiles="CC(=O)N[C@H](C/C1=C/NC2=C1C=CC=C2)C(=O)[O-]",
            ),
            Participant(chebi_id=CHEBI_COA, name="CoA"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
    )

    assert (
        LAminoAcidNAcetyltransferaseActivity().check_membership(reaction).is_member
        is False
    )
