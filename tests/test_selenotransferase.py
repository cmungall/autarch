from autarch.datamodel import Participant, PolymerType, Reaction
from autarch.molecules import (
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.selenotransferase import (
    CHEBI_SELENOPHOSPHATE,
    Selenotransferase,
)


def test_selenotransferase_accepts_selenophosphate_trna_transfer() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_SELENOPHOSPHATE, name="selenophosphate"),
            Participant(name="L-seryl-tRNA(Sec)", polymer_type=PolymerType.TRNA),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
        right_participants=[
            Participant(
                name="L-selenocysteinyl-tRNA(Sec)",
                polymer_type=PolymerType.TRNA,
                smiles="C[SeH]",
            ),
            Participant(chebi_id=CHEBI_PHOSPHATE, name="phosphate"),
        ],
    )

    assert Selenotransferase().check_membership(reaction).is_member is True


def test_selenotransferase_accepts_structureless_selenouridine_transfer() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_SELENOPHOSPHATE, name="selenophosphate"),
            Participant(name="5-methylaminomethyl-2-thiouridine(34) in tRNA"),
        ],
        right_participants=[
            Participant(
                name="5-methylaminomethyl-2-selenouridine(34) in tRNA",
            ),
            Participant(chebi_id=CHEBI_PHOSPHATE, name="phosphate"),
        ],
    )

    assert Selenotransferase().check_membership(reaction).is_member is True


def test_selenotransferase_rejects_selenophosphate_synthesis() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="hydrogenselenide"),
            Participant(chebi_id=CHEBI_ATP, name="ATP"),
            Participant(chebi_id=CHEBI_H2O, name="H2O"),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_SELENOPHOSPHATE, name="selenophosphate"),
            Participant(chebi_id=CHEBI_AMP, name="AMP"),
            Participant(chebi_id=CHEBI_PHOSPHATE, name="phosphate"),
        ],
    )

    assert Selenotransferase().check_membership(reaction).is_member is False


def test_selenotransferase_rejects_selenium_methyl_transfer() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(name="S-methyl-L-methionine"),
            Participant(name="L-selenocysteine", smiles="N[C@@H](C[SeH])C(O)=O"),
        ],
        right_participants=[
            Participant(
                name="Se-methyl-L-selenocysteine", smiles="C[Se]C[C@H](N)C(O)=O"
            ),
            Participant(name="L-methionine"),
            Participant(chebi_id=CHEBI_H_PLUS, name="H(+)"),
        ],
    )

    assert Selenotransferase().check_membership(reaction).is_member is False


def test_selenotransferase_rejects_selenophosphate_hydrolysis() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_SELENOPHOSPHATE, name="selenophosphate"),
            Participant(chebi_id=CHEBI_H2O, name="H2O"),
        ],
        right_participants=[
            Participant(name="hydrogenselenide"),
            Participant(chebi_id=CHEBI_PHOSPHATE, name="phosphate"),
        ],
    )

    assert Selenotransferase().check_membership(reaction).is_member is False
