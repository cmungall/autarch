from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_ACETYL_COA,
    CHEBI_CO2,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.aldehyde_dehydrogenase_nad_or_nadp import (
    AldehydeDehydrogenaseNADOrNADP,
)


def _p(
    name: str, smiles: str | None = None, chebi_id: str | None = None
) -> Participant:
    return Participant(name=name, smiles=smiles, chebi_id=chebi_id)


def test_aldehyde_dehydrogenase_accepts_aldehyde_to_carboxylate() -> None:
    reaction = Reaction(
        left_participants=[
            _p("acetaldehyde", "CC=O"),
            _p("NAD(+)", chebi_id=CHEBI_NAD_PLUS),
            _p("H2O", chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            _p("acetate", "CC(=O)[O-]"),
            _p("NADH", chebi_id=CHEBI_NADH),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert AldehydeDehydrogenaseNADOrNADP().check_membership(reaction).is_member is True


def test_aldehyde_dehydrogenase_accepts_acylating_aldehyde_dehydrogenase() -> None:
    reaction = Reaction(
        left_participants=[
            _p("acetaldehyde", "CC=O"),
            _p("CoA", chebi_id=CHEBI_COA),
            _p("NAD(+)", chebi_id=CHEBI_NAD_PLUS),
        ],
        right_participants=[
            _p("acetyl-CoA", "CC(=O)SCC", chebi_id=CHEBI_ACETYL_COA),
            _p("NADH", chebi_id=CHEBI_NADH),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert AldehydeDehydrogenaseNADOrNADP().check_membership(reaction).is_member is True


def test_aldehyde_dehydrogenase_rejects_decarboxylating_thioester_product() -> None:
    reaction = Reaction(
        left_participants=[
            _p("3-oxopropanoate", "[H]C(=O)CC(=O)[O-]"),
            _p("CoA", chebi_id=CHEBI_COA),
            _p("NAD(+)", chebi_id=CHEBI_NAD_PLUS),
        ],
        right_participants=[
            _p("acetyl-CoA", "CC(=O)SCC", chebi_id=CHEBI_ACETYL_COA),
            _p("CO2", chebi_id=CHEBI_CO2),
            _p("NADH", chebi_id=CHEBI_NADH),
        ],
    )

    assert (
        AldehydeDehydrogenaseNADOrNADP().check_membership(reaction).is_member is False
    )


def test_aldehyde_dehydrogenase_rejects_formate_dehydrogenase() -> None:
    reaction = Reaction(
        left_participants=[
            _p("formate", "O=CO"),
            _p("NADP(+)", chebi_id=CHEBI_NADP_PLUS),
        ],
        right_participants=[
            _p("CO2", chebi_id=CHEBI_CO2),
            _p("NADPH", chebi_id=CHEBI_NADPH),
        ],
    )

    assert (
        AldehydeDehydrogenaseNADOrNADP().check_membership(reaction).is_member is False
    )


def test_aldehyde_dehydrogenase_rejects_oxo_acid_dehydrogenase() -> None:
    reaction = Reaction(
        left_participants=[
            _p("pyruvate", "CC(=O)C(=O)[O-]"),
            _p("CoA", chebi_id=CHEBI_COA),
            _p("NAD(+)", chebi_id=CHEBI_NAD_PLUS),
        ],
        right_participants=[
            _p("acetyl-CoA", "CC(=O)SCC", chebi_id=CHEBI_ACETYL_COA),
            _p("CO2", chebi_id=CHEBI_CO2),
            _p("NADH", chebi_id=CHEBI_NADH),
        ],
    )

    assert (
        AldehydeDehydrogenaseNADOrNADP().check_membership(reaction).is_member is False
    )


def test_aldehyde_dehydrogenase_accepts_carbon_conserved_acyl_phosphate() -> None:
    reaction = Reaction(
        left_participants=[
            _p("D-glyceraldehyde 3-phosphate", "O=CC(O)COP(=O)([O-])[O-]"),
            _p("phosphate", chebi_id=CHEBI_PHOSPHATE),
            _p("NAD(+)", chebi_id=CHEBI_NAD_PLUS),
        ],
        right_participants=[
            _p(
                "(2R)-3-phospho-glyceroyl phosphate",
                "O=P([O-])([O-])OC(=O)C(O)COP(=O)([O-])[O-]",
            ),
            _p("NADH", chebi_id=CHEBI_NADH),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert AldehydeDehydrogenaseNADOrNADP().check_membership(reaction).is_member is True


def test_aldehyde_dehydrogenase_rejects_unpaired_carboxylate_product() -> None:
    reaction = Reaction(
        left_participants=[
            _p("acetaldehyde", "CC=O"),
            _p("NAD(+)", chebi_id=CHEBI_NAD_PLUS),
            _p("H2O", chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            _p("propionate", "CCC(=O)[O-]"),
            _p("NADH", chebi_id=CHEBI_NADH),
            _p("H(+)", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert (
        AldehydeDehydrogenaseNADOrNADP().check_membership(reaction).is_member is False
    )
