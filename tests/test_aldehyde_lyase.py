"""Focused tests for aldehyde-lyase structural classification."""

from __future__ import annotations

from autarch.datamodel import Participant, Reaction
from autarch.ontology.aldehyde_lyase import AldehydeLyase


def _p(name: str, smiles: str, chebi_id: str | None = None) -> Participant:
    return Participant(name=name, smiles=smiles, chebi_id=chebi_id)


def test_accepts_threonine_aldolase_with_charged_rhea_forms() -> None:
    cls = AldehydeLyase()
    reaction = Reaction(
        left_participants=[
            _p(
                "L-threonine zwitterion",
                "C[C@@H](O)[C@H]([NH3+])C(=O)[O-]",
                "CHEBI:57926",
            )
        ],
        right_participants=[
            _p("acetaldehyde", "[H]C(C)=O", "CHEBI:15343"),
            _p("glycine zwitterion", "[NH3+]CC(=O)[O-]", "CHEBI:57305"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_accepts_phosphoketolase_aldehyde_split() -> None:
    cls = AldehydeLyase()
    reaction = Reaction(
        left_participants=[
            _p(
                "D-xylulose 5-phosphate",
                "O=C(CO)[C@@H](O)[C@H](O)COP(=O)([O-])[O-]",
            ),
            _p("phosphate", "O=P([O-])([O-])O"),
        ],
        right_participants=[
            _p("acetyl phosphate", "CC(=O)OP(=O)([O-])[O-]"),
            _p("D-glyceraldehyde 3-phosphate", "O=CC(O)COP(=O)([O-])[O-]"),
            _p("water", "[H]O[H]", "CHEBI:15377"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_accepts_trimethylamine_n_oxide_formaldehyde_lyase() -> None:
    cls = AldehydeLyase()
    reaction = Reaction(
        left_participants=[
            _p("trimethylamine N-oxide", "C[N+](C)(C)[O-]"),
            _p("H(+)", "[H+]", "CHEBI:15378"),
        ],
        right_participants=[
            _p("dimethylamine", "C[NH2+]C"),
            _p("formaldehyde", "[H]C([H])=O", "CHEBI:16842"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_rejects_dhap_dehydration_to_methylglyoxal() -> None:
    cls = AldehydeLyase()
    reaction = Reaction(
        left_participants=[
            _p("dihydroxyacetone phosphate", "O=C(CO)COP(=O)([O-])[O-]")
        ],
        right_participants=[
            _p("methylglyoxal", "[H]C(=O)C(C)=O"),
            _p("phosphate", "O=P([O-])([O-])O"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_s_hydroxymethyl_glutathione_formaldehyde_split() -> None:
    cls = AldehydeLyase()
    reaction = Reaction(
        left_participants=[
            _p(
                "S-(hydroxymethyl)glutathione",
                "[NH3+][C@@H](CCC(=O)N[C@@H](CSCO)C(=O)NCC(=O)[O-])C(=O)[O-]",
            )
        ],
        right_participants=[
            _p(
                "glutathione",
                "[NH3+][C@@H](CCC(=O)N[C@@H](CS)C(=O)NCC(=O)[O-])C(=O)[O-]",
            ),
            _p("formaldehyde", "[H]C([H])=O", "CHEBI:16842"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_choline_carbon_nitrogen_lyase() -> None:
    cls = AldehydeLyase()
    reaction = Reaction(
        left_participants=[_p("choline", "C[N+](C)(C)CCO", "CHEBI:15354")],
        right_participants=[
            _p("trimethylamine", "C[NH+](C)C"),
            _p("acetaldehyde", "[H]C(C)=O", "CHEBI:15343"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_rejects_unanchored_hydrolytic_acetaldehyde_release() -> None:
    cls = AldehydeLyase()
    reaction = Reaction(
        left_participants=[
            _p("hydroxypentane scaffold", "CC(O)CCC"),
            _p("water", "[H]O[H]", "CHEBI:15377"),
        ],
        right_participants=[
            _p("propane fragment", "CCC"),
            _p("acetaldehyde", "[H]C(C)=O", "CHEBI:15343"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False
