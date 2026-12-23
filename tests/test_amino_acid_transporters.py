"""Focused tests for amino-acid transporter substrate boundaries."""

from __future__ import annotations

from pathlib import Path

from autarch.datamodel import Participant, Reaction
from autarch.datamodel import RheaTerm
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
)
from autarch.ontology.amino_acid_transmembrane_transporter_activity import (
    AminoAcidTransmembraneTransporterActivity,
)
from autarch.ontology.neutral_l_amino_acid_transmembrane_transporter_activity import (
    NeutralLAminoAcidTransmembraneTransporterActivity,
)

CHEBI_ALANINE = "CHEBI:57972"
CHEBI_D_METHIONINE = "CHEBI:58068"
CHEBI_ECTOINE = "CHEBI:58515"
CHEBI_GABA = "CHEBI:59888"
CHEBI_SODIUM = "CHEBI:29101"

ALANINE_SMILES = "C[C@H]([NH3+])C(=O)[O-]"
D_METHIONINE_SMILES = "CSCC[C@@H]([NH3+])C(=O)[O-]"
ECTOINE_SMILES = "CC1=[NH+][C@H](C(=O)[O-])CCN1"
GABA_SMILES = "[NH3+]CCCC(=O)[O-]"


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master identifier."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        term = RheaTerm.model_validate_json(line)
        if term.rhea_id == rhea_id:
            assert term.reaction is not None
            return term.reaction
    raise AssertionError(f"RHEA reaction not found: {rhea_id}")


def _p(
    name: str,
    smiles: str | None = None,
    chebi_id: str | None = None,
    location: str | None = None,
) -> Participant:
    return Participant(
        name=name,
        smiles=smiles,
        chebi_id=chebi_id,
        location=location,
    )


def test_amino_acid_transporter_accepts_sodium_coupled_l_alanine() -> None:
    cls = AminoAcidTransmembraneTransporterActivity()
    reaction = Reaction(
        left_participants=[
            _p("L-alanine zwitterion", ALANINE_SMILES, CHEBI_ALANINE, "in"),
            _p("sodium(1+)", "[Na+]", CHEBI_SODIUM, "in"),
        ],
        right_participants=[
            _p("L-alanine zwitterion", ALANINE_SMILES, CHEBI_ALANINE, "out"),
            _p("sodium(1+)", "[Na+]", CHEBI_SODIUM, "out"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_amino_acid_transporter_accepts_gaba_proton_symport() -> None:
    cls = AminoAcidTransmembraneTransporterActivity()
    reaction = Reaction(
        left_participants=[
            _p("gamma-aminobutyric acid zwitterion", GABA_SMILES, CHEBI_GABA, "in"),
            _p("hydron", "[H+]", CHEBI_H_PLUS, "in"),
        ],
        right_participants=[
            _p("gamma-aminobutyric acid zwitterion", GABA_SMILES, CHEBI_GABA, "out"),
            _p("hydron", "[H+]", CHEBI_H_PLUS, "out"),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is True


def test_amino_acid_transporter_rejects_ectoine_atp_import() -> None:
    cls = AminoAcidTransmembraneTransporterActivity()
    reaction = Reaction(
        left_participants=[
            _p("ectoine zwitterion", ECTOINE_SMILES, CHEBI_ECTOINE, "out"),
            _p("ATP", chebi_id=CHEBI_ATP),
            _p("water", chebi_id=CHEBI_H2O),
        ],
        right_participants=[
            _p("ectoine zwitterion", ECTOINE_SMILES, CHEBI_ECTOINE, "in"),
            _p("ADP", chebi_id=CHEBI_ADP),
            _p("phosphate", chebi_id=CHEBI_PHOSPHATE),
            _p("hydron", chebi_id=CHEBI_H_PLUS),
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_neutral_l_amino_acid_transporter_rejects_d_methionine() -> None:
    cls = NeutralLAminoAcidTransmembraneTransporterActivity()
    reaction = Reaction(
        left_participants=[
            _p(
                "D-methionine zwitterion",
                D_METHIONINE_SMILES,
                CHEBI_D_METHIONINE,
                "out",
            )
        ],
        right_participants=[
            _p("D-methionine zwitterion", D_METHIONINE_SMILES, CHEBI_D_METHIONINE, "in")
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_neutral_l_amino_acid_transporter_rejects_ectoine() -> None:
    cls = NeutralLAminoAcidTransmembraneTransporterActivity()
    reaction = Reaction(
        left_participants=[
            _p("ectoine zwitterion", ECTOINE_SMILES, CHEBI_ECTOINE, "out")
        ],
        right_participants=[
            _p("ectoine zwitterion", ECTOINE_SMILES, CHEBI_ECTOINE, "in")
        ],
    )

    assert cls.check_membership_impl(reaction).is_member is False


def test_neutral_l_amino_acid_transporter_accepts_alanine_aspartate_exchange() -> None:
    cls = NeutralLAminoAcidTransmembraneTransporterActivity()
    reaction = _load_rhea_reaction("RHEA:33139")

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "neutral l-amino acid" in result.explanation.lower()


def test_neutral_l_amino_acid_transporter_rejects_proline_symport() -> None:
    cls = NeutralLAminoAcidTransmembraneTransporterActivity()
    reaction = _load_rhea_reaction("RHEA:28967")

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
