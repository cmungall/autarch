"""Tests for shared reversible NAD(P)-linked redox helpers."""

from autarch.datamodel import Participant, Reaction
from autarch.molecules import (
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
)
from autarch.ontology.rna_dihydrouridine_synthase import RNADihydrouridineSynthase
from autarch.ontology.trna_dihydrouridine_1617_synthase_nad_p import (
    CHEBI_TRNA_DIHYDROURIDINE,
    CHEBI_TRNA_URIDINE,
    TRNADihydrouridine1617SynthaseNADP,
)
from autarch.ontology.trna_dihydrouridine_synthase import TRNADihydrouridineSynthase


def test_reversible_redox_accepts_reduced_nadph_orientation() -> None:
    cls = TRNADihydrouridine1617SynthaseNADP()
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_TRNA_URIDINE),
            Participant(chebi_id=CHEBI_NADPH),
            Participant(chebi_id=CHEBI_H_PLUS),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_TRNA_DIHYDROURIDINE),
            Participant(chebi_id=CHEBI_NADP_PLUS),
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


def test_reversible_redox_accepts_reduced_nadh_orientation() -> None:
    cls = TRNADihydrouridine1617SynthaseNADP()
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_TRNA_URIDINE),
            Participant(chebi_id=CHEBI_NADH),
            Participant(chebi_id=CHEBI_H_PLUS),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_TRNA_DIHYDROURIDINE),
            Participant(chebi_id=CHEBI_NAD_PLUS),
        ],
    )

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


def test_dihydrouridine_aggregates_accept_reduced_cofactor_orientation() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_TRNA_URIDINE),
            Participant(chebi_id=CHEBI_NADPH),
            Participant(chebi_id=CHEBI_H_PLUS),
        ],
        right_participants=[
            Participant(chebi_id=CHEBI_TRNA_DIHYDROURIDINE),
            Participant(chebi_id=CHEBI_NADP_PLUS),
        ],
    )

    assert RNADihydrouridineSynthase().check_membership_impl(reaction).is_member is True
    assert (
        TRNADihydrouridineSynthase().check_membership_impl(reaction).is_member is True
    )
