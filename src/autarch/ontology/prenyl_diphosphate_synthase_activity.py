"""prenyl diphosphate synthase activity.

Catalysis of the chain-elongation reaction between prenyl diphosphates,
releasing diphosphate and forming a longer prenyl diphosphate.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_DIPHOSPHATE, CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.lipid_utils import (
    carbon_count,
    nitrogen_count,
    phosphate_count,
    sulfur_count,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

ISOPENTENYL_DIPHOSPHATE_ID = "CHEBI:128769"


def _participants_text(participants: list[Participant]) -> str:
    """Return normalized participant names."""
    return " ".join(participant.name or "" for participant in participants).casefold()


def _is_isopentenyl_diphosphate(participant: Participant) -> bool:
    """Return True for the C5 IPP donor."""
    text = (participant.name or "").casefold()
    return participant.chebi_id == ISOPENTENYL_DIPHOSPHATE_ID or (
        "isopentenyl diphosphate" in text
    )


def _is_prenyl_diphosphate_like(participant: Participant) -> bool:
    """Return True for linear prenyl diphosphates, including long-chain products."""
    mol = participant.get_mol()
    if mol is None:
        return False
    carbons = carbon_count(participant)
    if carbons < 5 or carbons % 5 != 0:
        return False
    if phosphate_count(participant) < 2:
        return False
    return nitrogen_count(participant) == 0 and sulfur_count(participant) == 0


def _has_generic_polyprenyl_context(reaction: Reaction) -> bool:
    """Return True for generic polyprenyl chain elongation with variable n."""
    text = _participants_text(reaction.left_participants + reaction.right_participants)
    return (
        "isopentenyl diphosphate" in text
        and "farnesyl diphosphate" in text
        and "polyprenyl diphosphate" in text
        and "diphosphate" in text
    )


class PrenylDiphosphateSynthaseActivity(ReactionClass):
    """prenyl diphosphate synthase activity.

    Catalysis of the chain-elongation reaction between prenyl diphosphates,
    releasing diphosphate and forming a longer prenyl diphosphate.
    """

    GO_ID = "GO:0120531"
    EC_BROAD_XREFS = ["2.5.1.-"]
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    LEFT_SPECTATOR_IDS = {CHEBI_H2O, CHEBI_H_PLUS}
    RIGHT_SPECTATOR_IDS = {CHEBI_DIPHOSPHATE, CHEBI_H_PLUS}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if _has_generic_polyprenyl_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Prenyl diphosphate synthase activity: variable "
                    "isopentenyl extension of farnesyl diphosphate to a "
                    "polyprenyl diphosphate"
                ),
            )

        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if forward.is_member:
            return forward
        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )
        return forward

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        if any(participant.chebi_id == CHEBI_H2O for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Water-reactive chemistry is not prenyl diphosphate synthesis",
            )

        if not any(participant.chebi_id == CHEBI_DIPHOSPHATE for participant in right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires diphosphate release",
            )

        left_core = [
            participant
            for participant in left_participants
            if participant.chebi_id not in self.LEFT_SPECTATOR_IDS
        ]
        right_core = [
            participant
            for participant in right_participants
            if participant.chebi_id not in self.RIGHT_SPECTATOR_IDS
        ]

        left_prenyl = [
            participant for participant in left_core if _is_prenyl_diphosphate_like(participant)
        ]
        right_prenyl = [
            participant for participant in right_core if _is_prenyl_diphosphate_like(participant)
        ]
        if len(left_prenyl) < 2 or len(right_prenyl) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Expected prenyl diphosphate substrates and one longer prenyl diphosphate product",
            )
        if len(left_core) != len(left_prenyl) or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Unexpected non-prenyl participants in chain-elongation chemistry",
            )

        substrate_carbons = sorted(carbon_count(participant) for participant in left_prenyl)
        product_carbons = carbon_count(right_prenyl[0])
        if not any(_is_isopentenyl_diphosphate(participant) for participant in left_prenyl):
            return ClassificationResult(
                is_member=False,
                explanation="Prenyl diphosphate synthases require an isopentenyl diphosphate donor",
            )
        if product_carbons != sum(substrate_carbons):
            return ClassificationResult(
                is_member=False,
                explanation="Product carbon count does not match prenyl chain elongation",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Prenyl diphosphate synthase activity: C5 prenyl extension with diphosphate release",
        )
