"""Protein lipoyl-lysine acyltransferase helper."""

from __future__ import annotations

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_ACETYL_COA, CHEBI_COA, CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_SUCCINYL_COA = "CHEBI:57292"
CHEBI_DIHYDROLIPOYL_LYSYL_PROTEIN = "CHEBI:83100"
ACYL_DIHYDROLIPOYL_LYSYL_PROTEINS = {
    "CHEBI:83111",  # N(6)-[(R)-S(8)-acetyldihydrolipoyl]-L-lysyl-[protein]
    "CHEBI:83120",  # N(6)-[(R)-S(8)-succinyldihydrolipoyl]-L-lysyl-[protein]
}
ACYL_COAS = {CHEBI_ACETYL_COA, CHEBI_SUCCINYL_COA}


class ProteinLipoylAcyltransferaseActivity(ReactionClass):
    """Protein lipoyl-lysine acyltransferase helper."""

    GO_ID: ClassVar[Optional[str]] = None
    EC_NUMBER_PREFIX = "2.3.1.-"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for acyl-CoA transfer onto a dihydrolipoyl-lysine protein residue."""
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            "Protein lipoyl acyltransferase activity: acyl-CoA acylates a dihydrolipoyl-lysine protein residue",
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            "Protein lipoyl acyltransferase activity: acyl-CoA acylates a dihydrolipoyl-lysine protein residue (reverse reaction orientation)",
        )
        if reverse.is_member:
            return reverse

        return forward

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
        explanation: str,
    ) -> ClassificationResult:
        left_ids = {participant.chebi_id for participant in left_participants}
        right_ids = {participant.chebi_id for participant in right_participants}
        if not ACYL_COAS & left_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires acetyl-CoA or succinyl-CoA donor",
            )
        if CHEBI_COA not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires CoA release",
            )
        if CHEBI_DIHYDROLIPOYL_LYSYL_PROTEIN not in left_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires a dihydrolipoyl-lysine protein acceptor",
            )

        right_reactive = [
            participant
            for participant in right_participants
            if participant.chebi_id not in {CHEBI_COA, CHEBI_H_PLUS}
        ]
        if not any(_is_acyl_dihydrolipoyl_protein(participant) for participant in right_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Requires an acyl-dihydrolipoyl-lysine protein product",
            )

        return ClassificationResult(is_member=True, explanation=explanation)


def _is_acyl_dihydrolipoyl_protein(participant: Participant) -> bool:
    if participant.chebi_id in ACYL_DIHYDROLIPOYL_LYSYL_PROTEINS:
        return True
    name = (participant.name or "").lower()
    return (
        "dihydrolipoyl" in name
        and "lysyl" in name
        and any(acyl in name for acyl in ("acetyl", "succinyl"))
    )
