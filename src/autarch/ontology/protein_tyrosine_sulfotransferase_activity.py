"""protein-tyrosine sulfotransferase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.biochemical_context_utils import is_protein_like
from autarch.ontology.reaction import IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_PAPS = "CHEBI:58339"
CHEBI_PAP = "CHEBI:58343"
CHEBI_SULFO_TYROSYL_PROTEIN = "CHEBI:65286"


class ProteinTyrosineSulfotransferaseActivity(ReactionClass):
    """protein-tyrosine sulfotransferase activity."""

    GO_ID = "GO:0008476"
    EC_NUMBER_PREFIX = "2.8.2.20"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for PAPS-dependent protein tyrosine sulfation."""
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            "Protein-tyrosine sulfotransferase activity: PAPS sulfates a protein tyrosine residue",
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            "Protein-tyrosine sulfotransferase activity: PAPS sulfates a protein tyrosine residue (reverse reaction orientation)",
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
        if CHEBI_PAPS not in left_ids:
            return ClassificationResult(is_member=False, explanation="Requires PAPS donor")
        if CHEBI_PAP not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires adenosine 3',5'-bisphosphate release",
            )
        if not any(is_protein_like(participant) for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a protein tyrosine acceptor",
            )
        right_reactive = [
            participant
            for participant in right_participants
            if participant.chebi_id not in {CHEBI_PAP, CHEBI_H_PLUS}
        ]
        if not any(_is_sulfo_tyrosyl_protein(participant) for participant in right_reactive):
            return ClassificationResult(
                is_member=False,
                explanation="Requires an O-sulfo-tyrosyl protein product",
            )

        return ClassificationResult(is_member=True, explanation=explanation)


def _is_sulfo_tyrosyl_protein(participant: Participant) -> bool:
    if participant.chebi_id == CHEBI_SULFO_TYROSYL_PROTEIN:
        return True
    name = (participant.name or "").lower()
    return (
        is_protein_like(participant)
        and ("sulfo" in name or "sulfotyros" in name)
        and "tyros" in name
    )
