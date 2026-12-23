"""[protein-PII] uridylyltransferase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_DIPHOSPHATE, CHEBI_UTP
from autarch.ontology.biochemical_context_utils import is_protein_like
from autarch.ontology.reaction import IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_URIDYLYL_TYROSYL_PROTEIN = "CHEBI:90602"


class ProteinUridylyltransferaseActivity(ReactionClass):
    """[protein-PII] uridylyltransferase activity."""

    GO_ID = "GO:0008773"
    EC_NUMBER_PREFIX = "2.7.7.59"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for UTP-dependent uridylylation of a protein tyrosine residue."""
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            "[protein-PII] uridylyltransferase activity: UTP uridylylates a protein tyrosine residue",
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            "[protein-PII] uridylyltransferase activity: UTP uridylylates a protein tyrosine residue (reverse reaction orientation)",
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
        if CHEBI_UTP not in left_ids:
            return ClassificationResult(is_member=False, explanation="Requires UTP donor")
        if CHEBI_DIPHOSPHATE not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires diphosphate release",
            )
        if not any(is_protein_like(participant) for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a protein acceptor",
            )
        if not any(_is_uridylyl_tyrosyl_protein(participant) for participant in right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a uridylyl-tyrosyl protein product",
            )

        return ClassificationResult(is_member=True, explanation=explanation)


def _is_uridylyl_tyrosyl_protein(participant: Participant) -> bool:
    if participant.chebi_id == CHEBI_URIDYLYL_TYROSYL_PROTEIN:
        return True
    name = (participant.name or "").lower()
    return is_protein_like(participant) and "uridylyl" in name and "tyros" in name
