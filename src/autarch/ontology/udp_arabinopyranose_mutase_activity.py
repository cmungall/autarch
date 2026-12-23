"""UDP-arabinopyranose mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_UDP_BETA_L_ARABINOFURANOSE = "CHEBI:61463"
CHEBI_UDP_BETA_L_ARABINOPYRANOSE = "CHEBI:61457"


class UDPArabinopyranoseMutaseActivity(ReactionClass):
    """UDP-arabinopyranose mutase activity."""

    GO_ID = "GO:0052691"
    EC_NUMBER_PREFIX = "5.4.99.30"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_UDP_BETA_L_ARABINOFURANOSE]
            and right_ids == [CHEBI_UDP_BETA_L_ARABINOPYRANOSE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="UDP-arabinopyranose mutase: UDP-beta-L-arabinofuranose rearranged to UDP-beta-L-arabinopyranose",
            )
        if (
            left_ids == [CHEBI_UDP_BETA_L_ARABINOPYRANOSE]
            and right_ids == [CHEBI_UDP_BETA_L_ARABINOFURANOSE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="UDP-arabinopyranose mutase: UDP-beta-L-arabinofuranose rearranged to UDP-beta-L-arabinopyranose (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the UDP-beta-L-arabinofuranose to UDP-beta-L-arabinopyranose pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
