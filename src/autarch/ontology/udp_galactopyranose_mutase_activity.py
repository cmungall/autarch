"""UDP-galactopyranose mutase activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_UDP_ALPHA_D_GALACTOSE = "CHEBI:66914"
CHEBI_UDP_ALPHA_D_GALACTOFURANOSE = "CHEBI:66915"


class UDPGalactopyranoseMutaseActivity(ReactionClass):
    """UDP-galactopyranose mutase activity."""

    GO_ID = "GO:0008767"
    EC_NUMBER_PREFIX = "5.4.99.9"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = _core_ids(reaction.left_participants)
        right_ids = _core_ids(reaction.right_participants)

        if (
            left_ids == [CHEBI_UDP_ALPHA_D_GALACTOSE]
            and right_ids == [CHEBI_UDP_ALPHA_D_GALACTOFURANOSE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="UDP-galactopyranose mutase: UDP-alpha-D-galactose rearranged to UDP-alpha-D-galactofuranose",
            )
        if (
            left_ids == [CHEBI_UDP_ALPHA_D_GALACTOFURANOSE]
            and right_ids == [CHEBI_UDP_ALPHA_D_GALACTOSE]
        ):
            return ClassificationResult(
                is_member=True,
                explanation="UDP-galactopyranose mutase: UDP-alpha-D-galactose rearranged to UDP-alpha-D-galactofuranose (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires the UDP-alpha-D-galactose to UDP-alpha-D-galactofuranose pair",
        )


def _core_ids(participants: list[Participant]) -> list[str]:
    """Return non-hydron ChEBI IDs."""
    return [
        participant.chebi_id
        for participant in participants
        if participant.chebi_id is not None and participant.chebi_id != CHEBI_H_PLUS
    ]
