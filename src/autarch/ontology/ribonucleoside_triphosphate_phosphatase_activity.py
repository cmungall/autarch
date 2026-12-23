"""ribonucleoside triphosphate phosphatase activity.

Catalysis of the hydrolysis of a ribonucleoside triphosphate to the
corresponding diphosphate and phosphate.
"""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS, CHEBI_PHOSPHATE
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

PHOSPHATE_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838", "CHEBI:18367"}
LEFT_SPECTATOR_IDS = {CHEBI_H2O, CHEBI_H_PLUS}
RIGHT_SPECTATOR_IDS = PHOSPHATE_IDS | {CHEBI_H_PLUS}
TRIPHOSPHATE_TO_DIPHOSPHATE = {
    "CHEBI:30616": "CHEBI:456216",  # ATP -> ADP
    "CHEBI:37565": "CHEBI:58189",  # GTP -> GDP
    "CHEBI:61557": "CHEBI:57930",  # CTP -> CDP
    "CHEBI:61402": "CHEBI:58280",  # UTP -> UDP
    "CHEBI:37563": "CHEBI:58069",  # ITP -> IDP
}


def _chemical_core(
    participants: list[Participant],
    spectator_ids: set[str],
) -> list[Participant]:
    """Return chemically substantive participants, ignoring text-only labels."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in spectator_ids
        and (participant.chebi_id or participant.smiles)
    ]


class RibonucleosideTriphosphatePhosphataseActivity(ReactionClass):
    """ribonucleoside triphosphate phosphatase activity.

    Catalysis of the hydrolysis of a ribonucleoside triphosphate to the
    corresponding diphosphate and phosphate.
    """

    GO_ID = "GO:0017111"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not a soluble NTP phosphatase",
            )

        forward = self._check_direction(reaction.left_participants, reaction.right_participants)
        if forward.is_member:
            return forward

        reverse = self._check_direction(reaction.right_participants, reaction.left_participants)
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
        if not any(participant.chebi_id == CHEBI_H2O for participant in left_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires water as a hydrolytic substrate",
            )
        if not any(participant.chebi_id in PHOSPHATE_IDS for participant in right_participants):
            return ClassificationResult(
                is_member=False,
                explanation="Requires phosphate release",
            )

        left_core = _chemical_core(left_participants, LEFT_SPECTATOR_IDS)
        right_core = _chemical_core(right_participants, RIGHT_SPECTATOR_IDS)

        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Requires direct NTP hydrolysis without additional substrates or products",
            )

        for triphosphate, diphosphate in TRIPHOSPHATE_TO_DIPHOSPHATE.items():
            if left_core[0].chebi_id == triphosphate and right_core[0].chebi_id == diphosphate:
                return ClassificationResult(
                    is_member=True,
                    explanation="Ribonucleoside triphosphate phosphatase activity: hydrolytic conversion of an NTP to the matching NDP",
                )

        return ClassificationResult(
            is_member=False,
            explanation="No supported ribonucleoside triphosphate to diphosphate conversion detected",
        )
