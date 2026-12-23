"""ADP-ribosylarginine hydrolase activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O
from autarch.ontology.hydrolase_hydrolyzing_n_glycosyl_compounds import (
    ARGININE_PRODUCTS,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_ADP_RIBOSE = "CHEBI:57967"
ADP_RIBOSYLARGININE_SUBSTRATES = {
    "CHEBI:142554",
    "CHEBI:60267",
}


class ADPRibosylarginineHydrolaseActivity(ReactionClass):
    """ADP-ribosylarginine hydrolase activity."""

    GO_ID = "GO:0003875"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants, reaction.right_participants
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants, reaction.left_participants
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
        left_ids = {
            participant.chebi_id for participant in left_participants if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id for participant in right_participants if participant.chebi_id
        }
        if CHEBI_H2O not in left_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires water as the hydrolytic substrate",
            )
        if not (left_ids & ADP_RIBOSYLARGININE_SUBSTRATES):
            return ClassificationResult(
                is_member=False,
                explanation="Requires an ADP-ribosylated arginine substrate",
            )
        if CHEBI_ADP_RIBOSE not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires ADP-ribose release",
            )
        if not (right_ids & ARGININE_PRODUCTS):
            return ClassificationResult(
                is_member=False,
                explanation="Requires restored arginine or arginyl-protein product",
            )
        return ClassificationResult(
            is_member=True,
            explanation="ADP-ribosylarginine hydrolase activity: hydrolysis of an ADP-ribosyl-arginine N-glycosyl bond",
        )
