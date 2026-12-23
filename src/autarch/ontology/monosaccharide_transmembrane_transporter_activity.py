"""monosaccharide transmembrane transporter activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass
from autarch.ontology.sugar_transmembrane_transporter_activity import (
    SugarTransmembraneTransporterActivity,
)


class MonosaccharideTransmembraneTransporterActivity(ReactionClass):
    """monosaccharide transmembrane transporter activity."""

    GO_ID = "GO:0015145"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        sugar_result = SugarTransmembraneTransporterActivity().check_membership(
            reaction
        )
        if not sugar_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"No monosaccharide transport signature: {sugar_result.explanation}",
            )

        return ClassificationResult(
            is_member=True,
            explanation=(
                "Monosaccharide transmembrane transporter activity: "
                f"{sugar_result.explanation}"
            ),
        )
