"""N-acetyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.acetyltransferase import (
    N_ACETYLTRANSFERASE_CHILD_CLASSES,
    has_n_acetyltransferase_context,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE


class NAcetyltransferase(ExplicitGoAggregate):
    """N-acetyltransferase activity."""

    GO_ID = "GO:0008080"
    CONCEPT_PHRASE = "N-acetyltransferase activity"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    CHILD_CLASSES = N_ACETYLTRANSFERASE_CHILD_CLASSES

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return super().supports_evaluation(reaction) or all(
            participant.chebi_id is not None
            or participant.name is not None
            or participant.polymer_index is not None
            for participant in reaction.all_participants()
        )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if has_n_acetyltransferase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="N-acetyltransferase activity: N-acetyl product context",
            )

        return child_result
