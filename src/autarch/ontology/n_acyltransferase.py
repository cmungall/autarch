"""N-acyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.acyltransferase_context_utils import (
    has_n_acyltransferase_context,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.n_acetyltransferase import NAcetyltransferase


class NAcyltransferase(ExplicitGoAggregate):
    """N-acyltransferase activity."""

    GO_ID = "GO:0016410"
    CONCEPT_PHRASE = "N-acyltransferase activity"
    CHILD_CLASSES = (NAcetyltransferase,)

    EXACT_CHILD_CONTEXTS = (
        (
            frozenset({"CHEBI:57292", "CHEBI:57305"}),  # succinyl-CoA + glycine
            frozenset({"CHEBI:356416", "CHEBI:16526", "CHEBI:57287"}),
            "5-aminolevulinate synthase",
        ),
        (
            frozenset({"CHEBI:58399", "CHEBI:57390", "CHEBI:15377"}),
            frozenset({"CHEBI:51354", "CHEBI:58672", "CHEBI:57287"}),
            "isopenicillin-N N-acyltransferase",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        exact_child = self._exact_child_context(reaction)
        if exact_child:
            return ClassificationResult(
                is_member=True,
                explanation=f"N-acyltransferase activity: {exact_child} context",
            )

        if has_n_acyltransferase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="N-acyltransferase activity: N-acyl product transfer context",
            )

        return child_result

    @classmethod
    def _exact_child_context(cls, reaction: Reaction) -> str | None:
        left_ids = {
            participant.chebi_id
            for participant in reaction.left_participants
            if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id
            for participant in reaction.right_participants
            if participant.chebi_id
        }
        for required_left, required_right, label in cls.EXACT_CHILD_CONTEXTS:
            if required_left <= left_ids and required_right <= right_ids:
                return label
        return None
