"""O-acyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.acyltransferase_context_utils import (
    has_o_acyltransferase_context,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.o_acetyltransferase import OAcetyltransferase


class OAcyltransferase(ExplicitGoAggregate):
    """O-acyltransferase activity."""

    GO_ID = "GO:0008374"
    CONCEPT_PHRASE = "O-acyltransferase activity"
    CHILD_CLASSES = (OAcetyltransferase,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if has_o_acyltransferase_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="O-acyltransferase activity: ester-forming acyl transfer context",
            )

        return child_result
