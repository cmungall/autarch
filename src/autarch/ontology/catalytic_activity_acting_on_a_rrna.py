"""catalytic activity, acting on a rRNA."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.biochemical_context_utils import is_rrna_like
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.rrna_methyltransferase import RRNAMethyltransferase


class CatalyticActivityActingOnARRNA(ExplicitGoAggregate):
    """catalytic activity, acting on a rRNA."""

    GO_ID = "GO:0140102"
    CONCEPT_PHRASE = "catalytic activity, acting on a rRNA"
    CHILD_CLASSES = (RRNAMethyltransferase,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Classify explicit child matches or direct rRNA participant context."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result
        if any(is_rrna_like(participant) for participant in reaction.all_participants()):
            return ClassificationResult(
                is_member=True,
                explanation="Catalytic activity acting on a rRNA: rRNA participant context",
            )
        return child_result
