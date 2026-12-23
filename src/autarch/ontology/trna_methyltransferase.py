"""tRNA methyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.biochemical_context_utils import is_trna_like
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.rna_methyltransferase import has_rna_methyltransferase_context
from autarch.ontology.trna_cytidine_5_methyltransferase import TRNACytidine5Methyltransferase


class TRNAMethyltransferase(ExplicitGoAggregate):
    """tRNA methyltransferase activity."""

    GO_ID = "GO:0008175"
    CONCEPT_PHRASE = "tRNA methyltransferase activity"
    CHILD_CLASSES = (TRNACytidine5Methyltransferase,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Classify exact children or generic tRNA methylation context."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result
        if has_rna_methyltransferase_context(reaction, is_trna_like):
            return ClassificationResult(
                is_member=True,
                explanation="tRNA methyltransferase: tRNA methylation context",
            )
        return child_result
