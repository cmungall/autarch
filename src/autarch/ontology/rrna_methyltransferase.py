"""rRNA methyltransferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.biochemical_context_utils import is_rrna_like
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.rna_methyltransferase import has_rna_methyltransferase_context
from autarch.ontology.rrna_small_subunit_pseudouridine_methyltransferase_nep1 import RRNASmallSubunitPseudouridineMethyltransferaseNep1


class RRNAMethyltransferase(ExplicitGoAggregate):
    """rRNA methyltransferase activity."""

    GO_ID = "GO:0008649"
    CONCEPT_PHRASE = "rRNA methyltransferase activity"
    CHILD_CLASSES = (RRNASmallSubunitPseudouridineMethyltransferaseNep1,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Classify exact children or generic rRNA methylation context."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result
        if has_rna_methyltransferase_context(reaction, is_rrna_like):
            return ClassificationResult(
                is_member=True,
                explanation="rRNA methyltransferase: rRNA methylation context",
            )
        return child_result
