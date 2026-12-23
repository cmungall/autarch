"""histone modifying activity.

A catalytic activity that acts on a histone protein. Reversible histone modifications contribute to regulation of gene expression.
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import (
    CHEBI_ACETYL_COA,
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_H_PLUS,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.histone_methyltransferase_activity import (
    HistoneMethyltransferaseActivity,
)
from autarch.ontology.protein_lysine_n_methyltransferase_activity import (
    CHEBI_PROTEIN_LYSINE,
)

CHEBI_PROTEIN_TYROSINE = "CHEBI:46858"
CHEBI_PHOSPHO_PROTEIN_TYROSINE = "CHEBI:61978"
CHEBI_GLUTARYL_COA = "CHEBI:57378"
CHEBI_GLUTARYL_PROTEIN_LYSINE = "CHEBI:87828"
CHEBI_ACETYL_PROTEIN_LYSINE = "CHEBI:61930"


class HistoneModifyingActivity(ExplicitGoAggregate):
    """histone modifying activity.

    A catalytic activity that acts on a histone protein. Reversible histone modifications contribute to regulation of gene expression.
    """

    GO_ID = "GO:0140993"
    CONCEPT_PHRASE = "histone modifying activity"
    CHILD_CLASSES = (HistoneMethyltransferaseActivity,)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check explicit children, then narrow cached non-methylation branches."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        exact_branch = self._check_exact_non_methylation_branch(reaction)
        if exact_branch.is_member:
            return exact_branch

        return child_result

    def _check_exact_non_methylation_branch(self, reaction: Reaction) -> ClassificationResult:
        """Recognize cached histone phosphorylation and acylation branches."""
        left_ids = [participant.chebi_id for participant in reaction.left_participants if participant.chebi_id]
        right_ids = [participant.chebi_id for participant in reaction.right_participants if participant.chebi_id]

        if self._matches_direction(
            left_ids,
            right_ids,
            left_required={CHEBI_PROTEIN_TYROSINE, CHEBI_ATP},
            right_required={CHEBI_PHOSPHO_PROTEIN_TYROSINE, CHEBI_ADP, CHEBI_H_PLUS},
        ):
            return ClassificationResult(
                is_member=True,
                explanation="histone modifying activity: ATP-dependent phosphorylation of a protein tyrosine residue",
            )

        if self._matches_direction(
            left_ids,
            right_ids,
            left_required={CHEBI_GLUTARYL_COA, CHEBI_PROTEIN_LYSINE},
            right_required={CHEBI_GLUTARYL_PROTEIN_LYSINE, CHEBI_COA, CHEBI_H_PLUS},
        ):
            return ClassificationResult(
                is_member=True,
                explanation="histone modifying activity: CoA-dependent glutarylation of a protein lysine residue",
            )

        if self._matches_direction(
            left_ids,
            right_ids,
            left_required={CHEBI_ACETYL_COA, CHEBI_PROTEIN_LYSINE},
            right_required={CHEBI_ACETYL_PROTEIN_LYSINE, CHEBI_COA, CHEBI_H_PLUS},
        ) and "histone" in (reaction.label or "").lower():
            return ClassificationResult(
                is_member=True,
                explanation="histone modifying activity: CoA-dependent acetylation of a histone lysine residue",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No exact histone non-methylation branch matched",
        )

    @staticmethod
    def _matches_direction(
        left_ids: list[str],
        right_ids: list[str],
        left_required: set[str],
        right_required: set[str],
    ) -> bool:
        return set(left_ids) == left_required and set(right_ids) == right_required
