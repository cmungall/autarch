"""protein serine/threonine kinase activity.

Catalysis of the reactions: ATP + protein serine = ADP + protein serine
phosphate, and ATP + protein threonine = ADP + protein threonine phosphate.
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.protein_kinase_activity import (
    PROTEIN_RESIDUE_PHOSPHORYLATION_PAIRS,
    ProteinKinaseActivity,
    has_protein_residue_phosphorylation_pair,
)

SERINE_THREONINE_PHOSPHORYLATION_PAIRS = {
    ("CHEBI:29999", "CHEBI:83421"),  # L-seryl-[protein]
    ("CHEBI:30013", "CHEBI:61977"),  # L-threonyl-[protein]
}


class ProteinSerineThreonineKinaseActivity(ProteinKinaseActivity):
    """protein serine/threonine kinase activity.

    Catalysis of the reactions: ATP + protein serine = ADP + protein serine
    phosphate, and ATP + protein threonine = ADP + protein threonine
    phosphate.
    """

    GO_ID = "GO:0004674"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        parent = super().check_membership_impl(reaction)
        if not parent.is_member:
            return parent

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
        if has_protein_residue_phosphorylation_pair(
            left_ids, right_ids, SERINE_THREONINE_PHOSPHORYLATION_PAIRS
        ) or has_protein_residue_phosphorylation_pair(
            right_ids, left_ids, SERINE_THREONINE_PHOSPHORYLATION_PAIRS
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Protein serine/threonine kinase activity: ATP-dependent phosphorylation of a serine or threonine protein residue",
            )
        if has_protein_residue_phosphorylation_pair(
            left_ids, right_ids, PROTEIN_RESIDUE_PHOSPHORYLATION_PAIRS
        ) or has_protein_residue_phosphorylation_pair(
            right_ids, left_ids, PROTEIN_RESIDUE_PHOSPHORYLATION_PAIRS
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Protein kinase activity detected, but the phosphorylated residue is not serine or threonine",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Protein serine/threonine kinase activity: ATP-dependent phosphorylation of a protein substrate in the serine/threonine kinase branch",
        )
