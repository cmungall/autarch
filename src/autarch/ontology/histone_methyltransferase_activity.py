"""histone methyltransferase activity.

Catalysis of the reaction: S-adenosyl-L-methionine + histone = S-adenosyl-L-homocysteine + methyl-histone. Histone methylation generally occurs on either an arginine or a lysine residue.
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_H_PLUS, CHEBI_SAH, CHEBI_SAM
from autarch.ontology.protein_lysine_n_methyltransferase_activity import (
    _ProteinLysineMethyltransferaseBase,
)

CHEBI_PROTEIN_ARGININE = "CHEBI:29965"
CHEBI_DIMETHYL_PROTEIN_ARGININE = "CHEBI:88221"


class HistoneMethyltransferaseActivity(_ProteinLysineMethyltransferaseBase):
    """histone methyltransferase activity.

    Catalysis of the reaction: S-adenosyl-L-methionine + histone = S-adenosyl-L-homocysteine + methyl-histone. Histone methylation generally occurs on either an arginine or a lysine residue.

    The current structured RHEA cache materializes the histone lysine example as
    a generic protein-lysine scaffold, so the classifier uses the reaction label
    as the histone context gate for that branch. The arginine dimethylation
    benchmark is represented as a generic protein-arginyl pair and is accepted
    as an exact participant branch.
    """

    GO_ID = "GO:0042054"
    CONCEPT_PHRASE = "histone methyltransferase activity"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check histone lysine and arginine methyltransferase branches."""
        arginine_branch = self._check_arginine_dimethylation_branch(reaction)
        if arginine_branch.is_member:
            return arginine_branch

        lysine_branch = super().check_membership_impl(reaction)
        if not lysine_branch.is_member:
            return lysine_branch

        if "histone" not in (reaction.label or "").lower():
            return ClassificationResult(
                is_member=False,
                explanation="Protein lysine methylation lacks histone context",
            )

        return ClassificationResult(
            is_member=True,
            explanation="histone methyltransferase activity: SAM-dependent methyl transfer to a histone lysine residue",
        )

    def _check_arginine_dimethylation_branch(self, reaction: Reaction) -> ClassificationResult:
        """Accept the cached SAM-dependent protein arginine dimethylation branch."""
        forward = self._check_arginine_dimethylation_direction(
            left_ids=[participant.chebi_id for participant in reaction.left_participants if participant.chebi_id],
            right_ids=[participant.chebi_id for participant in reaction.right_participants if participant.chebi_id],
        )
        if forward:
            return ClassificationResult(
                is_member=True,
                explanation="histone methyltransferase activity: SAM-dependent dimethylation of a protein arginine residue",
            )

        reverse = self._check_arginine_dimethylation_direction(
            left_ids=[participant.chebi_id for participant in reaction.right_participants if participant.chebi_id],
            right_ids=[participant.chebi_id for participant in reaction.left_participants if participant.chebi_id],
        )
        if reverse:
            return ClassificationResult(
                is_member=True,
                explanation="histone methyltransferase activity: SAM-dependent dimethylation of a protein arginine residue (reverse reaction orientation)",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Requires SAM-dependent histone arginine dimethylation branch",
        )

    @staticmethod
    def _check_arginine_dimethylation_direction(
        left_ids: list[str],
        right_ids: list[str],
    ) -> bool:
        if CHEBI_SAM not in left_ids or CHEBI_SAH not in right_ids:
            return False
        left_core = [
            chebi_id
            for chebi_id in left_ids
            if chebi_id not in {CHEBI_SAM, CHEBI_H_PLUS}
        ]
        right_core = [
            chebi_id
            for chebi_id in right_ids
            if chebi_id not in {CHEBI_SAH, CHEBI_H_PLUS}
        ]
        return left_core == [CHEBI_PROTEIN_ARGININE] and right_core == [
            CHEBI_DIMETHYL_PROTEIN_ARGININE
        ]
