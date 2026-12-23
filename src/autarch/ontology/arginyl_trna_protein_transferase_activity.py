"""arginyl-tRNA--protein transferase activity."""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE, ReactionClass

CHEBI_ARGINYL_TRNA = "CHEBI:78513"
CHEBI_RELEASED_TRNA = "CHEBI:78442"
SUBSTRATE_TO_PRODUCT = {
    "CHEBI:78597": "CHEBI:83562",
}


class ArginylTRNAProteinTransferaseActivity(ReactionClass):
    """arginyl-tRNA--protein transferase activity."""

    GO_ID = "GO:0004057"
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        left_ids = [participant.chebi_id for participant in reaction.left_participants if participant.chebi_id]
        right_ids = [participant.chebi_id for participant in reaction.right_participants if participant.chebi_id]
        if CHEBI_ARGINYL_TRNA not in left_ids or CHEBI_RELEASED_TRNA not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires arginyl-tRNA substrate and released tRNA product",
            )
        if CHEBI_H_PLUS not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires hydron release",
            )

        left_core = [
            chebi_id for chebi_id in left_ids if chebi_id != CHEBI_ARGINYL_TRNA
        ]
        right_core = [
            chebi_id
            for chebi_id in right_ids
            if chebi_id not in {CHEBI_RELEASED_TRNA, CHEBI_H_PLUS}
        ]
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Expected one protein acceptor and one arginylated protein product",
            )
        if SUBSTRATE_TO_PRODUCT.get(left_core[0]) != right_core[0]:
            return ClassificationResult(
                is_member=False,
                explanation="Protein branch does not match a supported arginyl transfer pair",
            )
        return ClassificationResult(
            is_member=True,
            explanation="arginyl-tRNA--protein transferase activity: transfer of arginine from arginyl-tRNA to an N-terminal protein residue",
        )
