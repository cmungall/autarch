"""protein kinase activity.

Catalysis of the phosphorylation of an amino acid residue in a protein, usually
according to the reaction: a protein + ATP = a phosphoprotein + ADP.
"""

from collections.abc import Iterable

from autarch.datamodel import ClassificationResult, Participant, PolymerType, Reaction
from autarch.molecules import CHEBI_ADP, CHEBI_ATP
from autarch.ontology.reaction import (
    IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE,
    ReactionClass,
)

PROTEIN_POLYMERS = {
    PolymerType.PROTEIN,
    PolymerType.PEPTIDE,
    PolymerType.POLYPEPTIDE,
}
GENERIC_PROTEIN_ID = "CHEBI:43176"
GENERIC_PHOSPHOPROTEIN_ID = "CHEBI:68546"
PROTEIN_RESIDUE_PHOSPHORYLATION_PAIRS = (
    ("CHEBI:29965", "CHEBI:83226"),  # L-arginyl-[protein]
    ("CHEBI:29979", "CHEBI:64837"),  # N(pros)-phospho-L-histidyl-[protein]
    ("CHEBI:29979", "CHEBI:83586"),  # N(tele)-phospho-L-histidyl-[protein]
    ("CHEBI:29999", "CHEBI:83421"),  # L-seryl-[protein]
    ("CHEBI:30013", "CHEBI:61977"),  # L-threonyl-[protein]
    ("CHEBI:46858", "CHEBI:61978"),  # L-tyrosyl-[protein]
)
PHOSPHOPROTEIN_PRODUCT_IDS = frozenset(
    {GENERIC_PHOSPHOPROTEIN_ID}
    | {right_id for _, right_id in PROTEIN_RESIDUE_PHOSPHORYLATION_PAIRS}
)


def has_protein_residue_phosphorylation_pair(
    left_ids: set[str],
    right_ids: set[str],
    pairs: Iterable[tuple[str, str]] = PROTEIN_RESIDUE_PHOSPHORYLATION_PAIRS,
) -> bool:
    """Return true when a supported protein-residue phosphate pair is present."""
    return any(left_id in left_ids and right_id in right_ids for left_id, right_id in pairs)


def has_generic_protein_phosphorylation_pair(
    left_ids: set[str], right_ids: set[str]
) -> bool:
    """Return true for generic protein to generic phosphoprotein phosphorylation."""
    return GENERIC_PROTEIN_ID in left_ids and GENERIC_PHOSPHOPROTEIN_ID in right_ids


def protein_branch_is_conserved(
    left_proteins: list[Participant], right_proteins: list[Participant]
) -> bool:
    """Return true when protein-like participants are conserved across the reaction."""
    return any(
        left.polymer_type == right.polymer_type and left.location == right.location
        for left in left_proteins
        for right in right_proteins
    )


class ProteinKinaseActivity(ReactionClass):
    """protein kinase activity.

    Catalysis of the phosphorylation of an amino acid residue in a protein,
    usually according to the reaction: a protein + ATP = a phosphoprotein +
    ADP.
    """

    GO_ID = "GO:0004672"
    EVALUATION_EVIDENCE = IDENTIFIER_AND_POLYMER_FRIENDLY_EVIDENCE

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        forward = self._check_direction(
            reaction.left_participants, reaction.right_participants
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants, reaction.left_participants
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )
        return forward

    def _check_direction(
        self,
        left_participants: list[Participant],
        right_participants: list[Participant],
    ) -> ClassificationResult:
        left_ids = {
            participant.chebi_id for participant in left_participants if participant.chebi_id
        }
        right_ids = {
            participant.chebi_id for participant in right_participants if participant.chebi_id
        }
        if CHEBI_ATP not in left_ids or CHEBI_ADP not in right_ids:
            return ClassificationResult(
                is_member=False,
                explanation="Requires ATP consumption with ADP production",
            )

        if has_protein_residue_phosphorylation_pair(left_ids, right_ids):
            return ClassificationResult(
                is_member=True,
                explanation="Protein kinase activity: ATP-dependent phosphorylation of a protein amino-acid residue",
            )

        if has_generic_protein_phosphorylation_pair(left_ids, right_ids):
            return ClassificationResult(
                is_member=True,
                explanation="Protein kinase activity: ATP-dependent phosphorylation of a generic protein substrate",
            )

        left_proteins = [
            participant
            for participant in left_participants
            if participant.polymer_type in PROTEIN_POLYMERS
        ]
        right_proteins = [
            participant
            for participant in right_participants
            if participant.polymer_type in PROTEIN_POLYMERS
        ]
        if not left_proteins or not right_proteins:
            return ClassificationResult(
                is_member=False,
                explanation="Requires protein or peptide participants on both sides of the reaction",
            )

        if not protein_branch_is_conserved(left_proteins, right_proteins):
            return ClassificationResult(
                is_member=False,
                explanation="Protein substrate and product do not form a conserved polymer branch",
            )

        if not (right_ids & PHOSPHOPROTEIN_PRODUCT_IDS):
            return ClassificationResult(
                is_member=False,
                explanation="Requires a supported phosphoprotein product, not merely a phosphorylated protein conjugate",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Protein kinase activity: ATP-dependent phosphorylation of a protein or peptide substrate",
        )
