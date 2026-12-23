"""Peptidase reaction classification using peptide-fragment context.

Peptidases are hydrolases that cleave peptide bonds in proteins and peptides.
EC 3.4.x.x classification.
"""

from autarch.datamodel import ClassificationResult, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.transport_utils import is_amino_acid_or_peptide


class Peptidase(Hydrolase):
    """peptidase

    Examples:
    - Trypsin: protein + H2O → cleaved protein (after Arg/Lys)
    - Pepsin: protein + H2O → peptide fragments (broad specificity)
    - Carboxypeptidase: protein + H2O → protein + C-terminal amino acid
    - Aminopeptidase: protein + H2O → N-terminal amino acid + protein
    - Endopeptidases: internal cleavage of proteins
    """

    GO_ID = "GO:0008233"  # peptidase activity
    EC_NUMBER_PREFIX = "3.4.-.-"  # Acting on peptide bonds

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a peptide-bond hydrolysis.

        Strategy:
        1. Must be a hydrolase (parent class)
        2. Must use water for hydrolysis
        3. Must involve a peptide-like substrate
        4. Must produce at least two amino-acid or peptide fragments
        """
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a hydrolase: {parent_result.explanation}",
            )

        # Must use water as reactant
        has_water = any(p.chebi_id == CHEBI_H2O for p in reaction.left_participants)

        if not has_water:
            return ClassificationResult(
                is_member=False,
                explanation="No water reactant - not peptide hydrolysis",
            )

        substantive_substrates = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id != CHEBI_H2O
        ]
        if not any(
            is_amino_acid_or_peptide(participant)
            for participant in substantive_substrates
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No peptide-like substrate detected",
            )

        if any(participant.is_glycoside() for participant in substantive_substrates):
            return ClassificationResult(
                is_member=False,
                explanation="Glycosylated amino-acid substrate - glycoside hydrolysis, not peptidase",
            )

        if _peptide_fragment_count(reaction) < 2:
            return ClassificationResult(
                is_member=False,
                explanation="Peptide hydrolysis should yield two amino-acid/peptide fragments",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Peptidase: peptide bond hydrolysis yielding peptide/amino-acid fragments",
        )


def _peptide_fragment_count(reaction: Reaction) -> int:
    """Count peptide-like product fragments, respecting participant stoichiometry."""
    return sum(
        max(participant.count, 1)
        for participant in reaction.right_participants
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        if is_amino_acid_or_peptide(participant)
    )
