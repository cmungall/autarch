"""Ribonuclease reaction classification using pattern DSL.

Ribonucleases are ultra-specific nucleases that cleave RNA chains, either
endonucleolytically (internally) or exonucleolytically (from ends). These
enzymes are essential for RNA processing and degradation.

Key biochemical signature: RNA + H2O → RNA fragments + H+

This tests our ability to classify RNA-specific hydrolases and distinguish
them from DNases and general phosphodiesterases.
"""

from autarch.datamodel import ClassificationResult, Participant, PolymerType, Reaction
from autarch.ontology.reaction import ReactionClass
from autarch.pattern_dsl import var, optional
from autarch.molecules import (
    CHEBI_H2O,
    h_plus,
    p,
    phosphate,
    water,
)

RNA_POLYMER_TYPES = {
    PolymerType.RNA,
    PolymerType.TRNA,
    PolymerType.RRNA,
    PolymerType.MRNA,
}
RNA_CHAIN_KEYWORDS = (
    "rna",
    "ribonucleotidyl",
    "ribonucleotide-rna",
    "oligoribonucleotide",
    "polyribonucleotide",
    "poly(a)",
    "poly(u)",
)
DNA_CHEBIS = {
    "CHEBI:17239",  # dCMP
    "CHEBI:16890",  # dAMP
    "CHEBI:16192",  # dGMP
    "CHEBI:17013",  # dTMP
}
DNA_POLYMER_TYPES = {PolymerType.DNA}


class RNANuclease(ReactionClass):
    """RNA nuclease

    Examples:
    - RNase A: endonuclease cleaving at pyrimidines
    - RNase H: RNA-DNA hybrid specific
    - RNase III: double-stranded RNA endonuclease
    - RNase T1: guanosine-specific endonuclease
    
    This is ULTRA-SPECIFIC:
    - Only ~50-100 reactions in databases
    - Requires RNA substrates (not DNA)
    - Produces ribonucleotides (not deoxyribonucleotides)
    - Essential for RNA metabolism
    """

    GO_ID = "GO:0004540"  # ribonuclease activity
    EC_NUMBER_PREFIX = "3.1.27.-"  # Endoribonucleases producing 5'-phosphomonoesters

    # Define patterns using DSL
    PATTERNS: list[Reaction] = [
        # RNA hydrolysis: RNA + H2O → fragments
        var("RNA") + p(water) >> var("RNA_fragments"),
        # With phosphate production
        var("RNA") + p(water) >> var("RNA_fragments") + p(phosphate) + optional(h_plus),
        # With nucleotide production
        var("RNA") + p(water) >> var("RNA_fragment") + var("nucleotide"),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is ribonuclease using RNA-SPECIFIC criteria.

        RIBONUCLEASE SIGNATURE:
        1. Must consume H2O (hydrolytic cleavage)
        2. Should involve RNA substrates (not DNA)
        3. Should produce ribonucleotides or RNA fragments
        4. Should be 2→2 or 2→3 reaction typically
        5. May produce phosphate from backbone cleavage
        
        This tests RNA vs DNA specificity!
        """
        # Must consume H2O for hydrolysis
        has_water = any(
            p.chebi_id == CHEBI_H2O for p in reaction.left_participants
        )
        
        if not has_water:
            return ClassificationResult(
                is_member=False,
                explanation="No H2O reactant - ribonucleases require water for hydrolysis"
            )
            
        has_rna_chain_substrate = any(
            _is_rna_chain(participant) for participant in reaction.left_participants
        )
        if not has_rna_chain_substrate:
            return ClassificationResult(
                is_member=False,
                explanation="No RNA chain substrate - ribonucleases cleave RNA phosphodiester bonds"
            )

        has_dna_components = any(
            _is_dna_context(participant)
            for participant in (
                reaction.left_participants + reaction.right_participants
            )
        )
        if has_dna_components:
            return ClassificationResult(
                is_member=False,
                explanation="Contains DNA ChEBI IDs - this is likely a DNase, not RNase"
            )

        rna_fragment_products = sum(
            1
            for participant in reaction.right_participants
            if _is_rna_chain(participant)
        )
        if rna_fragment_products < 2:
            return ClassificationResult(
                is_member=False,
                explanation="No RNA chain fragmentation products detected"
            )
        
        # Should be reasonable stoichiometry for nuclease
        reactant_count = len(reaction.left_participants)
        product_count = len(reaction.right_participants)
        
        if reactant_count not in [2, 3] or product_count not in [2, 3, 4]:
            return ClassificationResult(
                is_member=False,
                explanation=f"Wrong stoichiometry ({reactant_count}→{product_count}) - expected nuclease pattern"
            )
        
        # May produce phosphate (from RNA backbone cleavage)
        any(
            p.chebi_id == "CHEBI:18367" or  # phosphate
            (False)
            for p in reaction.right_participants
        )
        
        return ClassificationResult(
            is_member=True,
            explanation="Ribonuclease: hydrolytic cleavage of an RNA chain"
        )


def _is_rna_chain(participant: Participant) -> bool:
    if participant.polymer_type in RNA_POLYMER_TYPES:
        return True
    text = " ".join(
        value.lower()
        for value in (participant.name, participant.chebi_id)
        if value
    )
    return any(keyword in text for keyword in RNA_CHAIN_KEYWORDS)


def _is_dna_context(participant: Participant) -> bool:
    if participant.polymer_type in DNA_POLYMER_TYPES:
        return True
    if participant.chebi_id in DNA_CHEBIS:
        return True
    return "dna" in (participant.name or "").lower()
