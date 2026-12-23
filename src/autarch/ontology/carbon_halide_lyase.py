"""Carbon-halide lyase reaction classification.

EC 4.5: Carbon-halide lyases catalyze the cleavage of C-halide bonds.
These enzymes remove halide ions (Cl-, Br-, F-, I-) from substrates
without hydrolysis.

Pattern: R-X → R' + HX (where X = halide)
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH4,
    CHEBI_O2,
)
from autarch.ontology.lyase import Lyase

CHEBI_FORMALDEHYDE = "CHEBI:16842"
CHEBI_PYRUVATE = "CHEBI:15361"


class CarbonHalideLyase(Lyase):
    """carbon-halide lyase

    EC 4.5.x.x includes:
    - DDT-dehydrochlorinase (4.5.1.1)
    - 3-chloro-D-alanine dehydrochlorinase (4.5.1.2)
    - Dichloromethane dehalogenase (4.5.1.3)
    - Haloalkane dehalogenase-like lyases

    Examples:
    - DDT = DDE + HCl
    - 3-chloro-D-alanine = pyruvate + NH3 + HCl
    """

    GO_ID = "GO:0016848"  # carbon-halide lyase activity
    EC_NUMBER_PREFIX = "4.5.-.-"

    # Halide-related ChEBI IDs
    CHEBI_CHLORIDE = "CHEBI:17996"
    CHEBI_BROMIDE = "CHEBI:15858"
    CHEBI_FLUORIDE = "CHEBI:17051"
    CHEBI_IODIDE = "CHEBI:16382"
    CHEBI_HCL = "CHEBI:17883"

    HALIDE_CHEBI_IDS = {
        CHEBI_CHLORIDE,
        CHEBI_BROMIDE,
        CHEBI_FLUORIDE,
        CHEBI_IODIDE,
        CHEBI_HCL,
    }

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a carbon-halide lyase.

        Strategy:
        1. Must pass parent Lyase checks
        2. Look for halide release (products)
        3. Look for label patterns indicating dehalogenation
        """
        parent_result = super().check_membership_impl(reaction)

        has_halide_product = any(
            p.chebi_id in self.HALIDE_CHEBI_IDS for p in reaction.right_participants
        )
        if not has_halide_product:
            if parent_result.is_member:
                return ClassificationResult(
                    is_member=False,
                    explanation="Lyase but no halide release detected",
                )
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a lyase: {parent_result.explanation}",
            )

        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not carbon-halide lyase",
            )

        if _has_redox_context(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Oxidative dehalogenation - not carbon-halide lyase",
            )

        if parent_result.is_member and not _has_water_reactant(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Carbon-halide lyase: non-hydrolytic dehydrohalogenation with halide release",
            )

        if _has_chloro_amino_acid_elimination(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Carbon-halide lyase: chloro-amino-acid elimination with halide and ammonium release",
            )

        if _has_dichloromethane_lyase_context(reaction, self.HALIDE_CHEBI_IDS):
            return ClassificationResult(
                is_member=True,
                explanation="Carbon-halide lyase: dichloromethane conversion to formaldehyde and chloride",
            )

        if _has_thioglycolate_chloroalanine_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Carbon-halide lyase: thiol substitution on chloroalanine with chloride release",
            )

        if parent_result.is_member:
            return ClassificationResult(
                is_member=False, explanation="Lyase but no C-halide cleavage pattern"
            )

        return ClassificationResult(
            is_member=False, explanation=f"Not a lyase: {parent_result.explanation}"
        )


def _has_water_reactant(reaction: Reaction) -> bool:
    return any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    )


def _has_redox_context(reaction: Reaction) -> bool:
    redox_ids = {CHEBI_NAD_PLUS, CHEBI_NADH, CHEBI_NADP_PLUS, CHEBI_NADPH, CHEBI_O2}
    return any(
        participant.chebi_id in redox_ids
        for participant in reaction.left_participants + reaction.right_participants
    )


def _has_chloro_amino_acid_elimination(reaction: Reaction) -> bool:
    left_text = _participant_text(reaction.left_participants)
    right_text = _participant_text(reaction.right_participants)
    has_chloro_amino_acid = "chloro" in left_text and (
        "alanine" in left_text or "amino" in left_text
    )
    has_ammonium = any(
        participant.chebi_id == CHEBI_NH4 for participant in reaction.right_participants
    )
    has_oxoacid = (
        any(
            participant.chebi_id == CHEBI_PYRUVATE
            for participant in reaction.right_participants
        )
        or "2-oxo" in right_text
    )
    return has_chloro_amino_acid and has_ammonium and has_oxoacid


def _has_dichloromethane_lyase_context(
    reaction: Reaction, halide_ids: set[str]
) -> bool:
    left_text = _participant_text(reaction.left_participants)
    halide_count = sum(
        1
        for participant in reaction.right_participants
        if participant.chebi_id in halide_ids
    )
    has_formaldehyde = any(
        participant.chebi_id == CHEBI_FORMALDEHYDE
        for participant in reaction.right_participants
    )
    return "dichloromethane" in left_text and has_formaldehyde and halide_count >= 2


def _has_thioglycolate_chloroalanine_context(reaction: Reaction) -> bool:
    left_text = _participant_text(reaction.left_participants)
    right_text = _participant_text(reaction.right_participants)
    return (
        "thioglycolate" in left_text
        and "chloro" in left_text
        and "cysteine" in right_text
    )


def _participant_text(participants: list[Participant]) -> str:
    return " ".join(participant.name or "" for participant in participants).lower()
