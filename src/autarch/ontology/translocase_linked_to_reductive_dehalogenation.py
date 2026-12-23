"""Translocase linked to reductive dehalogenation.

Operational helper for transport coupled to reductive dehalogenation chemistry.
"""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.primary_active_transmembrane_transporter import (
    PrimaryActiveTransmembraneTransporter,
)


# Common halide product IDs
CHEBI_CHLORIDE = "CHEBI:17996"
CHEBI_BROMIDE = "CHEBI:15858"
CHEBI_FLUORIDE = "CHEBI:17051"
CHEBI_IODIDE = "CHEBI:16382"

HALIDE_IDS = {CHEBI_CHLORIDE, CHEBI_BROMIDE, CHEBI_FLUORIDE, CHEBI_IODIDE}


class TranslocaseLinkedToReductiveDehalogenation(PrimaryActiveTransmembraneTransporter):
    """primary active transmembrane transporter activity

    Translocase powered by reductive dehalogenation.
    The energy released by removing a halogen substituent (with reduction)
    drives transport across the membrane.

    Examples:
    - Organohalide-respiring bacteria use reductive dehalogenation
      coupled to proton translocation across membranes
    """

    # No exact GO term is present in the local cache. EC 7.6 is a
    # transported-substrate branch, not reductive-dehalogenation coupling.
    GO_ID: ClassVar[Optional[str]] = None
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = None

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a reductive dehalogenation-coupled translocase.

        Strategy:
        1. Must be a transport reaction
        2. Must produce halide ion (dehalogenation)
        3. Does NOT require ATP
        """
        # Must be a transport reaction
        if not reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="No molecule transported between locations",
            )

        transported = reaction.get_transported_molecules()
        if not transported:
            return ClassificationResult(
                is_member=False,
                explanation="No transported molecules detected",
            )

        # Check for halide as product (dehalogenation)
        has_halide_product = any(
            p.chebi_id in HALIDE_IDS
            for p in reaction.right_participants
        )
        has_organic_halogen_substrate = any(
            _is_organic_halogen_substrate(participant)
            for participant in reaction.left_participants
        )

        if not (has_halide_product and has_organic_halogen_substrate):
            return ClassificationResult(
                is_member=False,
                explanation="No halide produced - not reductive dehalogenation-coupled translocase",
            )

        transport_info = [f"{mol_id}: {f}→{t}" for mol_id, f, t in transported]
        return ClassificationResult(
            is_member=True,
            explanation=f"Translocase (reductive dehalogenation-coupled): {', '.join(transport_info)}",
        )


HALOGEN_ATOMIC_NUMBERS = {9, 17, 35, 53}


def _is_organic_halogen_substrate(participant: Participant) -> bool:
    """Return True for non-halide substrates bearing a carbon-halogen bond candidate."""
    if participant.chebi_id in HALIDE_IDS:
        return False

    mol = participant.get_mol()
    if mol is not None:
        has_carbon = any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms())
        has_halogen = any(
            atom.GetAtomicNum() in HALOGEN_ATOMIC_NUMBERS for atom in mol.GetAtoms()
        )
        if has_carbon and has_halogen:
            return True

    text = (participant.name or "").casefold()
    return any(
        term in text
        for term in ("chloro", "bromo", "fluoro", "iodo", "organohalide", "halogenated")
    )
