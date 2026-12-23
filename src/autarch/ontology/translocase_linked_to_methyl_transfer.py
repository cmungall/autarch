"""Translocase linked to methyl transfer.

Primary active transport driven by methyl-transfer chemistry.
"""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.primary_active_transmembrane_transporter import (
    PrimaryActiveTransmembraneTransporter,
)
from autarch.molecules import CHEBI_SAM, CHEBI_SAH


class TranslocaseLinkedToMethylTransfer(PrimaryActiveTransmembraneTransporter):
    """primary active transmembrane transporter activity

    Translocase powered by methyl group transfer.
    The energy released by transferring a methyl group
    (e.g., from S-adenosylmethionine) drives transport across the membrane.

    Examples:
    - Na+-transporting methyltransferase (methanogenesis pathway)
    """

    GO_ID: ClassVar[Optional[str]] = "GO:0015452"  # methyl transfer-driven active transmembrane transporter activity
    # EC 7.4 is a transported-substrate branch, not methyl-transfer coupling.
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = None

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a methyl transfer-coupled translocase.

        Strategy:
        1. Must be a transport reaction
        2. Must show methyl transfer (SAM -> SAH or similar)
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

        # Check for methyl transfer (SAM consumed, SAH produced). Do not infer
        # methyl transfer from cargo names such as trimethylammonium.
        has_methyl_transfer = any(_is_sam(p) for p in reaction.left_participants) and any(
            _is_sah(p) for p in reaction.right_participants
        )

        if not has_methyl_transfer:
            return ClassificationResult(
                is_member=False,
                explanation="No methyl transfer detected - not methyl transfer-coupled translocase",
            )

        transport_info = [f"{mol_id}: {f}→{t}" for mol_id, f, t in transported]
        return ClassificationResult(
            is_member=True,
            explanation=f"Translocase (methyl transfer-coupled): {', '.join(transport_info)}",
        )


def _is_sam(participant: Participant) -> bool:
    """Return True for S-adenosyl-L-methionine participants."""
    text = (participant.name or "").casefold()
    return participant.chebi_id == CHEBI_SAM or "s-adenosyl-l-methionine" in text


def _is_sah(participant: Participant) -> bool:
    """Return True for S-adenosyl-L-homocysteine participants."""
    text = (participant.name or "").casefold()
    return participant.chebi_id == CHEBI_SAH or "s-adenosyl-l-homocysteine" in text
