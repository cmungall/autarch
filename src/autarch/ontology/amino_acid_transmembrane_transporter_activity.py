"""amino acid transmembrane transporter activity."""

from __future__ import annotations

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.reaction import ReactionClass
from autarch.ontology.transport_utils import (
    is_amino_acid_transport_substrate,
    is_inorganic_cation,
    is_monoatomic_anion,
    reactive_transported_pairs,
)


class AminoAcidTransmembraneTransporterActivity(ReactionClass):
    """amino acid transmembrane transporter activity."""

    GO_ID = "GO:0015171"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for amino-acid transport across a membrane."""
        if not reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Not a transport reaction",
            )

        transported = reactive_transported_pairs(reaction)
        if not transported:
            return ClassificationResult(
                is_member=False,
                explanation="No transported substrate pair beyond transport spectators",
            )

        substantive = [
            (left, right) for left, right in transported if not _is_coupling_ion(left)
        ]
        if not substantive:
            return ClassificationResult(
                is_member=False,
                explanation="No transported amino-acid substrate beyond coupling ions",
            )

        if not all(is_amino_acid_transport_substrate(left) for left, _ in substantive):
            return ClassificationResult(
                is_member=False,
                explanation="Transported substrate is not consistently amino-acid-like",
            )

        transport_info = [
            f"{left.chebi_id or 'unknown'}: {left.location or 'unknown'}→{right.location or 'unknown'}"
            for left, right in substantive
        ]
        return ClassificationResult(
            is_member=True,
            explanation=f"Amino acid transmembrane transporter: {', '.join(transport_info)}",
        )


def _is_coupling_ion(participant: Participant) -> bool:
    """Return True for inorganic ions coupled to amino-acid transport."""
    return is_inorganic_cation(participant) or is_monoatomic_anion(participant)
