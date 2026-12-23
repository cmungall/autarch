"""metal cation:monoatomic cation antiporter activity."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.antiporter_activity import AntiporterActivity
from autarch.ontology.transport_utils import (
    coupled_transported_pairs,
    is_inorganic_cation,
    is_metal_ion,
)


class MetalCationMonoatomicCationAntiporterActivity(AntiporterActivity):
    """metal cation:monoatomic cation antiporter activity."""

    GO_ID = "GO:0140828"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return parent_result

        transported = coupled_transported_pairs(reaction)
        cation_keys = {
            _participant_key(left_participant)
            for left_participant, _ in transported
            if is_inorganic_cation(left_participant)
        }
        has_metal_cation = any(is_metal_ion(left_participant) for left_participant, _ in transported)
        if not (has_metal_cation and len(cation_keys) >= 2):
            return ClassificationResult(
                is_member=False,
                explanation="No metal-cation/monoatomic-cation antiport detected",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Metal cation:monoatomic cation antiporter activity",
        )


def _participant_key(participant: Participant) -> str:
    """Return a stable participant identity for distinct transported cations."""
    return participant.chebi_id or participant.smiles or participant.name or "unknown"
