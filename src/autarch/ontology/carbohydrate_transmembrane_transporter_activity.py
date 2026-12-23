"""carbohydrate transmembrane transporter activity."""

from typing import ClassVar

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.abc_type_carbohydrate_transporter import ABCTypeCarbohydrateTransporter
from autarch.ontology.transport_utils import (
    atom_count,
    is_carbohydrate_or_derivative,
    reactive_transported_pairs,
)


class CarbohydrateTransmembraneTransporterActivity(ExplicitGoAggregate):
    """carbohydrate transmembrane transporter activity."""

    GO_ID = "GO:0015144"
    CONCEPT_PHRASE = "carbohydrate transmembrane transporter activity"
    CHILD_CLASSES = (ABCTypeCarbohydrateTransporter,)
    SUPPORTED_OPEN_CHAIN_TRANSPORT_CONTEXTS: ClassVar[dict[str, str]] = {
        "CHEBI:17522": "glycerol channel",
        "CHEBI:40822": "allose import",
        "CHEBI:57990": "dehydrogluconate proton-coupled transport",
    }
    SUPPORTED_GROUP_TRANSLOCATION_CONTEXTS: ClassVar[
        tuple[tuple[tuple[str, ...], tuple[str, ...], str], ...]
    ] = (
        (
            ("phospho-l-histidyl", "sucrose"),
            ("sucrose 6(g)-phosphate", "l-histidyl"),
            "sucrose phosphotransferase transport",
        ),
        (
            ("keto-l-sorbose", "phospho-l-histidyl"),
            ("l-sorbose 1-phosphate", "l-histidyl"),
            "sorbose phosphotransferase transport",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for carbohydrate transport and group-translocation contexts."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        transported = reactive_transported_pairs(reaction)
        if transported:
            context_explanations = []
            for left_participant, _ in transported:
                if _is_simple_carbohydrate_transport_substrate(left_participant):
                    context_explanations.append(
                        left_participant.name
                        or left_participant.chebi_id
                        or "carbohydrate"
                    )
                    continue
                context = self.SUPPORTED_OPEN_CHAIN_TRANSPORT_CONTEXTS.get(
                    left_participant.chebi_id or ""
                )
                if context is None:
                    return ClassificationResult(
                        is_member=False,
                        explanation="Transported substrate is not a supported carbohydrate context",
                    )
                context_explanations.append(context)

            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Carbohydrate transmembrane transport: "
                    f"{', '.join(context_explanations)}"
                ),
            )

        group_translocation = self.group_translocation_context(reaction)
        if group_translocation is not None:
            return ClassificationResult(
                is_member=True,
                explanation=f"Carbohydrate group translocation: {group_translocation}",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No supported carbohydrate transport context detected",
        )

    @classmethod
    def group_translocation_context(cls, reaction: Reaction) -> str | None:
        """Return a supported carbohydrate phosphotransferase context."""
        substrate_str, product_str = _reaction_text_sides(reaction)
        for substrates, products, explanation in cls.SUPPORTED_GROUP_TRANSLOCATION_CONTEXTS:
            if all(substrate in substrate_str for substrate in substrates) and all(
                product in product_str for product in products
            ):
                return explanation
        return None


def _is_simple_carbohydrate_transport_substrate(participant: Participant) -> bool:
    """Return True for neutral carbohydrate transport substrates."""
    return (
        is_carbohydrate_or_derivative(participant)
        and atom_count(participant, 7) == 0
    )


def _reaction_text_sides(reaction: Reaction) -> tuple[str, str]:
    """Return lower-cased substrate and product text from label or participant names."""
    label = reaction.label.casefold()
    if "=" in label:
        substrate_text, product_text = label.split("=", 1)
        return substrate_text.strip(), product_text.strip()

    return (
        " ".join(
            participant.name or "" for participant in reaction.left_participants
        ).casefold(),
        " ".join(
            participant.name or "" for participant in reaction.right_participants
        ).casefold(),
    )
