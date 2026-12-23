"""lyases acting on amides, amidines, etc."""

from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.protein_specific_residual_activities import (
    PeptidylamidoglycolateLyaseActivity,
)


class LyasesActingOnAmidesAmidinesEtc(ExplicitEcAggregate):
    """lyases acting on amides, amidines, etc."""

    EC_NUMBER_PREFIX = '4.3.2.-'
    CHILD_CLASSES = (PeptidylamidoglycolateLyaseActivity,)
    SUPPORTED_CONTEXTS = (
        (
            "ureidoglycolate",
            ("urea", "glyoxylate"),
            "ureidoglycolate lyase",
        ),
        (
            "n(6)-(1,2-dicarboxyethyl)-amp",
            ("fumarate", "amp"),
            "adenylosuccinate lyase",
        ),
        (
            "epsilon-(gamma-l-glutamyl)-l-lysine",
            ("5-oxo-l-proline", "l-lysine"),
            "gamma-glutamylamine cyclotransferase",
        ),
        (
            "alpha-(gamma-l-glutamyl)-l-amino acid",
            ("5-oxo-l-proline", "l-alpha-amino acid"),
            "gamma-glutamylcyclotransferase",
        ),
        (
            "5-amino-1-(5-phospho-beta-d-ribosyl)imidazole-4-carboxamido]succinate",
            ("fumarate",),
            "SAICAR lyase",
        ),
        (
            "arginino)succinate",
            ("fumarate", "l-arginine"),
            "argininosuccinate lyase",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for supported EC 4.3.2 C-N lyase contexts."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        label_lower = reaction.label.lower() if reaction.label else ""
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""
        for substrate, products, explanation in self.SUPPORTED_CONTEXTS:
            if substrate in substrate_str and all(
                product in product_str for product in products
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation=f"Lyase acting on amides/amidines: {explanation}",
                )

        return child_result
