"""carbon-nitrogen lyases."""

from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.ammonia_lyase import AmmoniaLyase
from autarch.ontology.lyases_acting_on_amides_amidines_etc import LyasesActingOnAmidesAmidinesEtc
from autarch.datamodel import ClassificationResult, Reaction


class CarbonNitrogenLyases(ExplicitEcAggregate):
    """carbon-nitrogen lyases."""

    EC_NUMBER_PREFIX = '4.3.-.-'
    CHILD_CLASSES = (
        AmmoniaLyase,
        LyasesActingOnAmidesAmidinesEtc,
    )
    SUPPORTED_CONTEXTS = (
        (
            ("4-nitrophenyl-3-ketovalidamine",),
            ("4-nitroaniline",),
            "3-ketovalidoxylamine C-N lyase",
        ),
        (
            (
                "ribose 5-phosphate",
                "glyceraldehyde 3-phosphate",
                "glutamine",
            ),
            ("pyridoxal 5'-phosphate", "glutamate"),
            "glutamine-hydrolysing pyridoxal phosphate synthase",
        ),
        (
            ("aspartate 4-semialdehyde", "pyruvate"),
            ("tetrahydrodipicolinate",),
            "dihydrodipicolinate synthase",
        ),
        (
            ("choline",),
            ("trimethylamine", "acetaldehyde"),
            "choline trimethylamine-lyase",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check curated C-N lyase children, then narrow EC 4.3 residual contexts."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        context = self._supported_context(reaction)
        if context is not None:
            return ClassificationResult(
                is_member=True,
                explanation=f"carbon-nitrogen lyases: {context}",
            )

        return child_result

    @classmethod
    def _supported_context(cls, reaction: Reaction) -> str | None:
        """Return a compact named EC 4.3 context matched from the RHEA label."""
        label = (reaction.label or "").casefold()
        if "=" not in label:
            return None
        substrate_text, product_text = label.split("=", 1)
        for substrates, products, explanation in cls.SUPPORTED_CONTEXTS:
            if all(substrate in substrate_text for substrate in substrates) and all(
                product in product_text for product in products
            ):
                return explanation
        return None
