"""antioxidant activity."""

from typing import ClassVar

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.peroxidase import Peroxidase
from autarch.ontology.protein_specific_residual_activities import SulfiredoxinActivity
from autarch.ontology.superoxide_dismutase import SuperoxideDismutase


class AntioxidantActivity(ExplicitGoAggregate):
    """antioxidant activity."""

    GO_ID = "GO:0016209"
    CONCEPT_PHRASE = "antioxidant activity"
    CHILD_CLASSES = (Peroxidase, SuperoxideDismutase, SulfiredoxinActivity)
    SUPPORTED_CONTEXTS: ClassVar[
        tuple[tuple[tuple[str, ...], tuple[str, ...], str], ...]
    ] = (
        (
            ("hydroperoxide", "dithiol"),
            ("disulfide", "alcohol", "h2o"),
            "hydroperoxide reduction by a dithiol",
        ),
        (
            ("glutathione", "nadp"),
            ("glutathione disulfide", "nadph"),
            "glutathione reductase direction",
        ),
        (
            ("hydroxy-s-oxy-l-cysteinyl", "dithiol", "atp"),
            ("hydroxy-l-cysteinyl", "disulfide", "adp"),
            "sulfiredoxin/peroxiredoxin repair",
        ),
        (
            ("hydroperoxy polyunsaturated fatty acid", "glutathione"),
            ("hydroxy polyunsaturated fatty acid", "glutathione disulfide"),
            "glutathione peroxidase lipid hydroperoxide reduction",
        ),
        (
            ("thioredoxin", "dithiol", "nadp"),
            ("thioredoxin", "disulfide", "nadph"),
            "thioredoxin reductase direction",
        ),
        (
            ("superoxide", "h(+)"),
            ("h2o2",),
            "superoxide reductase",
        ),
        (
            ("l-dehydroascorbate", "glutathione"),
            ("glutathione disulfide", "l-ascorbate"),
            "dehydroascorbate reductase",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check child antioxidant classes and supported redox contexts."""
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        label_lower = reaction.label.lower() if reaction.label else ""
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""
        for substrates, products, explanation in self.SUPPORTED_CONTEXTS:
            if all(substrate in substrate_str for substrate in substrates) and all(
                product in product_str for product in products
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation=f"Antioxidant activity: {explanation}",
                )

        return ClassificationResult(
            is_member=False,
            explanation="No supported antioxidant activity child or context matched",
        )
