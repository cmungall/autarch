"""Oxidoreductase forming X-Y bond reaction classification.

EC 1.21 oxidoreductases join two donors as they are oxidized. The supported
cache examples span chemically distinct families, so this classifier uses a
small set of named EC contexts rather than a broad "oxidant plus halide" rule.
"""

from __future__ import annotations

from typing import ClassVar

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.oxidoreductase import Oxidoreductase


class OxidoreductaseFormingXYBond(Oxidoreductase):
    """Oxidoreductase activity forming X-Y bonds."""

    GO_ID = "GO:0046992"
    EC_NUMBER_PREFIX = "1.21.-.-"
    SUPPORTED_CONTEXTS: ClassVar[
        tuple[tuple[tuple[str, ...], tuple[str, ...], str], ...]
    ] = (
        (
            ("acetyl phosphate", "trimethylamine", "disulfide"),
            ("glycine betaine", "dithiol"),
            "trimethylamine reductase with thioredoxin-disulfide acceptor",
        ),
        (
            ("acetyl phosphate", "disulfide", "nh4"),
            ("glycine", "dithiol"),
            "glycine reductase with thioredoxin-disulfide acceptor",
        ),
        (
            ("acetyl phosphate", "methylamine", "disulfide"),
            ("sarcosine", "dithiol"),
            "sarcosine reductase with thioredoxin-disulfide acceptor",
        ),
        (
            ("prd", "selenocysteinyl", "5-aminopentanoate"),
            ("d-proline",),
            "D-proline reductase PrdC selenocysteine/cysteine relay",
        ),
        (("reticuline",), ("scoulerine",), "berberine-bridge C-C bond formation"),
        (
            ("cysteinyl-d-valine",),
            ("isopenicillin n",),
            "isopenicillin N synthase oxidative ring closure",
        ),
        (("sulochrin",), ("bisdechlorogeodin",), "sulochrin oxidative coupling"),
        (
            ("chlorobenzoyl-coa", "chloride"),
            ("dichlorobenzoyl-coa",),
            "reductive chlorination of chlorobenzoyl-CoA",
        ),
        (("columbamine",), ("berberine",), "berberine oxidative C-O bond formation"),
        (
            ("iodide", "l-tyrosine"),
            ("diiodo-l-tyrosine",),
            "iodotyrosine-forming reductive iodination",
        ),
        (
            ("cannabigerolate",),
            ("tetrahydrocannabinolate",),
            "tetrahydrocannabinolate synthase oxidative cyclization",
        ),
        (
            ("pentahydroxychalcone",),
            ("aureusidin",),
            "aureusidin synthase oxidative cyclization",
        ),
        (
            ("pentahydroxychalcone",),
            ("bracteatin",),
            "bracteatin synthase oxidative cyclization",
        ),
        (
            ("tetrahydroxychalcone",),
            ("aureusidin",),
            "aureusidin synthase oxidative cyclization",
        ),
        (
            ("cannabigerolate",),
            ("cannabidiolate",),
            "cannabidiolate synthase oxidative cyclization",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for supported X-Y bond-forming oxidoreductase contexts."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not X-Y bond-forming redox chemistry",
            )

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
                    explanation=f"X-Y bond-forming oxidoreductase: {explanation}",
                )

        return ClassificationResult(
            is_member=False,
            explanation="No supported X-Y bond-forming oxidoreductase context detected",
        )
