"""Alcohol dehydrogenase (NADP+) activity."""

from __future__ import annotations

from typing import ClassVar

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.alcohol_dehydrogenase_nad import _has_phrase, _reaction_side_text
from autarch.ontology.oxidoreductase_acting_on_the_ch_oh_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor,
)


class AlcoholDehydrogenaseNADP(
    OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor
):
    """alcohol dehydrogenase (NADP+) activity."""

    GO_ID = "GO:0008106"
    EC_NUMBER_PREFIX = "1.1.1.2"
    SUPPORTED_CONTEXTS: ClassVar[
        tuple[tuple[tuple[str, ...], tuple[str, ...], str], ...]
    ] = (
        (
            ("a primary alcohol", "nadp"),
            ("an aldehyde", "nadph"),
            "generic primary alcohol to aldehyde",
        ),
        (
            ("a secondary alcohol", "nadp"),
            ("a ketone", "nadph"),
            "generic secondary alcohol to ketone",
        ),
        (("pyridoxine", "nadp"), ("pyridoxal", "nadph"), "pyridoxine dehydrogenase"),
        (
            ("3-methylbutanol", "nadp"),
            ("3-methylbutanal", "nadph"),
            "branched-chain alcohol dehydrogenase",
        ),
        (("ethanol", "nadp"), ("acetaldehyde", "nadph"), "ethanol dehydrogenase"),
        (
            ("all-trans-retinol", "nadp"),
            ("all-trans-retinal", "nadph"),
            "retinol dehydrogenase",
        ),
        (("l-arabinitol", "nadp"), ("l-arabinose", "nadph"), "L-arabinitol dehydrogenase"),
        (("xylitol", "nadp"), ("d-xylose", "nadph"), "xylitol dehydrogenase"),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for supported NADP-specific alcohol dehydrogenase contexts."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not NADP alcohol dehydrogenase chemistry",
            )

        substrate_str, product_str = _reaction_side_text(reaction)
        for substrates, products, explanation in self.SUPPORTED_CONTEXTS:
            if all(_has_phrase(substrate_str, substrate) for substrate in substrates) and all(
                _has_phrase(product_str, product) for product in products
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation=f"Alcohol dehydrogenase (NADP+): {explanation}",
                )

        return ClassificationResult(
            is_member=False,
            explanation="No supported NADP-specific alcohol dehydrogenase context detected",
        )
