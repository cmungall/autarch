"""Alcohol dehydrogenase NAD activity."""

from __future__ import annotations

import re
from typing import ClassVar

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_oh_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor,
)


class AlcoholDehydrogenaseNAD(
    OxidoreductaseActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor
):
    """alcohol dehydrogenase NAD."""

    GO_ID = "GO:0004022"
    EC_NUMBER_PREFIX = "1.1.1.1"
    SUPPORTED_CONTEXTS: ClassVar[
        tuple[tuple[tuple[str, ...], tuple[str, ...], str], ...]
    ] = (
        (("l-iditol", "nad"), ("keto-l-sorbose", "nadh"), "L-iditol dehydrogenase"),
        (
            ("perillyl alcohol", "nad"),
            ("perillyl aldehyde", "nadh"),
            "perillyl-alcohol dehydrogenase",
        ),
        (
            ("a primary alcohol", "nad"),
            ("an aldehyde", "nadh"),
            "generic primary alcohol to aldehyde",
        ),
        (
            ("a secondary alcohol", "nad"),
            ("a ketone", "nadh"),
            "generic secondary alcohol to ketone",
        ),
        (
            ("aromatic primary alcohol", "nad"),
            ("aromatic aldehyde", "nadh"),
            "aromatic alcohol dehydrogenase",
        ),
        (("xanthoxin", "nad"), ("abscisic aldehyde", "nadh"), "xanthoxin dehydrogenase"),
        (
            ("indole-3-ethanol", "nad"),
            ("indole-3-acetaldehyde", "nadh"),
            "indole-3-ethanol dehydrogenase",
        ),
        (("myo-inositol", "nad"), ("scyllo-inosose", "nadh"), "inositol dehydrogenase"),
        (
            ("3-methylbutanol", "nad"),
            ("3-methylbutanal", "nadh"),
            "branched-chain alcohol dehydrogenase",
        ),
        (("methanol", "nad"), ("formaldehyde", "nadh"), "methanol dehydrogenase"),
        (
            ("all-trans-retinol", "nad"),
            ("all-trans-retinal", "nadh"),
            "all-trans-retinol dehydrogenase",
        ),
        (
            ("hexadecan-1-ol", "nad"),
            ("hexadecanal", "nadh"),
            "long-chain alcohol dehydrogenase",
        ),
        (("octan-1-ol", "nad"), ("octanal", "nadh"), "octanol dehydrogenase"),
        (("ethanol", "nad"), ("acetaldehyde", "nadh"), "ethanol dehydrogenase"),
        (
            ("keto-d-fructose", "nadh"),
            ("d-sorbitol", "nad"),
            "sorbitol dehydrogenase reverse direction",
        ),
        (("butan-1-ol", "nad"), ("butanal", "nadh"), "butanol dehydrogenase"),
        (
            ("11-cis-retinol", "nad"),
            ("11-cis-retinal", "nadh"),
            "11-cis-retinol dehydrogenase",
        ),
    )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check for supported NAD-specific alcohol dehydrogenase contexts."""
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not NAD alcohol dehydrogenase chemistry",
            )

        substrate_str, product_str = _reaction_side_text(reaction)
        for substrates, products, explanation in self.SUPPORTED_CONTEXTS:
            if all(_has_phrase(substrate_str, substrate) for substrate in substrates) and all(
                _has_phrase(product_str, product) for product in products
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation=f"Alcohol dehydrogenase (NAD+): {explanation}",
                )

        return ClassificationResult(
            is_member=False,
            explanation="No supported NAD-specific alcohol dehydrogenase context detected",
        )


def _reaction_side_text(reaction: Reaction) -> tuple[str, str]:
    """Return comparable text for the reaction's substrate and product sides."""
    if reaction.label:
        label_parts = reaction.label.lower().split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""
        return substrate_str, product_str
    return (
        _participant_side_text(reaction.left_participants),
        _participant_side_text(reaction.right_participants),
    )


def _participant_side_text(participants: list[Participant]) -> str:
    """Return searchable participant names and identifiers for one reaction side."""
    return " ".join(
        text.lower()
        for participant in participants
        for text in (participant.name, participant.chebi_id, participant.smiles)
        if text
    )


def _has_phrase(text: str, phrase: str) -> bool:
    """Match full phrase tokens so ethanol does not match indole-3-ethanol."""
    if phrase == "ethanol":
        pattern = rf"(?<![\w-]){re.escape(phrase)}(?![\w-])"
    else:
        pattern = rf"(?<!\w){re.escape(phrase)}(?!\w)"
    return re.search(pattern, text) is not None
