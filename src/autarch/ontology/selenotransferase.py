"""Selenotransferase reaction classification."""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS, CHEBI_PHOSPHATE
from autarch.ontology.transferase import Transferase

CHEBI_SELENOPHOSPHATE = "CHEBI:16144"
PHOSPHATE_PRODUCT_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838", "CHEBI:18367"}
SPECTATOR_IDS = {CHEBI_SELENOPHOSPHATE, CHEBI_H2O, CHEBI_H_PLUS} | PHOSPHATE_PRODUCT_IDS
FREE_SELENIUM_TERMS = {
    "hydrogenselenide",
    "selenide",
    "selenium",
}


class Selenotransferase(Transferase):
    """Catalysis of the transfer of a selenium-containing group from one compound (donor) to another (acceptor)."""

    GO_ID = "GO:0016785"  # selenotransferase activity
    EC_NUMBER_PREFIX = "2.9.-.-"  # Transferring selenium-containing groups

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a selenotransferase.

        EC 2.9 reactions in the cache use selenophosphate as the selenium
        donor, release phosphate, and install selenium on an acceptor.
        """
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction - not selenium group transfer",
            )

        if not any(
            _is_selenophosphate(participant)
            for participant in reaction.left_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No selenophosphate selenium donor",
            )

        if not any(
            _is_phosphate_product(participant)
            for participant in reaction.right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No phosphate leaving group from selenophosphate",
            )

        has_acceptor = any(
            participant.chebi_id not in SPECTATOR_IDS
            for participant in reaction.left_participants
        )
        if not has_acceptor:
            return ClassificationResult(
                is_member=False,
                explanation="No selenium acceptor substrate",
            )

        if not any(
            _is_selenium_acceptor_product(participant)
            for participant in reaction.right_participants
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No selenium-containing acceptor product",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Selenotransferase: selenophosphate donates selenium to an acceptor",
        )


def _is_selenophosphate(participant: Participant) -> bool:
    """Return true for the selenophosphate selenium donor."""
    return (
        participant.chebi_id == CHEBI_SELENOPHOSPHATE
        or _text(participant) == "selenophosphate"
    )


def _is_phosphate_product(participant: Participant) -> bool:
    """Return true for free phosphate products."""
    text = _text(participant)
    return participant.chebi_id in PHOSPHATE_PRODUCT_IDS or text in {
        "phosphate",
        "2 phosphate",
        "polyphosphate",
    }


def _is_selenium_acceptor_product(participant: Participant) -> bool:
    """Return true when selenium appears on an acceptor product, not as free selenium."""
    if _is_selenophosphate(participant):
        return False
    text = _text(participant)
    if text in FREE_SELENIUM_TERMS:
        return False
    smiles = participant.smiles.lower() if participant.smiles else ""
    return "seleno" in text or "selenium" in text or "[se" in smiles


def _text(participant: Participant) -> str:
    """Normalize participant text for label-based fallbacks."""
    return (participant.name or "").lower()
