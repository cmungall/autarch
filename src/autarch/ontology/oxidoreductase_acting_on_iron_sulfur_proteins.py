"""Oxidoreductase acting on iron-sulfur proteins reaction classification.

EC 1.18: Oxidoreductases acting on iron-sulfur proteins as donors.
These enzymes use iron-sulfur proteins (ferredoxin, rubredoxin) as
electron donors. Examples include ferredoxin-NADP+ reductase,
nitrogenase, and rubredoxin-NAD+ reductase.

Key features:
- Ferredoxin as electron donor/acceptor
- Rubredoxin as electron donor/acceptor
- Iron-sulfur cluster proteins in electron transfer chains
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_ATP,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NH4,
)
from autarch.ontology.oxidoreductase import Oxidoreductase

# Ferredoxin ChEBI IDs
CHEBI_FERREDOXIN_OXIDIZED = "CHEBI:33737"  # oxidized [2Fe-2S] ferredoxin
CHEBI_FERREDOXIN_REDUCED = "CHEBI:33738"  # reduced [2Fe-2S] ferredoxin
CHEBI_RUBREDOXIN_OXIDIZED = "CHEBI:29034"  # Fe(III) proxy used for oxidized rubredoxin
CHEBI_RUBREDOXIN_REDUCED = "CHEBI:29033"  # Fe(II) proxy used for reduced rubredoxin
CHEBI_DINITROGEN = "CHEBI:17997"
CHEBI_DIHYDROGEN = "CHEBI:18276"


class OxidoreductaseActingOnIronSulfurProteins(Oxidoreductase):
    """Catalysis of an oxidation-reduction (redox) reaction in which an iron-sulfur protein acts as hydrogen or electron donor and reduces an acceptor."""

    GO_ID = "GO:0016730"  # oxidoreductase activity, acting on iron-sulfur proteins as donors
    EC_NUMBER_PREFIX = "1.18.-.-"
    NAD_OXIDIZED = {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
    NAD_REDUCED = {CHEBI_NADH, CHEBI_NADPH}

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an oxidoreductase acting on iron-sulfur proteins.

        Strategy:
        1. Reduced iron-sulfur donor must become oxidized iron-sulfur product.
        2. Supported acceptors are NAD(P)+ or the ATP-dependent nitrogenase
           N2-reduction pattern.
        """
        forward = self._check_direction(
            reaction.left_participants,
            reaction.right_participants,
            reaction.label,
        )
        if forward.is_member:
            return forward

        reverse = self._check_direction(
            reaction.right_participants,
            reaction.left_participants,
            reaction.label,
        )
        if reverse.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=f"{reverse.explanation} (reverse reaction orientation)",
            )

        return forward

    def _check_direction(
        self,
        donor_side: list[Participant],
        product_side: list[Participant],
        reaction_label: str | None,
    ) -> ClassificationResult:
        label_lower = reaction_label.lower() if reaction_label else ""
        if not self._has_iron_sulfur_donor_conversion(
            donor_side,
            product_side,
            label_lower,
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Missing reduced-to-oxidized iron-sulfur donor conversion",
            )

        if self._has_nad_acceptor(donor_side, product_side):
            return ClassificationResult(
                is_member=True,
                explanation="Iron-sulfur protein oxidoreductase: reduced iron-sulfur donor reduces NAD(P)+",
            )

        if self._has_nitrogenase_acceptor(donor_side, product_side, label_lower):
            return ClassificationResult(
                is_member=True,
                explanation="Iron-sulfur protein oxidoreductase: nitrogenase ATP-dependent N2 reduction",
            )

        return ClassificationResult(
            is_member=False,
            explanation="Iron-sulfur donor present, but not a supported NAD(P)+ or nitrogenase acceptor branch",
        )

    def _has_iron_sulfur_donor_conversion(
        self,
        donor_side: list[Participant],
        product_side: list[Participant],
        label_lower: str,
    ) -> bool:
        return self._has_reduced_iron_sulfur(donor_side, label_lower) and self._has_oxidized_iron_sulfur(
            product_side,
            label_lower,
        )

    def _has_reduced_iron_sulfur(
        self,
        participants: list[Participant],
        label_lower: str,
    ) -> bool:
        side_text = self._participants_text(participants)
        if any(participant.chebi_id == CHEBI_FERREDOXIN_REDUCED for participant in participants):
            return True
        if "rubredoxin" in label_lower and any(
            participant.chebi_id == CHEBI_RUBREDOXIN_REDUCED for participant in participants
        ):
            return True
        return "reduced" in side_text and (
            "ferredoxin" in side_text or "rubredoxin" in side_text
        )

    def _has_oxidized_iron_sulfur(
        self,
        participants: list[Participant],
        label_lower: str,
    ) -> bool:
        side_text = self._participants_text(participants)
        if any(participant.chebi_id == CHEBI_FERREDOXIN_OXIDIZED for participant in participants):
            return True
        if "rubredoxin" in label_lower and any(
            participant.chebi_id == CHEBI_RUBREDOXIN_OXIDIZED for participant in participants
        ):
            return True
        return "oxidized" in side_text and (
            "ferredoxin" in side_text or "rubredoxin" in side_text
        )

    def _has_nad_acceptor(
        self,
        donor_side: list[Participant],
        product_side: list[Participant],
    ) -> bool:
        return any(participant.chebi_id in self.NAD_OXIDIZED for participant in donor_side) and any(
            participant.chebi_id in self.NAD_REDUCED for participant in product_side
        )

    def _has_nitrogenase_acceptor(
        self,
        donor_side: list[Participant],
        product_side: list[Participant],
        label_lower: str,
    ) -> bool:
        donor_ids = {participant.chebi_id for participant in donor_side}
        product_ids = {participant.chebi_id for participant in product_side}
        has_reactants = CHEBI_DINITROGEN in donor_ids and CHEBI_ATP in donor_ids and CHEBI_H2O in donor_ids
        has_products = (
            CHEBI_DIHYDROGEN in product_ids
            and CHEBI_NH4 in product_ids
            and CHEBI_ADP in product_ids
        )
        return (
            has_reactants
            and has_products
            and ("n2" in label_lower or "dinitrogen" in label_lower)
        )

    @staticmethod
    def _participants_text(participants: list[Participant]) -> str:
        return " ".join(participant.name or "" for participant in participants).lower()
