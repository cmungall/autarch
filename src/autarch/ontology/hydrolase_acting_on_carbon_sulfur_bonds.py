"""Hydrolase acting on carbon-sulfur bonds (GO:0046508, EC 3.13.-.-).

Catalysis of the hydrolysis of any carbon-sulfur bond, C-S.
These reactions cleave C-S bonds using water.
"""

import re

from autarch.datamodel import ClassificationResult, Reaction
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.reaction_diff import ReactionDiff


# Name patterns indicating C-S bond hydrolysis
CS_NAME_PATTERNS = [
    "thioether",
    "thioester",
    "carbon-sulfur",
    "carbon-sulphur",
    "c-s bond",
    "sulfoquinovos",
    "sulfinat",
    "desulfinat",
    "desulfonat",
    r"s-alkyl",
    "thioglycosid",
]
SULFUR_PRODUCT_TERMS = {
    "sulfit",
    "sulfid",
    "thiol",
    "mercapto",
    "hydrogen sulfide",
}
SULFUR_SUBSTRATE_TERMS = {
    "thio",
    "sulfo",
    "sulfinat",
    "mercapto",
}


def _reaction_text(reaction: Reaction) -> str:
    """Return normalized reaction and participant text."""
    return " ".join(
        [reaction.label or ""]
        + [
            participant.name or ""
            for participant in reaction.left_participants + reaction.right_participants
        ]
    ).lower()


def _matched_cs_pattern(text: str) -> str | None:
    """Return the first C-S hydrolysis name pattern matched in text."""
    for pattern in CS_NAME_PATTERNS:
        if re.search(pattern, text):
            return pattern
    return None


class HydrolaseActingOnCarbonSulfurBonds(Hydrolase):
    """Catalysis of the hydrolysis of any carbon-sulfur bond, C-S.

    These enzymes cleave C-S bonds using water, releasing sulfur-containing
    products (sulfite, sulfate, thiol, etc.).

    Examples include:
    - UDP-sulfoquinovose synthase
    - S-formylglutathione hydrolase (EC 3.1.2.12, though classified under ester hydrolases)
    - Carbon-sulfur lyases that use water
    """

    GO_ID = "GO:0046508"  # hydrolase activity, acting on carbon-sulfur bonds
    EC_NUMBER_PREFIX = "3.13.-.-"  # EC prefix for C-S bond hydrolases

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is hydrolysis of a C-S bond.

        Strategy:
        1. Must be a hydrolase (water-mediated bond cleavage)
        2. Check reaction/participant names for C-S bond patterns
        3. Check for sulfur in reactants and sulfur species in products
        """
        text = _reaction_text(reaction)
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            matched_reverse_pattern = self._matched_reverse_hydrolysis_pattern(
                reaction,
                text,
            )
            if matched_reverse_pattern:
                return ClassificationResult(
                    is_member=True,
                    explanation=(
                        "C-S bond hydrolysis: reverse-orientation pattern "
                        f"'{matched_reverse_pattern}'"
                    ),
                )
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a hydrolase reaction: {parent_result.explanation}",
            )

        if self._is_amino_acid_cs_lyase(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Amino acid C-S lyase deamination, not simple C-S hydrolysis",
            )

        if self._is_s_adenosylhomocysteine_hydrolysis(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="C-S bond hydrolysis: S-adenosyl-L-homocysteine to homocysteine and adenosine",
            )

        matched_pattern = _matched_cs_pattern(text)
        if matched_pattern:
            return ClassificationResult(
                is_member=True,
                explanation=f"C-S bond hydrolysis: pattern '{matched_pattern}'",
            )

        # Structural: sulfur in reactants, carbon in reactants, sulfur species in products
        diff = ReactionDiff(reaction)
        has_sulfur = "S" in diff.reactant_elements
        has_carbon = "C" in diff.reactant_elements

        if has_sulfur and has_carbon:
            # Look for sulfur-containing products (sulfite, sulfate, thiol, H2S, etc.)
            has_sulfur_product = any(
                p.name
                and any(
                    term in p.name.lower()
                    for term in SULFUR_PRODUCT_TERMS
                )
                for p in reaction.right_participants
            )

            # Also check for sulfur-containing reactant that loses sulfur
            has_sulfur_substrate = any(
                p.name
                and any(
                    term in p.name.lower()
                    for term in SULFUR_SUBSTRATE_TERMS
                )
                for p in reaction.left_participants
            )

            if has_sulfur_substrate and has_sulfur_product:
                return ClassificationResult(
                    is_member=True,
                    explanation="C-S bond hydrolysis: sulfur-containing substrate yields sulfur product",
                )

        return ClassificationResult(
            is_member=False,
            explanation="No evidence of C-S bond hydrolysis",
        )

    @staticmethod
    def _matched_reverse_hydrolysis_pattern(
        reaction: Reaction,
        text: str,
    ) -> str | None:
        """Detect bidirectional C-S hydrolase reactions cached in synthesis direction."""
        has_product_water = any(
            participant.name and participant.name.lower() == "water"
            for participant in reaction.right_participants
        )
        if not has_product_water:
            return None
        if "sulfoquinovos" in text:
            return "sulfoquinovos"
        return None

    @staticmethod
    def _is_amino_acid_cs_lyase(reaction: Reaction) -> bool:
        """Detect amino acid C-S lyase cleavage with deamination."""
        right_text = " ".join(
            participant.name or "" for participant in reaction.right_participants
        ).lower()
        has_thiol = "thiol" in right_text
        has_oxo_acid = "oxo" in right_text
        has_ammonium = "ammonium" in right_text or "nh4" in right_text
        return has_thiol and has_oxo_acid and has_ammonium

    @staticmethod
    def _is_s_adenosylhomocysteine_hydrolysis(reaction: Reaction) -> bool:
        """Detect SAH hydrolase C-S cleavage to homocysteine plus adenosine."""
        left_text = " ".join(
            participant.name or "" for participant in reaction.left_participants
        ).lower()
        right_text = " ".join(
            participant.name or "" for participant in reaction.right_participants
        ).lower()
        return (
            "s-adenosyl-l-homocysteine" in left_text
            and "l-homocysteine" in right_text
            and "adenosine" in right_text
        )
