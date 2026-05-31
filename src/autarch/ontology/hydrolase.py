"""Simplified Hydrolase reaction classification.

Hydrolases break bonds using water: A-B + H2O → A-OH + B-H

History
-------

## 2025-12-22 (v2)

Fixed water detection to support multiple SMILES encodings:
- "O", "[H]O[H]", "[OH2]", "O([H])[H]"
Previously only matched CHEBI_H2O or SMILES "O", missing some valid reactions.

## 2025-12-22 (v1)

Fixed inheritance bug: check_membership_impl() now uses Hydrolase.PATTERNS
explicitly instead of self.PATTERNS. Previously, subclasses calling super()
would incorrectly use their own patterns for the parent check, causing valid
hydrolysis reactions to be rejected.
"""

from typing import ClassVar, Optional

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.reaction import ReactionClass
from autarch.pattern_dsl import var, optional, match_patterns
from autarch.molecules import (
    CHEBI_CO2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NH3,
    CHEBI_NH4,
    h_plus,
    p,
    water,
)

WATER_SMILES = {"O", "[H]O[H]", "[OH2]", "O([H])[H]"}
AMMONIA_LYASE_LEAVING_MARKERS = (
    "chloride",
    "hydrogen sulfide",
    "hydrosulfide",
    "indole",
    "l-cysteine",
    "methanethiol",
    "phenol",
    "phosphate",
    "s-sulfanyl",
    "selenocysteine",
    "sulfate",
    "sulfide",
    "sulfite",
)
KETO_LYASE_PRODUCT_MARKERS = ("2-oxo", "acetaldehyde", "pyruvate")
LYASE_LEAVING_ATOM_SYMBOLS = {"Br", "Cl", "F", "I", "P", "S", "Se"}


class Hydrolase(ReactionClass):
    """hydrolase"""

    GO_ID = "GO:0016787"  # hydrolase activity
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = "3.-.-.-"  # All hydrolases

    # Ultra-simple patterns
    PATTERNS: list[Reaction] = [
        # Basic hydrolysis: substrate + H2O + H+? -> product1 + product2 + H+?
        var("substrate") + p(water) + optional(h_plus)
        >> var("product1") + var("product2") + optional(h_plus),
        var("substrate") + p(water) + optional(h_plus)
        >> var("product1") + var("product2"),
        # Three-product hydrolysis, e.g. substrate cleavage plus a small leaving group.
        var("substrate") + p(water) + optional(h_plus)
        >> var("product1") + var("product2") + var("product3") + optional(h_plus),
        var("substrate") + p(water) + optional(h_plus)
        >> var("product1") + var("product2") + var("product3"),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a hydrolase using ONLY strict pattern matching.

        SIMPLE, DECLARATIVE: Only reactions that match hydrolysis patterns.
        No heuristics - pattern match or nothing.

        NOTE: Previous version had overly broad fallback that caught ATP hydrolases
        and transport reactions. Precision improved by removing this.
        """
        # Must have water as reactant
        # Support multiple SMILES encodings: "O", "[H]O[H]", "[OH2]"
        if not _has_water_reactant(reaction):
            return ClassificationResult(
                is_member=False, explanation="No water reactant - not hydrolysis"
            )

        excluded_context = _excluded_hydrolase_context(reaction)
        if excluded_context is not None:
            return ClassificationResult(
                is_member=False,
                explanation=excluded_context,
            )

        # ONLY pattern matching - no heuristic fallbacks
        # Use Hydrolase.PATTERNS explicitly (not self.PATTERNS) so subclasses
        # calling super() use the parent's generic patterns, not their own specific ones
        match = match_patterns(reaction, Hydrolase.PATTERNS)

        if match and match.matched:
            explanation = "Hydrolase: water-mediated bond cleavage"
            if match.bindings:
                substrate = match.bindings.get("substrate")
                if substrate:
                    explanation += f" of {substrate}"
            return ClassificationResult(is_member=True, explanation=explanation)

        # No pattern match = not hydrolase (removed overly broad fallback)
        return ClassificationResult(
            is_member=False,
            explanation="Pattern doesn't match expected hydrolysis transformation",
        )


def _has_water_reactant(reaction: Reaction) -> bool:
    """Return whether water is an explicit left-side reactant."""
    return any(
        participant.chebi_id == CHEBI_H2O or participant.smiles in WATER_SMILES
        for participant in reaction.left_participants
    )


def _excluded_hydrolase_context(reaction: Reaction) -> str | None:
    """Return an explanation when a water reaction is better treated as nonhydrolytic."""
    if reaction.is_transport_reaction():
        return "Transport reaction - not simple hydrolase chemistry"

    product_text = _side_text(reaction.right_participants)
    if _is_ammonia_lyase_like(reaction, product_text):
        return "Ammonia-lyase-style elimination, not hydrolase"
    if _is_decarboxylating_hydration_like(reaction, product_text):
        return "Decarboxylating hydration/lyase context, not hydrolase"
    if _is_pyruvate_forming_aldol_like(reaction, product_text):
        return "Pyruvate-forming aldol/lyase context, not hydrolase"
    return None


def _is_ammonia_lyase_like(reaction: Reaction, product_text: str) -> bool:
    """Detect amino-acid lyase-style water reactions that release ammonium."""
    if not _has_participant_id(reaction.right_participants, {CHEBI_NH3, CHEBI_NH4}):
        return False
    if not any(marker in product_text for marker in KETO_LYASE_PRODUCT_MARKERS):
        return False
    has_leaving_product = any(
        _is_structural_lyase_leaving_product(participant)
        for participant in reaction.right_participants
    )
    return has_leaving_product or _ammonium_count(reaction) > 1


def _is_decarboxylating_hydration_like(reaction: Reaction, product_text: str) -> bool:
    """Detect pyruvate plus CO2 lyase rows that happen to include water."""
    return "pyruvate" in product_text and (
        _has_participant_id(reaction.right_participants, {CHEBI_CO2})
        or "carbon dioxide" in product_text
        or "co2" in product_text
    )


def _is_pyruvate_forming_aldol_like(reaction: Reaction, product_text: str) -> bool:
    """Detect aldol/lyase rows that split a substrate to pyruvate plus aldehyde."""
    if "pyruvate" not in product_text:
        return False
    return any(
        "aldehyde" in _participant_name(participant)
        or "formyl" in _participant_name(participant)
        for participant in reaction.right_participants
    )


def _is_structural_lyase_leaving_product(participant: Participant) -> bool:
    """Return whether an extra product looks like an eliminated lyase fragment."""
    if _is_keto_or_small_lyase_product(participant):
        return False

    name = _participant_name(participant)
    if any(marker in name for marker in AMMONIA_LYASE_LEAVING_MARKERS):
        return True
    if _has_atom_symbol(participant, LYASE_LEAVING_ATOM_SYMBOLS):
        return True
    return _has_aromatic_atom(participant)


def _is_keto_or_small_lyase_product(participant: Participant) -> bool:
    """Return whether a product is the keto/ammonium part rather than a leaving fragment."""
    name = _participant_name(participant)
    return participant.chebi_id in {
        CHEBI_CO2,
        CHEBI_H_PLUS,
        CHEBI_NH3,
        CHEBI_NH4,
    } or any(marker in name for marker in KETO_LYASE_PRODUCT_MARKERS)


def _has_atom_symbol(participant: Participant, atom_symbols: set[str]) -> bool:
    """Return whether a participant contains one of the requested atom symbols."""
    mol = participant.get_mol()
    if mol is None:
        return False
    return any(atom.GetSymbol() in atom_symbols for atom in mol.GetAtoms())


def _has_aromatic_atom(participant: Participant) -> bool:
    """Return whether a participant has aromatic character."""
    mol = participant.get_mol()
    if mol is None:
        return False
    return any(atom.GetIsAromatic() for atom in mol.GetAtoms())


def _ammonium_count(reaction: Reaction) -> int:
    """Count right-side ammonia/ammonium stoichiometry."""
    return sum(
        max(participant.count, 1)
        for participant in reaction.right_participants
        if participant.chebi_id in {CHEBI_NH3, CHEBI_NH4}
    )


def _has_participant_id(participants: list[Participant], chebi_ids: set[str]) -> bool:
    """Return whether a participant side contains any ChEBI ID."""
    return any(participant.chebi_id in chebi_ids for participant in participants)


def _side_text(participants: list[Participant]) -> str:
    """Concatenate participant names for coarse reaction-context guards."""
    return " + ".join((participant.name or "").lower() for participant in participants)


def _participant_name(participant: Participant) -> str:
    """Return a normalized participant name."""
    return (participant.name or "").lower()
