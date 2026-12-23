"""Aldolase reaction classification using pattern DSL.

Aldolases are lyases that perform aldol additions and cleavages.
EC 4.1.2.x classification.

History
-------

## 2025-12-22

Fixed false positives by removing overly permissive fragmentation/condensation
check. Previously any lyase with more products than reactants (or vice versa)
would be classified as aldolase. Now requires known aldolase ChEBI IDs or
carbonyl chemistry evidence.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.moiety import Moiety
from autarch.ontology.lyase import Lyase
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_CDP,
    CHEBI_CTP,
    CHEBI_CO2,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_O2,
    CHEBI_SAH,
    CHEBI_SAM,
    CHEBI_UDP,
    CHEBI_UTP,
)

CHEBI_FORMALDEHYDE = "CHEBI:16842"

_IGNORED_FRAGMENT_CHEBIS = {
    CHEBI_CO2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
}

_ALDEHYDE_NAME_MARKERS = (
    "aldehyde",
    "propanal",
    "butanal",
    "pentanal",
    "hexanal",
    "benzaldehyde",
    "formyl",
    "glyoxal",
    "glycolaldehyde",
    "lactaldehyde",
)


class AldehydeLyase(Lyase):
    """aldehyde-lyase

    Examples:
    - Fructose-1,6-bisphosphate aldolase: F1,6BP ⇌ DHAP + G3P
    - Fructose-bisphosphate aldolase: F1,6BP ⇌ dihydroxyacetone-P + glyceraldehyde-3-P
    - Aldol condensation: acetaldehyde + acetaldehyde → aldol
    - Threonine aldolase: threonine → glycine + acetaldehyde
    """

    GO_ID = "GO:0016832"  # aldehyde-lyase activity
    EC_NUMBER_PREFIX = "4.1.2.-"  # Aldehyde-lyases

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an aldolase using pattern matching.

        Strategy:
        1. Reject redox chemistry.
        2. Look for one carbon scaffold splitting into multiple carbon fragments
           (or the reverse).
        3. Require an aldehyde-bearing fragment on the multi-fragment side.
        """
        parent_result = super().check_membership_impl(reaction)

        if _has_excluded_cofactor_context(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Cofactor-coupled reaction - not aldolase",
            )

        if _has_carbon_dioxide(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Decarboxylation - not aldehyde-lyase chemistry",
            )

        if _has_phosphoenolpyruvate(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="PEP-dependent transfer reaction - not aldehyde-lyase chemistry",
            )

        if _has_phosphate_release_condensation(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Phosphate-releasing transfer reaction - not aldehyde-lyase chemistry",
            )

        if _has_water_reactant_amine_product_split(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Hydrolytic amine product split - not aldehyde-lyase chemistry",
            )

        if _has_unanchored_hydrolytic_acetaldehyde_split(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Hydrolytic acetaldehyde release without lyase anchor",
            )

        if _has_oxo_acid_lyase_product_pair(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Oxo-acid lyase product pair - not aldehyde-lyase chemistry",
            )

        split_direction = _aldehyde_lyase_direction(
            reaction.left_participants,
            reaction.right_participants,
        )
        if split_direction is None:
            if not parent_result.is_member:
                return ClassificationResult(
                    is_member=False,
                    explanation=f"Not a lyase: {parent_result.explanation}",
                )
            return ClassificationResult(
                is_member=False,
                explanation="No aldehyde-bearing carbon-fragment split detected",
            )

        explanation = "Aldolase: aldol cleavage/condensation"
        if split_direction == "cleavage":
            explanation += " [cleavage direction]"
        elif split_direction == "condensation":
            explanation += " [condensation direction]"

        return ClassificationResult(is_member=True, explanation=explanation)


def _has_excluded_cofactor_context(reaction: Reaction) -> bool:
    """Return True when common cofactors indicate another enzyme family."""
    excluded_participants = {
        CHEBI_ADP,
        CHEBI_AMP,
        CHEBI_ATP,
        CHEBI_CDP,
        CHEBI_CTP,
        CHEBI_GDP,
        CHEBI_GTP,
        CHEBI_H2O2,
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
        CHEBI_O2,
        CHEBI_SAH,
        CHEBI_SAM,
        CHEBI_UDP,
        CHEBI_UTP,
    }
    return any(
        participant.chebi_id in excluded_participants
        for participant in reaction.left_participants + reaction.right_participants
    )


def _has_carbon_dioxide(reaction: Reaction) -> bool:
    """Return True when carbon dioxide participates."""
    return any(
        participant.chebi_id == CHEBI_CO2
        for participant in reaction.left_participants + reaction.right_participants
    )


def _has_phosphoenolpyruvate(reaction: Reaction) -> bool:
    """Return True for PEP-dependent transfer reactions."""
    return any(
        participant.chebi_id in {"CHEBI:18021", "CHEBI:58702"}
        or any(
            marker in (participant.name or "").lower()
            for marker in ("phosphoenolpyruvate", "phosphonatoenolpyruvate")
        )
        for participant in reaction.left_participants + reaction.right_participants
    )


def _has_phosphate_release_condensation(reaction: Reaction) -> bool:
    """Return True for aldehyde-consuming transferases that release phosphate."""
    return (
        _fragment_count(_carbon_fragments(reaction.left_participants)) >= 2
        and _fragment_count(_carbon_fragments(reaction.right_participants)) == 1
        and any(
            _is_inorganic_phosphate(participant)
            for participant in reaction.right_participants
        )
    )


def _has_water_reactant_amine_product_split(reaction: Reaction) -> bool:
    """Return True for hydrolytic splits that release amines beside aldehydes."""
    if not any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    ):
        return False

    right_core = _carbon_fragments(reaction.right_participants)
    carbonyl_fragments = [
        participant
        for participant in right_core
        if _is_aldehyde_like(participant) or _is_ketone_like(participant)
    ]
    if not carbonyl_fragments:
        return False

    carbonyl_ids = {id(participant) for participant in carbonyl_fragments}
    return any(
        id(participant) not in carbonyl_ids
        and "N" in _elements(participant)
        and not participant.is_carboxylic_acid()
        and not participant.is_thioester()
        and "P" not in _elements(participant)
        for participant in right_core
    )


def _has_unanchored_hydrolytic_acetaldehyde_split(reaction: Reaction) -> bool:
    """Return True for water-driven acetaldehyde release lacking a lyase anchor."""
    if not any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    ):
        return False

    right_core = _carbon_fragments(reaction.right_participants)
    if not any(_is_acetaldehyde(participant) for participant in right_core):
        return False

    if any(
        _is_pyruvate(participant)
        or participant.is_thioester()
        or _is_cyanide_or_nitrile(participant)
        for participant in right_core
    ):
        return False

    return not any(
        _is_inorganic_phosphate(participant)
        for participant in reaction.right_participants
    )


def _has_oxo_acid_lyase_product_pair(reaction: Reaction) -> bool:
    """Return True for pyruvate pairs that belong to oxo-acid lyases."""
    for side in (reaction.left_participants, reaction.right_participants):
        core = _carbon_fragments(side)
        has_pyruvate = any(_is_pyruvate(participant) for participant in core)
        if not has_pyruvate:
            continue

        if any(_is_acetaldehyde(participant) for participant in core):
            return True
        if any(
            _is_aldehyde_like(participant) and "N" in _elements(participant)
            for participant in core
        ):
            return True
    return False


def _aldehyde_lyase_direction(
    left_participants: list[Participant],
    right_participants: list[Participant],
) -> str | None:
    """Return the aldehyde-lyase direction when a structural split is present."""
    left_core = _carbon_fragments(left_participants)
    right_core = _carbon_fragments(right_participants)

    if _is_aldehyde_fragment_split(left_core, right_core, "cleavage"):
        return "cleavage"
    if _is_aldehyde_fragment_split(right_core, left_core, "condensation"):
        return "condensation"
    return None


def _is_aldehyde_fragment_split(
    single_side: list[Participant],
    fragment_side: list[Participant],
    direction: str,
) -> bool:
    """Return True for one carbon scaffold becoming aldehyde-bearing fragments."""
    if _fragment_count(single_side) != 1 or _fragment_count(fragment_side) < 2:
        return False

    aldehyde_fragments = [
        participant for participant in fragment_side if _is_aldehyde_like(participant)
    ]
    ketone_fragments = [
        participant for participant in fragment_side if _is_ketone_like(participant)
    ]

    if aldehyde_fragments:
        carbonyl_fragments = aldehyde_fragments
    elif ketone_fragments and any(
        _is_cyanide_or_nitrile(participant) for participant in fragment_side
    ):
        carbonyl_fragments = ketone_fragments
    else:
        return False

    n_oxide_formaldehyde = _has_n_oxide_context(single_side) and any(
        _is_formaldehyde(participant) for participant in aldehyde_fragments
    )

    if n_oxide_formaldehyde:
        return True

    if _has_simple_amine_fragment(fragment_side, carbonyl_fragments):
        return False

    if any(_is_formaldehyde(participant) for participant in aldehyde_fragments):
        if any(_has_sulfur(participant) for participant in single_side + fragment_side):
            return False

    if _has_non_thioester_sulfur(single_side + fragment_side):
        return False

    if direction == "condensation" and _has_noncarboxylate_amine_partner(
        fragment_side, carbonyl_fragments
    ):
        return False

    return True


def _carbon_fragments(participants: list[Participant]) -> list[Participant]:
    """Return carbon-containing participants, ignoring small inorganic fragments."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in _IGNORED_FRAGMENT_CHEBIS
        and _carbon_count(participant) > 0
    ]


def _fragment_count(participants: list[Participant]) -> int:
    """Count carbon fragments, honoring explicit repeated participants."""
    return sum(max(participant.count, 1) for participant in participants)


def _is_aldehyde_like(participant: Participant) -> bool:
    """Return True for aldehyde/formyl fragments by structure or stable name."""
    if (
        _is_formate_like(participant)
        or _is_glyoxylate_like(participant)
        or _is_formamide_like(participant)
        or _is_dehydro_uronate_like(participant)
    ):
        return False

    if participant.smiles and participant.has_moiety(Moiety.ALDEHYDE):
        return True

    name = (participant.name or "").lower()
    return (
        any(marker in name for marker in _ALDEHYDE_NAME_MARKERS)
        or "arabinose" in name
        or "arabinopyranose" in name
    )


def _is_ketone_like(participant: Participant) -> bool:
    """Return True for ketone fragments in cyanohydrin lyase reactions."""
    if participant.smiles and participant.has_moiety(Moiety.KETONE):
        return True

    name = (participant.name or "").lower()
    return "ketone" in name or name.endswith("-one")


def _is_formaldehyde(participant: Participant) -> bool:
    """Return True for formaldehyde."""
    name = (participant.name or "").lower()
    return (
        participant.chebi_id == CHEBI_FORMALDEHYDE
        or "formaldehyde" in name
        or (_carbon_count(participant) == 1 and _is_aldehyde_like(participant))
    )


def _has_simple_amine_fragment(
    fragment_side: list[Participant],
    carbonyl_fragments: list[Participant],
) -> bool:
    """Return True when the non-aldehyde split partner is a simple amine."""
    carbonyl_ids = {id(participant) for participant in carbonyl_fragments}
    return any(
        id(participant) not in carbonyl_ids and _is_simple_amine(participant)
        for participant in fragment_side
    )


def _has_noncarboxylate_amine_partner(
    fragment_side: list[Participant],
    carbonyl_fragments: list[Participant],
) -> bool:
    """Return True for amine-bearing non-carbonyl partners outside amino acids."""
    carbonyl_ids = {id(participant) for participant in carbonyl_fragments}
    return any(
        id(participant) not in carbonyl_ids
        and "N" in _elements(participant)
        and "indole" not in (participant.name or "").lower()
        and not _is_cyanide_or_nitrile(participant)
        and not participant.is_carboxylic_acid()
        and not participant.is_thioester()
        for participant in fragment_side
    )


def _has_n_oxide_context(participants: list[Participant]) -> bool:
    """Return True for N-oxide substrates that release formaldehyde."""
    return any(_is_n_oxide(participant) for participant in participants)


def _is_n_oxide(participant: Participant) -> bool:
    """Return True for simple N-oxide participants."""
    name = (participant.name or "").lower()
    return "n-oxide" in name or (
        participant.smiles is not None
        and "[N+]" in participant.smiles
        and "[O-]" in participant.smiles
    )


def _is_simple_amine(participant: Participant) -> bool:
    """Return True for amine fragments without oxygen, sulfur, or phosphorus."""
    if _is_cyanide_or_nitrile(participant):
        return False

    name = (participant.name or "").lower()
    if not any(marker in name for marker in ("amine", "aminium", "ammonium")):
        return False

    elements = _elements(participant)
    return (
        "N" in elements
        and "O" not in elements
        and "S" not in elements
        and "P" not in elements
    )


def _has_sulfur(participant: Participant) -> bool:
    """Return True when the participant contains sulfur."""
    return "S" in _elements(participant)


def _has_non_thioester_sulfur(participants: list[Participant]) -> bool:
    """Return True when sulfur appears outside acyl-thioester participants."""
    return any(
        _has_sulfur(participant) and not participant.is_thioester()
        for participant in participants
    )


def _is_cyanide_or_nitrile(participant: Participant) -> bool:
    """Return True for cyanide/nitrile fragments in cyanohydrin lyases."""
    name = (participant.name or "").lower()
    return (
        "cyanide" in name
        or "nitrile" in name
        or (participant.smiles is not None and "#N" in participant.smiles)
    )


def _is_inorganic_phosphate(participant: Participant) -> bool:
    """Return True for inorganic phosphate/polyphosphate participants."""
    return _carbon_count(participant) == 0 and "P" in _elements(participant)


def _is_pyruvate(participant: Participant) -> bool:
    """Return True for pyruvate participants."""
    return (
        participant.chebi_id == "CHEBI:15361"
        or (participant.name or "").lower() == "pyruvate"
    )


def _is_acetaldehyde(participant: Participant) -> bool:
    """Return True for acetaldehyde participants."""
    return (
        participant.chebi_id == "CHEBI:15343"
        or "acetaldehyde" in (participant.name or "").lower()
    )


def _is_formate_like(participant: Participant) -> bool:
    """Return True for formate/formic acid/formyl hydrolysis fragments."""
    name = (participant.name or "").lower()
    return participant.chebi_id == "CHEBI:15740" or name in {
        "formate",
        "formic acid",
        "methanoate",
    }


def _is_glyoxylate_like(participant: Participant) -> bool:
    """Return True for glyoxylate, which belongs to oxo-acid lyase branches."""
    name = (participant.name or "").lower()
    return (
        participant.chebi_id in {"CHEBI:36655", "CHEBI:16891"} or "glyoxylate" in name
    )


def _is_formamide_like(participant: Participant) -> bool:
    """Return True for formamide/formimidoyl fragments."""
    name = (participant.name or "").lower()
    return "formamide" in name or "formimidoyl" in name


def _is_dehydro_uronate_like(participant: Participant) -> bool:
    """Return True for unsaturated uronate lyase products."""
    name = (participant.name or "").lower()
    return "dehydro" in name and ("glucuronate" in name or "galacturonate" in name)


def _carbon_count(participant: Participant) -> int:
    """Return the number of carbon atoms in a participant."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetSymbol() == "C")


def _elements(participant: Participant) -> set[str]:
    """Return heavy-atom element symbols for a participant."""
    mol = participant.get_mol()
    if mol is None:
        return set()
    return {atom.GetSymbol() for atom in mol.GetAtoms()}
