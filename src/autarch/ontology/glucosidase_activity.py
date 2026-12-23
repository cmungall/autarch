"""glucosidase activity.

Catalysis of hydrolysis of a glucosidic bond with release of glucose or
glucose-phosphate products.
"""

from __future__ import annotations

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_ADP, CHEBI_ATP, CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.hydrolase_hydrolyzing_o_glycosyl_compounds import (
    HydrolaseHydrolyzingOGlycosylCompounds,
)
from autarch.ontology.lipid_utils import GLUCOSE_CHEBIS

GLUCOSIDE_SUBSTRATE_MARKERS = (
    "glucoside",
    "glucosyl",
    "glucopyranoside",
    "glucopyranosyl",
    "maltose",
    "sucrose",
    "alpha-d-glc",
    "beta-d-glc",
    "d-glc",
    "gdp-alpha-d-glucose",
)
GLUCOSIDE_DONOR_PATTERN = Chem.MolFromSmarts(
    "O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
)
GLUCOSE_PRODUCT_MARKERS = (
    "d-glucose",
    "alpha-d-glucose",
    "beta-d-glucose",
    "glucopyranose",
    "glucose 6-phosphate",
    "vicianose",
)
NON_GLUCOSE_PRODUCT_MARKERS = (
    "galactose",
    "mannose",
    "rhamnose",
    "fucose",
    "glucuron",
    "glucosamine",
    "glcnac",
)
GLUCOSE_PRODUCT_CHEBIS = GLUCOSE_CHEBIS | {"CHEBI:15444"}
ATP_TRANSPORT_CHEBIS = {CHEBI_ATP, CHEBI_ADP}


class GlucosidaseActivity(HydrolaseHydrolyzingOGlycosylCompounds):
    """glucosidase activity.

    Catalysis of hydrolysis of a glucosidic bond with release of glucose or
    glucose-phosphate products.
    """

    GO_ID = "GO:0015926"

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        parent = super().check_membership_impl(reaction)
        left_core = _core_left(reaction)
        right_core = _core_right(reaction)

        if parent.is_member and not _has_glucosidic_substrate_context(
            reaction,
            left_core,
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No glucosidic substrate context detected",
            )

        if parent.is_member and not _has_released_glucose_product(right_core):
            return ClassificationResult(
                is_member=False,
                explanation="No glucose-like product detected",
            )

        if parent.is_member:
            return ClassificationResult(
                is_member=True,
                explanation="Glucosidase activity: hydrolysis of a glucosidic bond with glucose release",
            )

        if _has_text_supported_glucoside_hydrolysis(
            reaction,
            left_core,
            right_core,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Glucosidase activity: water-dependent glucoside hydrolysis with glucose release",
            )

        return parent


def _participant_text(participant: Participant) -> str:
    """Return normalized text for name-based cache fallbacks."""
    return (participant.name or "").casefold()


def _side_text(participants: list[Participant]) -> str:
    """Return normalized participant names for one side."""
    return " ".join(_participant_text(participant) for participant in participants)


def _core_left(reaction: Reaction) -> list[Participant]:
    """Return substrate-side participants excluding water and hydron."""
    return [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
    ]


def _core_right(reaction: Reaction) -> list[Participant]:
    """Return product-side participants excluding hydron."""
    return [
        participant
        for participant in reaction.right_participants
        if participant.chebi_id != CHEBI_H_PLUS
    ]


def _label_substrate_text(reaction: Reaction) -> str:
    """Return normalized left-hand label text when available."""
    return (reaction.label or "").partition("=")[0].casefold()


def _has_glucosidic_substrate_context(
    reaction: Reaction,
    left_core: list[Participant],
) -> bool:
    """Return True when the substrate side names a glucoside/glucosyl donor."""
    substrate_text = f"{_side_text(left_core)} {_label_substrate_text(reaction)}"
    return any(
        marker in substrate_text for marker in GLUCOSIDE_SUBSTRATE_MARKERS
    ) or any(_has_glucoside_donor_structure(participant) for participant in left_core)


def _has_glucoside_donor_structure(participant: Participant) -> bool:
    """Return True for a glucopyranosyl donor substructure."""
    mol = participant.get_mol()
    if mol is None or GLUCOSIDE_DONOR_PATTERN is None:
        return False
    return mol.HasSubstructMatch(GLUCOSIDE_DONOR_PATTERN, useChirality=True)


def _has_released_glucose_product(participants: list[Participant]) -> bool:
    """Return True for released glucose or glucose-containing glycone products."""
    for participant in participants:
        if participant.chebi_id in GLUCOSE_PRODUCT_CHEBIS:
            return True
        name = _participant_text(participant)
        if any(marker in name for marker in NON_GLUCOSE_PRODUCT_MARKERS):
            continue
        if any(marker in name for marker in GLUCOSE_PRODUCT_MARKERS):
            return True
    return False


def _has_text_supported_glucoside_hydrolysis(
    reaction: Reaction,
    left_core: list[Participant],
    right_core: list[Participant],
) -> bool:
    """Return True for cached glucoside hydrolyses missed structurally."""
    has_water = any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    )
    has_product_fragments = len(right_core) >= 2
    has_atp_transport_context = any(
        participant.chebi_id in ATP_TRANSPORT_CHEBIS
        for participant in reaction.all_participants()
    )
    return bool(
        has_water
        and not has_atp_transport_context
        and has_product_fragments
        and _has_glucosidic_substrate_context(reaction, left_core)
        and _has_released_glucose_product(right_core)
    )
