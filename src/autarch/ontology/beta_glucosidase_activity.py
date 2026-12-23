"""beta-glucosidase activity."""

from typing import ClassVar, Optional

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.glucosidase_activity import GlucosidaseActivity
from autarch.ontology.hydrolase import Hydrolase
from autarch.ontology.hydrolase_hydrolyzing_o_glycosyl_compounds import (
    HydrolaseHydrolyzingOGlycosylCompounds,
)

BETA_D_GLUCOSIDE_PATTERN = Chem.MolFromSmarts(
    "O[C@@H]1O[C@H](CO)[C@@H](O)[C@H](O)[C@H]1O"
)
TEXT_BETA_GLUCOSE_SUBSTRATE_MARKERS = (
    "beta-d-glucoside",
    "beta-d-glucosyl",
    "beta-d-glucopyranoside",
)
TEXT_BETA_GLUCOSE_PRODUCT_MARKERS = (
    "d-glucose",
    "beta-d-glucose",
    "glucopyranose",
    "vicianose",
)
GLUCOPYRANOSYL_ESTER_MARKER = "d-glucopyranosyl ester"
GLUCURONIDE_MARKERS = ("glucuronide", "glucuronosyl", "glucuronate")


def _participant_text(participant: Participant) -> str:
    """Return normalized participant text for cache-label fallbacks."""
    return (participant.name or "").casefold()


def _side_text(participants: list[Participant]) -> str:
    """Return normalized names for one reaction side."""
    return " ".join(_participant_text(participant) for participant in participants)


def _has_beta_d_glucoside_structure(participant: Participant) -> bool:
    """Return True for a beta-D-glucopyranoside-like substructure."""
    mol = participant.get_mol()
    if mol is None or BETA_D_GLUCOSIDE_PATTERN is None:
        return False
    return mol.HasSubstructMatch(BETA_D_GLUCOSIDE_PATTERN, useChirality=True)


def _has_beta_glucose_product(participants: list[Participant]) -> bool:
    """Return True when products expose a released glucose-like glycone name."""
    return any(
        any(
            marker in _participant_text(participant)
            for marker in TEXT_BETA_GLUCOSE_PRODUCT_MARKERS
        )
        for participant in participants
    )


def _has_glucuronide_context(reaction: Reaction) -> bool:
    """Return True for glucuronide/glucuronate hydrolysis contexts."""
    text = " ".join(
        [reaction.label.casefold()]
        + [_participant_text(participant) for participant in reaction.all_participants()]
    )
    return any(marker in text for marker in GLUCURONIDE_MARKERS)


class BetaGlucosidaseActivity(GlucosidaseActivity):
    """beta-glucosidase activity."""

    GO_ID = "GO:0008422"
    EC_NUMBER_PREFIX: ClassVar[Optional[str]] = None

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        hydrolase = Hydrolase.check_membership_impl(self, reaction)
        if not hydrolase.is_member:
            return hydrolase

        if _has_glucuronide_context(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Glucuronide hydrolysis is beta-glucuronidase rather than beta-glucosidase",
            )

        left_core = [
            participant
            for participant in reaction.left_participants
            if participant.chebi_id not in {CHEBI_H2O, CHEBI_H_PLUS}
        ]
        right_core = [
            participant
            for participant in reaction.right_participants
            if participant.chebi_id != CHEBI_H_PLUS
        ]

        label_substrate_text = reaction.label.partition("=")[0].casefold()
        if not self._has_beta_glucoside_substrate(
            left_core,
            right_core,
            label_substrate_text,
        ):
            return ClassificationResult(
                is_member=False,
                explanation="No beta-D-glucosidic substrate detected",
            )

        if not _has_beta_glucose_product(right_core):
            return ClassificationResult(
                is_member=False,
                explanation="No sugar-like beta-glucoside hydrolysis product detected",
            )

        organic_products = [
            participant
            for participant in right_core
            if HydrolaseHydrolyzingOGlycosylCompounds._is_organic_product(
                participant
            )
        ]
        if len(organic_products) < 2:
            return ClassificationResult(
                is_member=False,
                explanation="Beta-glucosidase hydrolysis should yield two organic product fragments",
            )

        return ClassificationResult(
            is_member=True,
            explanation="Beta-glucosidase activity: hydrolysis of a beta-D-glucosidic substrate",
        )

    @staticmethod
    def _has_beta_glucoside_substrate(
        left_core: list[Participant],
        right_core: list[Participant],
        label_substrate_text: str,
    ) -> bool:
        """Return True when the substrate side exposes beta-D-glucoside context."""
        if any(
            _has_beta_d_glucoside_structure(participant)
            for participant in left_core
        ):
            return True

        substrate_text = f"{_side_text(left_core)} {label_substrate_text}"
        if any(
            marker in substrate_text for marker in TEXT_BETA_GLUCOSE_SUBSTRATE_MARKERS
        ):
            return True

        return (
            GLUCOPYRANOSYL_ESTER_MARKER in substrate_text
            and _has_beta_glucose_product(right_core)
        )
