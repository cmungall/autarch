"""Intramolecular lyase (cyclase) reaction classification.

EC 5.5: Intramolecular lyases catalyze reactions where a bond is broken
within a molecule to form a ring (cyclization). Despite the name "lyase",
these are classified as isomerases (EC 5) because they rearrange a single
molecule without net bond cleavage.

Pattern: linear substrate → cyclic product (1→1 transformation)
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_H_PLUS
from autarch.ontology.isomerase import Isomerase


class IntramolecularLyase(Isomerase):
    """intramolecular lyase

    EC 5.5.x.x includes:
    - Muconate cycloisomerase (5.5.1.1): muconate → muconolactone
    - Chorismate mutase (5.5.1.5) - not a true mutase
    - Strictosidine synthase-like cyclases
    - Various cyclization reactions forming lactones, lactams, or carbocycles

    Examples:
    - cis,cis-Muconate = muconolactone
    - Chorismate = prephenate
    """

    GO_ID = "GO:0016872"  # intramolecular lyase activity
    EC_NUMBER_PREFIX = "5.5.-.-"

    SUPPORTED_FAMILY_MARKERS = [
        ("glucose 6-phosphate", "myo-inositol"),
        ("dihydro", "cis,cis-muconate"),
        ("dichloro", "dichloromuconate"),
        ("muconolactone", "cis,cis-muconate"),
        ("pteridine-2,4,6,7-tetrol", "xanthine-8-carboxylate"),
        ("pinene oxide", "dienal"),
        ("geranyl diphosphate", "bornyl diphosphate"),
        ("geranylgeranyl diphosphate", "copalyl diphosphate"),
        ("geranylgeranyl diphosphate", "tuberculosinyl diphosphate"),
        ("geranylgeranyl diphosphate", "kolavenyl diphosphate"),
        ("geranylgeranyl diphosphate", "halima"),
        ("cycloeucalenol", "obtusifoliol"),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an intramolecular lyase (cyclase).

        Strategy:
        1. Must be 1→1 stoichiometry (isomerization/cyclization)
        2. Look for cyclase/cycloisomerase label patterns
        """
        left_core = _core_participants(reaction.left_participants)
        right_core = _core_participants(reaction.right_participants)
        if len(left_core) != 1 or len(right_core) != 1:
            return ClassificationResult(
                is_member=False,
                explanation="Not 1→1 stoichiometry after ignoring protons - not intramolecular lyase",
            )

        reaction_text = _reaction_text(reaction)
        matched_family = next(
            (
                markers
                for markers in self.SUPPORTED_FAMILY_MARKERS
                if all(marker in reaction_text for marker in markers)
            ),
            None,
        )

        if matched_family is not None:
            return ClassificationResult(
                is_member=True,
                explanation="Intramolecular lyase: supported EC 5.5 ring rearrangement",
            )

        return ClassificationResult(
            is_member=False,
            explanation="No supported intramolecular lyase family pattern",
        )


def _core_participants(participants: list[Participant]) -> list[Participant]:
    """Return participants after removing proton spectators."""
    return [
        participant
        for participant in participants
        if participant.chebi_id != CHEBI_H_PLUS
        and (participant.name or "").lower() not in {"h(+)", "hydron", "proton"}
    ]


def _reaction_text(reaction: Reaction) -> str:
    """Return normalized reaction and participant text."""
    parts = [reaction.label or ""]
    parts.extend(participant.name or "" for participant in reaction.left_participants)
    parts.extend(participant.name or "" for participant in reaction.right_participants)
    return " ".join(parts).lower()
