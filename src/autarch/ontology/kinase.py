"""Simplified Kinase reaction classification using pattern DSL.

Kinases transfer phosphate groups from ATP/GTP to substrates.
Uses ultra-simple pattern matching.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.carbohydrate_kinase_activity import CarbohydrateKinaseActivity
from autarch.ontology.lipid_utils import phosphate_count
from autarch.ontology.reaction import ReactionClass
from autarch.ontology.nucleobase_containing_compound_kinase import (
    NucleobaseContainingCompoundKinase,
)
from autarch.ontology.protein_kinase_activity import ProteinKinaseActivity
from autarch.pattern_dsl import var, optional, match_patterns
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_GDP,
    CHEBI_GTP,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_PHOSPHATE,
    adp,
    atp,
    gdp,
    gtp,
    h_plus,
    p,
)

CHEBI_RHEA_PHOSPHATE = "CHEBI:16838"
FREE_PHOSPHATE_IDS = {CHEBI_PHOSPHATE, CHEBI_RHEA_PHOSPHATE, "CHEBI:18367"}
NUCLEOTIDE_IDS = {CHEBI_ATP, CHEBI_ADP, CHEBI_AMP, CHEBI_GTP, CHEBI_GDP}
ORGANIC_PHOSPHODONOR_BYPRODUCT_PAIRS = (
    (
        {"CHEBI:58702"},  # phosphoenolpyruvate
        {"CHEBI:15361"},  # pyruvate
    ),
    (
        {"CHEBI:58601", "CHEBI:57629"},  # alpha-D- and D-glucose 1-phosphate
        {"CHEBI:4167"},  # D-glucopyranose
    ),
    (
        {"CHEBI:57597"},  # sn-glycerol 3-phosphate
        {"CHEBI:17522"},  # glycerol
    ),
    (
        {"CHEBI:57604"},  # 3-phosphonato-D-glyceroyl phosphate
        {"CHEBI:58272"},  # 3-phosphonato-D-glycerate
    ),
)


class Kinase(ReactionClass):
    """kinase

    Core patterns:
    - ATP + substrate → ADP + phospho-substrate
    - GTP + substrate → GDP + phospho-substrate
    """

    GO_ID = "GO:0016301"  # kinase activity
    EC_NUMBER_PREFIX = "2.7.-.-"  # EC 2.7 = Transferases transferring phosphorus-containing groups (kinases)
    CHILD_CLASSES = (
        ProteinKinaseActivity,
        NucleobaseContainingCompoundKinase,
        CarbohydrateKinaseActivity,
    )

    # Simple, declarative kinase patterns
    # ATP/GTP + substrate → ADP/GDP + phosphorylated product (+ optional H+)

    PATTERNS: list[Reaction] = [
        # ATP-based phosphorylation
        p(atp) + var("substrate") + optional(p(h_plus))
        >> p(adp) + var("product") + optional(p(h_plus)),
        # GTP-based phosphorylation
        p(gtp) + var("substrate") + optional(p(h_plus))
        >> p(gdp) + var("product") + optional(p(h_plus)),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a kinase.

        Ultra-simple:
        1. Not a transport reaction
        2. Matches kinase pattern (ATP→ADP or GTP→GDP with substrate)
        """
        # Exclude transport reactions (ATPases that move molecules across membranes)
        if reaction.is_transport_reaction():
            return ClassificationResult(
                is_member=False,
                explanation="Transport reaction (ATPase/translocase) - not kinase",
            )
        if _is_nucleotide_hydrolysis(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Nucleotide hydrolysis releases free phosphate - not kinase",
            )

        if not _has_repeated_substantive_participants(reaction):
            for child_cls in self.CHILD_CLASSES:
                child_result = child_cls().check_membership(reaction)
                if child_result.is_member:
                    return ClassificationResult(
                        is_member=True,
                        explanation=(
                            "Kinase: phosphoryl transfer matched "
                            f"{child_cls.__name__}; {child_result.explanation}"
                        ),
                    )

        # Pattern match for kinase reactions
        # Use strict matching - pattern should be closed (no extra participants)
        match = match_patterns(reaction, self.PATTERNS, strict=True)

        if match and match.matched:
            # Build explanation based on which pattern matched
            if "atp" in str(match.pattern).lower():
                explanation = "Kinase: ATP → ADP phosphoryl transfer"
            elif "gtp" in str(match.pattern).lower():
                explanation = "Kinase: GTP → GDP phosphoryl transfer"
            else:
                explanation = "Kinase: phosphoryl transfer"

            return ClassificationResult(is_member=True, explanation=explanation)

        if _has_recognized_donor_phosphoryl_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Kinase: recognized phosphodonor phosphoryl transfer",
            )

        return ClassificationResult(
            is_member=False, explanation="No kinase pattern found"
        )


def _is_nucleotide_hydrolysis(reaction: Reaction) -> bool:
    left_ids = _participant_ids(reaction.left_participants)
    right_ids = _participant_ids(reaction.right_participants)
    has_ntp_to_ndp = (
        CHEBI_ATP in left_ids
        and CHEBI_ADP in right_ids
        or CHEBI_GTP in left_ids
        and CHEBI_GDP in right_ids
    )
    if not has_ntp_to_ndp:
        return False

    has_water_substrate = any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    )
    if not has_water_substrate:
        return False

    left_substantive = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id not in {CHEBI_ATP, CHEBI_GTP, CHEBI_H2O, CHEBI_H_PLUS}
    ]
    return not left_substantive and any(
        _is_free_phosphate(participant) for participant in reaction.right_participants
    )


def _is_free_phosphate(participant: Participant) -> bool:
    return participant.chebi_id in FREE_PHOSPHATE_IDS or (
        participant.name or ""
    ).lower() in {
        "phosphate",
        "polyphosphate",
    }


def _has_recognized_donor_phosphoryl_transfer(reaction: Reaction) -> bool:
    """Match conservative kinase transfers beyond the strict ATP/GTP DSL.

    This intentionally stays narrower than generic phosphate gain/loss: a
    recognized donor/byproduct pair must be present, and after removing small
    cofactors there must be one acceptor becoming one phosphorylated product.
    """
    phosphodonor_excluded_ids = _recognized_phosphodonor_excluded_ids(reaction)
    if phosphodonor_excluded_ids is None:
        return False

    if _has_self_transfer_from_organic_phosphodonor(reaction, phosphodonor_excluded_ids):
        return True

    excluded_ids = {
        CHEBI_H2O,
        CHEBI_H_PLUS,
        CHEBI_DIPHOSPHATE,
        *NUCLEOTIDE_IDS,
        *phosphodonor_excluded_ids,
    }
    left_core = _core_participants(reaction.left_participants, excluded_ids)
    right_core = _core_participants(reaction.right_participants, excluded_ids)
    if len(left_core) != 1 or len(right_core) != 1:
        return False

    return (
        _phosphate_like_count(right_core[0])
        == _phosphate_like_count(left_core[0]) + 1
    )


def _recognized_phosphodonor_excluded_ids(reaction: Reaction) -> set[str] | None:
    left_ids = _participant_ids(reaction.left_participants)
    right_ids = _participant_ids(reaction.right_participants)

    if CHEBI_ATP in left_ids and CHEBI_ADP in right_ids:
        return set()
    if CHEBI_GTP in left_ids and CHEBI_GDP in right_ids:
        return set()
    if CHEBI_ADP in left_ids and CHEBI_AMP in right_ids:
        return set()
    if (
        CHEBI_ATP in left_ids
        and CHEBI_AMP in right_ids
        and any(_is_free_phosphate(participant) for participant in reaction.right_participants)
    ):
        return set()
    if CHEBI_DIPHOSPHATE in left_ids and any(
        _is_free_phosphate(participant) for participant in reaction.right_participants
    ):
        return set()

    for donor_ids, byproduct_ids in ORGANIC_PHOSPHODONOR_BYPRODUCT_PAIRS:
        if left_ids & donor_ids and right_ids & byproduct_ids:
            return donor_ids | byproduct_ids

    return None


def _has_self_transfer_from_organic_phosphodonor(
    reaction: Reaction,
    phosphodonor_excluded_ids: set[str],
) -> bool:
    """Detect two donor molecules where one phosphorylates the other."""
    if not phosphodonor_excluded_ids:
        return False

    donor_participants = [
        participant
        for participant in reaction.left_participants
        if participant.chebi_id in phosphodonor_excluded_ids
    ]
    byproduct_participants = [
        participant
        for participant in reaction.right_participants
        if participant.chebi_id in phosphodonor_excluded_ids
    ]
    if len(donor_participants) != 2 or len(byproduct_participants) != 1:
        return False

    excluded_ids = {CHEBI_H_PLUS, *phosphodonor_excluded_ids}
    right_core = _core_participants(reaction.right_participants, excluded_ids)
    if len(right_core) != 1:
        return False

    donor_phosphates = _phosphate_like_count(donor_participants[0])
    return _phosphate_like_count(right_core[0]) == donor_phosphates + 1


def _core_participants(
    participants: list[Participant], excluded_ids: set[str]
) -> list[Participant]:
    return [
        participant
        for participant in participants
        if participant.chebi_id not in excluded_ids and not _is_free_phosphate(participant)
    ]


def _phosphate_like_count(participant: Participant) -> int:
    count = phosphate_count(participant)
    if count:
        return count

    name = (participant.name or "").lower()
    for marker, marker_count in (
        ("tetraphosph", 4),
        ("triphosph", 3),
        ("bisphosph", 2),
        ("diphosph", 2),
    ):
        if marker in name:
            return marker_count

    if any(
        marker in name
        for marker in ("phospho", "phosphoramidate", "phosphonato", "phosphate")
    ):
        return 1
    return 0


def _participant_ids(participants: list[Participant]) -> set[str]:
    return {
        participant.chebi_id for participant in participants if participant.chebi_id
    }


def _has_repeated_substantive_participants(reaction: Reaction) -> bool:
    participant_ids = [
        participant.chebi_id
        for participant in reaction.left_participants + reaction.right_participants
        if participant.chebi_id and participant.chebi_id != CHEBI_H_PLUS
    ]
    return len(participant_ids) != len(set(participant_ids))
