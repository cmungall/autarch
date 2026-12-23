"""N-methyltransferase activity."""

import re

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import CHEBI_SAH, CHEBI_SAM
from autarch.ontology.caffeine_synthase import CaffeineSynthase
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
    aggregate_explicit_child_supports_evaluation,
)
from autarch.ontology.l_histidine_n_alpha_methyltransferase import (
    LHistidineNAlphaMethyltransferase,
)
from autarch.ontology.nicotinamide_n_methyltransferase import (
    NicotinamideNMethyltransferase,
)
from autarch.ontology.phosphoethanolamine_n_methyltransferase import (
    PhosphoethanolamineNMethyltransferase,
)
from autarch.ontology.protein_lysine_n_methyltransferase_activity import (
    ProteinLysineNMethyltransferaseActivity,
)
from autarch.ontology.reaction import ReactionClass
from autarch.ontology.rs1_benzyl_1234_tetrahydroisoquinoline_n_methyltransferase import (
    RS1Benzyl1234TetrahydroisoquinolineNMethyltransferase,
)
from autarch.ontology.trimethylsulfonium_tetrahydrofolate_n_methyltransferase import (
    TrimethylsulfoniumTetrahydrofolateNMethyltransferase,
)
from autarch.ontology.tyramine_n_methyltransferase import TyramineNMethyltransferase

_N_METHYL_PATTERN = re.compile(r"\bn(?:\([^)]*\)|[,'\-\s]|n)*-?(?:mono|di|tri)?methyl")
_N_METHYL_PRODUCT_ALIASES = (
    "sarcosine",
    "glycine betaine",
    "phosphocholine",
    "choline",
)
CHEBI_HISTIDYL_PROTEIN = "CHEBI:29979"
CHEBI_N_TELE_METHYL_HISTIDYL_PROTEIN = "CHEBI:16367"
CHEBI_METHYLAMINE = "CHEBI:59338"
CHEBI_NH4 = "CHEBI:28938"


class NMethyltransferase(ReactionClass):
    """N-methyltransferase activity."""

    GO_ID = "GO:0008170"
    CHILD_CLASSES = (
        NicotinamideNMethyltransferase,
        PhosphoethanolamineNMethyltransferase,
        TrimethylsulfoniumTetrahydrofolateNMethyltransferase,
        TyramineNMethyltransferase,
        RS1Benzyl1234TetrahydroisoquinolineNMethyltransferase,
        LHistidineNAlphaMethyltransferase,
        CaffeineSynthase,
        ProteinLysineNMethyltransferaseActivity,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return (
            aggregate_explicit_child_supports_evaluation(reaction, cls.CHILD_CLASSES)
            or _has_sam_sah_pair(reaction)
            or _has_methylamine_n_methyl_transfer(reaction)
        )

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "N-methyltransferase",
        )
        if child_result.is_member:
            return child_result

        if _has_sam(reaction.left_participants) and _has_sah(
            reaction.right_participants
        ):
            if _has_new_n_methyl_product(
                reaction.right_participants, reaction.left_participants
            ) or _has_protein_histidine_n_methyl_pair(
                reaction.right_participants, reaction.left_participants
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation="N-methyltransferase: SAM-dependent formation of a new N-methyl product",
                )

        if _has_sam(reaction.right_participants) and _has_sah(
            reaction.left_participants
        ):
            if _has_new_n_methyl_product(
                reaction.left_participants, reaction.right_participants
            ) or _has_protein_histidine_n_methyl_pair(
                reaction.left_participants, reaction.right_participants
            ):
                return ClassificationResult(
                    is_member=True,
                    explanation="N-methyltransferase: SAM-dependent formation of a new N-methyl product (reverse reaction orientation)",
                )

        if _has_directed_methylamine_n_methyl_transfer(
            reaction.left_participants, reaction.right_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="N-methyltransferase: methylamine donates a methyl group to nitrogen while forming ammonium",
            )

        if _has_directed_methylamine_n_methyl_transfer(
            reaction.right_participants, reaction.left_participants
        ):
            return ClassificationResult(
                is_member=True,
                explanation="N-methyltransferase: methylamine donates a methyl group to nitrogen while forming ammonium (reverse reaction orientation)",
            )

        return child_result


def _has_sam_sah_pair(reaction: Reaction) -> bool:
    return (
        _has_sam(reaction.left_participants) and _has_sah(reaction.right_participants)
    ) or (
        _has_sam(reaction.right_participants) and _has_sah(reaction.left_participants)
    )


def _has_sam(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id == CHEBI_SAM
        or "s-adenosyl-l-methionine" in (participant.name or "").lower()
        for participant in participants
    )


def _has_sah(participants: list[Participant]) -> bool:
    return any(
        participant.chebi_id == CHEBI_SAH
        or "s-adenosyl-l-homocysteine" in (participant.name or "").lower()
        for participant in participants
    )


def _has_new_n_methyl_product(
    product_participants: list[Participant],
    substrate_participants: list[Participant],
) -> bool:
    substrate_markers = set(_n_methyl_markers(substrate_participants))
    return any(
        marker not in substrate_markers
        for marker in _n_methyl_markers(product_participants)
    )


def _has_protein_histidine_n_methyl_pair(
    product_participants: list[Participant],
    substrate_participants: list[Participant],
) -> bool:
    """Detect cached protein histidine N(tele)-methylation when names are generic."""
    product_ids = {
        participant.chebi_id
        for participant in product_participants
        if participant.chebi_id
    }
    substrate_ids = {
        participant.chebi_id
        for participant in substrate_participants
        if participant.chebi_id
    }
    return (
        CHEBI_HISTIDYL_PROTEIN in substrate_ids
        and CHEBI_N_TELE_METHYL_HISTIDYL_PROTEIN in product_ids
    )


def _has_methylamine_n_methyl_transfer(reaction: Reaction) -> bool:
    return _has_directed_methylamine_n_methyl_transfer(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_directed_methylamine_n_methyl_transfer(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_directed_methylamine_n_methyl_transfer(
    substrate_participants: list[Participant],
    product_participants: list[Participant],
) -> bool:
    return (
        any(_is_methylamine(participant) for participant in substrate_participants)
        and any(_is_ammonium(participant) for participant in product_participants)
        and _has_new_n_methyl_product(product_participants, substrate_participants)
    )


def _is_methylamine(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id == CHEBI_METHYLAMINE or (
        "methylamine" in name or "methylammonium" in name
    )


def _is_ammonium(participant: Participant) -> bool:
    return (
        participant.chebi_id == CHEBI_NH4
        or "ammonium" in (participant.name or "").lower()
    )


def _n_methyl_markers(participants: list[Participant]) -> list[str]:
    markers: list[str] = []
    for participant in participants:
        name = (participant.name or "").lower().replace("dimethylallyl", "")
        markers.extend(_N_METHYL_PATTERN.findall(name))
        markers.extend(alias for alias in _N_METHYL_PRODUCT_ALIASES if alias in name)
    return markers
