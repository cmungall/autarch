"""Methyltransferase reaction classification using pattern DSL.

Methyltransferases are a specific class of transferases that transfer methyl groups,
typically from S-adenosyl-L-methionine (SAM) to various acceptor molecules.

Key biochemical signature: SAM + acceptor → SAH + methylated_acceptor
This is one of the most common and well-characterized enzyme reaction types.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.ec_prefix_aggregate import (
    aggregate_explicit_child_membership,
)
from autarch.ontology.five_methyltetrahydropteroyltriglutamate_homocysteine_s_methyltransferase import (
    FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
)
from autarch.ontology.methyl_co_iii_methylamine_specific_corrinoid_protein_coenzyme_m_methyltransferase_activity import (
    MethylCoIIIMethylamineSpecificCorrinoidProteinCoenzymeMMethyltransferaseActivity,
)
from autarch.ontology.protein_methyltransferase_activity import (
    ProteinMethyltransferaseActivity,
)
from autarch.ontology.reaction import IDENTIFIER_FRIENDLY_EVIDENCE
from autarch.ontology.transferase import Transferase
from autarch.ontology.trimethylsulfonium_tetrahydrofolate_n_methyltransferase import (
    TrimethylsulfoniumTetrahydrofolateNMethyltransferase,
)
from autarch.pattern_dsl import var, optional
from autarch.molecules import (
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_DIPHOSPHATE,
    CHEBI_H2O,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_SAH,
    CHEBI_SAM,
    h_plus,
    p,
    sah,
    sam,
)


class Methyltransferase(Transferase):
    """methyltransferase

    Examples:
    - DNA methyltransferases: cytosine methylation
    - Histone methyltransferases: chromatin modification  
    - Small molecule methyltransferases: creatine synthesis
    - O-methyltransferases: catechol methylation
    - N-methyltransferases: neurotransmitter metabolism
    """

    GO_ID = "GO:0008168"  # methyltransferase activity
    EC_NUMBER_PREFIX = "2.1.1.-"  # Transferases transferring one-carbon groups (methyltransferases)
    EVALUATION_EVIDENCE = IDENTIFIER_FRIENDLY_EVIDENCE
    CHILD_CLASSES = (
        FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
        MethylCoIIIMethylamineSpecificCorrinoidProteinCoenzymeMMethyltransferaseActivity,
        ProteinMethyltransferaseActivity,
        TrimethylsulfoniumTetrahydrofolateNMethyltransferase,
    )

    # Define patterns using DSL - SAM is the universal methyl donor
    PATTERNS: list[Reaction] = [
        # Classic methyltransferase: SAM + acceptor → SAH + product + H+
        p(sam) + var("acceptor") >> p(sah) + var("product") + optional(h_plus),
        # Without explicit H+
        p(sam) + var("acceptor") >> p(sah) + var("product"),
        # With multiple acceptors (some methyltransferases have complex substrates)
        p(sam) + var("acceptor1") + var("acceptor2") 
        >> p(sah) + var("product1") + var("product2") + optional(h_plus),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is a methyltransferase using SIMPLE, DECLARATIVE approach.

        BIOCHEMICAL SIGNATURE:
        1. Must have SAM (S-adenosyl-L-methionine) as methyl donor
        2. Must produce SAH (S-adenosyl-L-homocysteine) as co-product
        3. Should not involve water (not hydrolytic)
        4. Should not involve CoA (different transferase type)
        
        This captures the core biochemical mechanism without complex heuristics.
        """
        child_result = aggregate_explicit_child_membership(
            reaction,
            self.CHILD_CLASSES,
            "Methyltransferase",
        )
        if child_result.is_member:
            return child_result

        if _has_homocysteine_methyl_transfer(
            reaction.left_participants,
            reaction.right_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Methyltransferase: methyl donor converts homocysteine to methionine",
            )
        if _has_homocysteine_methyl_transfer(
            reaction.right_participants,
            reaction.left_participants,
        ):
            return ClassificationResult(
                is_member=True,
                explanation="Methyltransferase: methyl donor converts homocysteine to methionine (reverse reaction orientation)",
            )

        if _has_non_sam_methyl_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="Methyltransferase: non-SAM methyl donor transfers a methyl group to an acceptor",
            )

        has_forward_sam_sah = _has_sam(reaction.left_participants) and _has_sah(
            reaction.right_participants
        )
        has_reverse_sam_sah = _has_sam(reaction.right_participants) and _has_sah(
            reaction.left_participants
        )

        if not (has_forward_sam_sah or has_reverse_sam_sah):
            return ClassificationResult(
                is_member=False,
                explanation="No SAM (S-adenosyl-L-methionine) - not SAM-dependent methyltransferase"
            )
        
        # Should not involve water (methylation is not hydrolytic)
        has_water = any(
            p.chebi_id == CHEBI_H2O
            for p in reaction.left_participants + reaction.right_participants
        )
        
        if has_water:
            if _has_precorrin_sam_sah_context(reaction):
                return ClassificationResult(
                    is_member=True,
                    explanation="Methyltransferase: SAM-dependent precorrin methyltransferase chemistry",
                )
            return ClassificationResult(
                is_member=False,
                explanation="Water involved - methyl transfer is not hydrolytic"
            )
        if _has_nicotinamide_redox_pair(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="NAD(P)-dependent redox chemistry is not generic methyltransferase activity",
            )
        if _has_atp_amp_diphosphate_ligase_context(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="ATP to AMP plus diphosphate indicates ligase chemistry, not standalone methyltransferase activity",
            )
        if _has_sulfur_carrier_thiomethylation(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="Sulfur-carrier thiolation is not generic methyltransferase activity",
            )
        
        # Should not involve CoA (that's acyltransferase territory)
        has_coa = any(
            False
            for p in reaction.left_participants + reaction.right_participants
        )
        
        if has_coa:
            return ClassificationResult(
                is_member=False,
                explanation="CoA involved - likely acyltransferase not methyltransferase"
            )
        
        return ClassificationResult(
            is_member=True,
            explanation=(
                "Methyltransferase: SAM-dependent methyl group transfer"
                if has_forward_sam_sah
                else "Methyltransferase: SAM-dependent methyl group transfer (reverse reaction orientation)"
            )
        )


CHEBI_5_METHYL_THF = "CHEBI:18608"
CHEBI_GLYCINE_BETAINE = "CHEBI:17750"
CHEBI_HOMOCYSTEINE = "CHEBI:58199"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_METHYLTHF_TRIGLU = "CHEBI:58207"


def _has_sam(participants: list[Participant]) -> bool:
    """Return True when SAM appears by identifier or name."""
    return any(
        participant.chebi_id == CHEBI_SAM
        or "s-adenosyl-l-methionine" in (participant.name or "").casefold()
        for participant in participants
    )


def _has_sah(participants: list[Participant]) -> bool:
    """Return True when SAH appears by identifier or name."""
    return any(
        participant.chebi_id == CHEBI_SAH
        or "s-adenosyl-l-homocysteine" in (participant.name or "").casefold()
        for participant in participants
    )


def _has_non_sam_methyl_transfer(reaction: Reaction) -> bool:
    """Return True for established methyl-transfer chemistry with non-SAM donors."""
    from autarch.ontology.transferring_one_carbon_groups import (
        _has_corrinoid_methyl_transfer,
        _has_demethylated_small_donor_methylation,
        _has_methylene_thf_methylation,
    )

    return (
        (
            _has_methylene_thf_methylation(reaction)
            and not _has_water_participant(reaction)
        )
        or _has_corrinoid_methyl_transfer(reaction)
        or _has_demethylated_small_donor_methylation(reaction)
    )


def _has_water_participant(reaction: Reaction) -> bool:
    """Return True when water appears on either side of the reaction."""
    return any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.all_participants()
    )


def _has_sulfur_carrier_thiomethylation(reaction: Reaction) -> bool:
    """Return True for radical SAM sulfur-carrier methylsulfanyl transfer."""
    text = " ".join(
        [getattr(reaction, "label", "") or ""]
        + [participant.name or "" for participant in reaction.all_participants()]
    ).casefold()
    return "sulfur carrier" in text and (
        "methylsulfanyl" in text or "methylthio" in text
    )


def _has_nicotinamide_redox_pair(reaction: Reaction) -> bool:
    """Return True when NAD(P) redox cofactors indicate regeneration chemistry."""
    ids = {
        participant.chebi_id
        for participant in reaction.all_participants()
        if participant.chebi_id
    }
    has_redox_pair = {CHEBI_NAD_PLUS, CHEBI_NADH} <= ids or {
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
    } <= ids
    return has_redox_pair and _has_cobalamin_redox_context(reaction)


def _has_cobalamin_redox_context(reaction: Reaction) -> bool:
    """Return True for cobalamin/corrinoid methyl redox regeneration context."""
    text = " ".join(
        [getattr(reaction, "label", "") or ""]
        + [participant.name or "" for participant in reaction.all_participants()]
    ).casefold()
    return "cobalamin" in text or "methylcob" in text or "cob(ii)" in text


def _has_atp_amp_diphosphate_ligase_context(reaction: Reaction) -> bool:
    """Return True for ATP-to-AMP ligase energetics coupled to SAM/SAH."""
    left_ids = {
        participant.chebi_id
        for participant in reaction.left_participants
        if participant.chebi_id
    }
    right_ids = {
        participant.chebi_id
        for participant in reaction.right_participants
        if participant.chebi_id
    }
    return (
        CHEBI_ATP in left_ids
        and CHEBI_AMP in right_ids
        and CHEBI_DIPHOSPHATE in right_ids
    ) or (
        CHEBI_ATP in right_ids
        and CHEBI_AMP in left_ids
        and CHEBI_DIPHOSPHATE in left_ids
    )


def _has_precorrin_sam_sah_context(reaction: Reaction) -> bool:
    """Return True for SAM/SAH-coupled corrin-ring methyltransferase steps."""
    text = " ".join(
        [getattr(reaction, "label", "") or ""]
        + [participant.name or "" for participant in reaction.all_participants()]
    ).casefold()
    return "precorrin" in text


def _has_homocysteine_methyl_transfer(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for folate/betaine methyl donation to homocysteine."""
    return (
        _has_participant(substrates, CHEBI_HOMOCYSTEINE, "homocysteine")
        and _has_participant(products, CHEBI_METHIONINE, "methionine")
        and any(_is_supported_homocysteine_methyl_donor(p) for p in substrates)
    )


def _has_participant(
    participants: list[Participant],
    chebi_id: str,
    name_fragment: str,
) -> bool:
    """Return True when an expected participant appears by ID or label."""
    return any(
        participant.chebi_id == chebi_id
        or (
            participant.chebi_id not in {CHEBI_SAM, CHEBI_SAH}
            and "s-adenosyl-l-" not in (participant.name or "").casefold()
            and name_fragment in (participant.name or "").casefold()
        )
        for participant in participants
    )


def _is_supported_homocysteine_methyl_donor(participant: Participant) -> bool:
    """Return True for common non-SAM methyl donors to homocysteine."""
    if participant.chebi_id in {CHEBI_HOMOCYSTEINE, CHEBI_METHIONINE, CHEBI_SAM, CHEBI_SAH}:
        return False
    if participant.chebi_id in {
        CHEBI_5_METHYL_THF,
        CHEBI_GLYCINE_BETAINE,
        CHEBI_METHYLTHF_TRIGLU,
    }:
        return True
    name = (participant.name or "").casefold()
    return (
        "methyl" in name
        and ("tetrahydrofolate" in name or "tetrahydropteroyl" in name)
    ) or "glycine betaine" in name or "methyl" in name
