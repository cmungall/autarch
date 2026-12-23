"""Acyltransferase reaction classification using pattern DSL.

Acyltransferases transfer acyl groups from donors to acceptors.
EC 2.3.x.x classification.

History
-------

## 2025-12-21

Refactored to use SMARTS-based thioester detection (Moiety.THIOESTER) for CoA
derivative recognition instead of name-based matching. Added Participant.is_thioester()
check alongside ChEBI ID matching for acyl donor detection.
"""

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.acyltransferase_context_utils import (
    has_n_acyltransferase_context,
    has_o_acyltransferase_context,
)
from autarch.ontology.acyltransferase_acyl_groups_converted_into_alkyl_on_transfer import (
    AcyltransferaseAcylGroupsConvertedIntoAlkylOnTransfer,
)
from autarch.ontology.aminoacyltransferase import Aminoacyltransferase
from autarch.ontology.protein_specific_residual_activities import (
    CitrateLyaseACPAcetyltransferaseActivity,
)
from autarch.ontology.protein_n_acyltransferase_activity import (
    ProteinNAcyltransferaseActivity,
)
from autarch.ontology.transferase import Transferase
from autarch.pattern_dsl import var, match_patterns
from autarch.molecules import (
    CHEBI_ADP,
    CHEBI_AMP,
    CHEBI_ATP,
    CHEBI_COA,
    CHEBI_CO2,
    CHEBI_H2O,
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_SAH,
    CHEBI_SAM,
)

# Electron transfer flavoprotein (ETF) for acyl-CoA dehydrogenase exclusion
CHEBI_ETF_OX = "CHEBI:57692"  # oxidized [electron-transfer flavoprotein]
CHEBI_ETF_RED = "CHEBI:57716"  # reduced [electron-transfer flavoprotein]

# ACP thioester participants for beta-ketoacyl-ACP synthase condensation.
CHEBI_FATTY_ACYL_ACP = "CHEBI:138651"
CHEBI_MALONYL_ACP = "CHEBI:78449"
CHEBI_3_OXOACYL_ACP = "CHEBI:78776"
CHEBI_HOLO_ACP = "CHEBI:64479"
ACYL_ADENYLATE_NAME_MARKERS = (
    "acyl",
    "acetyl",
    "benzoyl",
    "butanoyl",
    "carbamoyl",
    "lipoyl",
    "malonyl",
    "propanoyl",
    "succinyl",
    "threonyl",
)
ACYL_ADP_RIBOSE_LABEL_MARKERS = (
    "o-acetyl-adp-d-ribose",
    "o-propanoyl-adp-d-ribose",
    "o-(2-hydroxyisobutanoyl)-adp-d-ribose",
    "o-lipoyl-adp-d-ribose",
)


def _participant_name(participant: Participant) -> str:
    return (participant.name or "").lower()


def _is_free_coa(participant: Participant) -> bool:
    return participant.chebi_id == CHEBI_COA or _participant_name(participant) in {
        "coa",
        "coenzyme a",
        "coenzyme-a",
    }


def _is_acyl_carrier_thioester(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.is_thioester() or (
        "-coa" in name and not _is_free_coa(participant)
    )


def _has_sam_to_sah(reaction: Reaction) -> bool:
    left_ids = {participant.chebi_id for participant in reaction.left_participants}
    right_ids = {participant.chebi_id for participant in reaction.right_participants}
    return (
        CHEBI_SAM in left_ids
        and CHEBI_SAH in right_ids
        or any(
            "s-adenosyl-l-methionine" in _participant_name(p)
            for p in reaction.left_participants
        )
        and any(
            "s-adenosyl-l-homocysteine" in _participant_name(p)
            for p in reaction.right_participants
        )
    )


def _side_text(reaction: Reaction) -> tuple[str, str]:
    """Return lowercase label/name text for the two reaction sides."""
    label_lower = reaction.label.lower() if reaction.label else ""
    label_parts = label_lower.split("=")
    left_label = label_parts[0] if label_parts else ""
    right_label = label_parts[1] if len(label_parts) > 1 else ""
    left_text = " ".join(
        [left_label] + [_participant_name(p) for p in reaction.left_participants]
    )
    right_text = " ".join(
        [right_label] + [_participant_name(p) for p in reaction.right_participants]
    )
    return left_text, right_text


def _has_nadph_malonyl_chain_assembly_context(reaction: Reaction) -> bool:
    """Detect reductive malonyl-CoA chain assembly with carrier release."""
    if reaction.is_transport_reaction():
        return False

    left_text, right_text = _side_text(reaction)
    has_nadph_left = (
        any(p.chebi_id == CHEBI_NADPH for p in reaction.left_participants)
        or "nadph" in left_text
    )
    has_nadp_right = any(
        p.chebi_id == CHEBI_NADP_PLUS for p in reaction.right_participants
    ) or any(marker in right_text for marker in ("nadp(+)", "nadp+"))
    if not (has_nadph_left and has_nadp_right):
        return False
    if not any(marker in left_text for marker in ("malonyl-coa", "methylmalonyl-coa")):
        return False
    if not any(_is_acyl_carrier_thioester(p) for p in reaction.left_participants):
        return False
    if not any(_is_free_coa(p) for p in reaction.right_participants):
        return False
    if "co2" not in right_text and not any(
        p.chebi_id == CHEBI_CO2 for p in reaction.right_participants
    ):
        return False
    return True


def _has_acp_malonyl_condensation_context(reaction: Reaction) -> bool:
    """Detect fatty acyl-ACP plus malonyl-ACP condensation with ACP release."""
    if reaction.is_transport_reaction() or _has_sam_to_sah(reaction):
        return False
    return _has_acp_malonyl_condensation_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_acp_malonyl_condensation_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_acp_malonyl_condensation_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    left_ids = {participant.chebi_id for participant in left if participant.chebi_id}
    right_ids = {participant.chebi_id for participant in right if participant.chebi_id}
    return {CHEBI_FATTY_ACYL_ACP, CHEBI_MALONYL_ACP} <= left_ids and {
        CHEBI_3_OXOACYL_ACP,
        CHEBI_HOLO_ACP,
        CHEBI_CO2,
    } <= right_ids


def _has_trehalose_mycolyl_transesterification_context(reaction: Reaction) -> bool:
    """Detect trehalose mycolyl transfer without a CoA/ACP carrier."""
    if reaction.is_transport_reaction() or _has_sam_to_sah(reaction):
        return False
    chebi_ids = {
        participant.chebi_id
        for participant in reaction.left_participants + reaction.right_participants
    }
    if chebi_ids & {
        CHEBI_ATP,
        CHEBI_ADP,
        CHEBI_AMP,
        CHEBI_COA,
        CHEBI_H2O,
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
    }:
        return False

    left_text, right_text = _side_text(reaction)
    has_mycolyl_trehalose_donor = any(
        "trehalose" in _participant_name(participant)
        and "mycolate" in _participant_name(participant)
        for participant in reaction.left_participants
    )
    has_bismycolyl_trehalose_product = any(
        "trehalose" in _participant_name(participant)
        and "bismycolate" in _participant_name(participant)
        for participant in reaction.right_participants
    )
    has_trehalose_release = (
        any(
            "trehalose" in _participant_name(participant)
            and "mycol" not in _participant_name(participant)
            for participant in reaction.right_participants
        )
        or right_text.count("trehalose") >= 2
    )
    return (
        has_mycolyl_trehalose_donor
        and has_bismycolyl_trehalose_product
        and has_trehalose_release
        and "mycolate" in left_text
        and "bismycolate" in right_text
    )


def _has_sulfur_oxyanion_acyl_phosphate_transfer_context(
    reaction: Reaction,
) -> bool:
    child = AcyltransferaseAcylGroupsConvertedIntoAlkylOnTransfer()
    return child._is_sulfur_oxyanion_acyl_phosphate_transfer(
        reaction.left_participants,
        reaction.right_participants,
    ) or child._is_sulfur_oxyanion_acyl_phosphate_transfer(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_acyl_adenylate_transfer_context(reaction: Reaction) -> bool:
    """Detect activated acyl adenylate transfer with AMP release."""
    if reaction.is_transport_reaction() or _has_sam_to_sah(reaction):
        return False

    chebi_ids = {
        participant.chebi_id
        for participant in reaction.left_participants + reaction.right_participants
        if participant.chebi_id
    }
    if chebi_ids & {
        CHEBI_ATP,
        CHEBI_ADP,
        CHEBI_COA,
        CHEBI_H2O,
        CHEBI_NAD_PLUS,
        CHEBI_NADH,
        CHEBI_NADP_PLUS,
        CHEBI_NADPH,
    }:
        return False

    return _has_acyl_adenylate_transfer_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_acyl_adenylate_transfer_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_acyl_adenylate_transfer_direction(
    left: list[Participant],
    right: list[Participant],
) -> bool:
    donors = [
        participant for participant in left if _is_activated_acyl_adenylate(participant)
    ]
    if not donors:
        return False
    if not any(_is_amp_product(participant) for participant in right):
        return False

    acceptors = [
        participant
        for participant in left
        if participant not in donors
        and participant.chebi_id != CHEBI_H_PLUS
        and not _is_amp_product(participant)
    ]
    if not acceptors:
        return False

    return any(
        participant.chebi_id != CHEBI_H_PLUS and not _is_amp_product(participant)
        for participant in right
    )


def _is_activated_acyl_adenylate(participant: Participant) -> bool:
    name = _participant_name(participant)
    return ("adenylate" in name or "-amp" in name or "5'-amp" in name) and any(
        marker in name for marker in ACYL_ADENYLATE_NAME_MARKERS
    )


def _is_amp_product(participant: Participant) -> bool:
    name = _participant_name(participant)
    return participant.chebi_id == CHEBI_AMP or name in {
        "amp",
        "adenosine 5'-monophosphate",
        "adenosine 5'-monophosphate(2-)",
    }


def _has_nad_dependent_acyl_adp_ribose_transfer_context(reaction: Reaction) -> bool:
    """Detect NAD-dependent transfer from acyl-lysyl protein to ADP-ribose."""
    if reaction.is_transport_reaction() or _has_sam_to_sah(reaction):
        return False

    label = reaction.label.lower() if reaction.label else ""
    return (
        "n(6)-" in label
        and "lysyl" in label
        and "[protein]" in label
        and "nad(+)" in label
        and "h2o" in label
        and "adp-d-ribose" in label
        and "nicotinamide" in label
        and any(marker in label for marker in ACYL_ADP_RIBOSE_LABEL_MARKERS)
    )


class Acyltransferase(Transferase):
    """acyltransferase

    Examples:
    - Acetyl-CoA acetyltransferase: 2 acetyl-CoA → acetoacetyl-CoA + CoA
    - Choline acetyltransferase: acetyl-CoA + choline → acetylcholine + CoA
    - Chloramphenicol acetyltransferase: acetyl-CoA + chloramphenicol → N-acetylchloramphenicol + CoA
    - Fatty acid synthase: acetyl-CoA + malonyl-CoA → fatty acid intermediates
    """

    GO_ID = "GO:0016746"  # acyltransferase activity
    EC_NUMBER_PREFIX = "2.3.-.-"  # Acyltransferases

    # Define patterns using DSL
    PATTERNS: list[Reaction] = [
        # Simple acyl transfer: acyl-CoA + acceptor → product + CoA
        var("acyl_coa") + var("acceptor") >> var("product") + var("coa"),
        # Acetyl transfer: acetyl-CoA + acceptor → acetyl-acceptor + CoA
        var("acetyl_coa") + var("acceptor") >> var("acetyl_product") + var("coa"),
        # Condensation: acyl-CoA + acyl-CoA → longer-acyl-CoA + CoA
        var("acyl_coa1") + var("acyl_coa2") >> var("condensed_product") + var("coa"),
        # With cofactor: acyl-donor + acceptor + cofactor → product + modified-donor + modified-cofactor
        var("donor") + var("acceptor") + var("cofactor")
        >> var("product") + var("modified_donor") + var("modified_cofactor"),
    ]

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction is an acyltransferase using pattern matching.

        Strategy:
        1. Must be a transferase (parent class)
        2. Must involve acyl group transfer (usually CoA derivatives)
        3. Look for CoA-dependent acyl transfer patterns
        4. Exclude non-acyl transfers
        """
        # Use RHEA label for pattern matching (not p.name which has ChEBI generic names)
        label_lower = reaction.label.lower() if reaction.label else ""
        label_parts = label_lower.split("=")
        substrate_str = label_parts[0] if label_parts else ""
        product_str = label_parts[1] if len(label_parts) > 1 else ""

        child_context = _specific_child_acyl_context(reaction)
        if child_context.is_member:
            return child_context

        if _has_nadph_malonyl_chain_assembly_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Acyltransferase: NADPH-coupled malonyl-CoA chain assembly "
                    "with CO2 and CoA release"
                ),
            )

        if _has_acp_malonyl_condensation_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Acyltransferase: fatty acyl-ACP condenses with malonyl-ACP "
                    "to release CO2 and holo-ACP"
                ),
            )

        if _has_trehalose_mycolyl_transesterification_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Acyltransferase: trehalose mycolate transacylation forms "
                    "trehalose bismycolate and releases trehalose"
                ),
            )

        if _has_sulfur_oxyanion_acyl_phosphate_transfer_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Acyltransferase: acyl phosphate transfers to a sulfur "
                    "oxyanion with phosphate release"
                ),
            )

        if _has_acyl_adenylate_transfer_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Acyltransferase: activated acyl adenylate transfers an "
                    "acyl group to an acceptor with AMP release"
                ),
            )

        if _has_nad_dependent_acyl_adp_ribose_transfer_context(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "Acyltransferase: NAD-dependent acyl transfer from lysyl "
                    "protein to ADP-ribose"
                ),
            )

        # First check if it's a transferase
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not a transferase: {parent_result.explanation}",
            )

        # Look for acyl group donors (typically CoA derivatives)
        # Use both ChEBI ID matching and SMARTS-based thioester detection
        acyl_donors = {
            "CHEBI:15351",  # malonyl-CoA
            "CHEBI:57804",  # palmitoyl-CoA
            "CHEBI:15525",  # propionyl-CoA
            "CHEBI:57262",  # butyryl-CoA
        }

        # Check for acyl donors via ChEBI ID or SMARTS-based thioester detection
        has_acyl_donor = any(
            p.chebi_id in acyl_donors or _is_acyl_carrier_thioester(p)
            for p in reaction.left_participants
        )

        # Check for CoA as product (released when acyl group is transferred)
        has_coa_product = any(_is_free_coa(p) for p in reaction.right_participants)

        # Must have either acyl donor or CoA release pattern
        if not (has_acyl_donor or has_coa_product):
            return ClassificationResult(
                is_member=False, explanation="No acyl group transfer pattern detected"
            )

        # Apply exclusions before classifying as acyltransferase
        if _has_sam_to_sah(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="SAM-dependent methyl transfer around an acyl carrier is not acyltransferase chemistry",
            )

        # Exclude oxidative reactions (NAD+/NADP+ involvement)
        has_nad_system = any(
            p.chebi_id in {CHEBI_NAD_PLUS, CHEBI_NADH, CHEBI_NADP_PLUS, CHEBI_NADPH}
            for p in reaction.left_participants + reaction.right_participants
        )

        if has_nad_system:
            return ClassificationResult(
                is_member=False,
                explanation="NAD(P) system present - likely oxidoreductase not acyltransferase",
            )

        # Exclude acyl-CoA dehydrogenases (use ETF as electron acceptor)
        # Pattern: acyl-CoA + oxidized ETF → enoyl-CoA + reduced ETF
        etf_patterns = ["electron-transfer flavoprotein", "etf", "[etf]"]
        has_etf = any(
            p.chebi_id in {CHEBI_ETF_OX, CHEBI_ETF_RED}
            for p in reaction.left_participants + reaction.right_participants
        ) or any(pat in label_lower for pat in etf_patterns)
        if has_etf:
            return ClassificationResult(
                is_member=False,
                explanation="ETF cofactor present - acyl-CoA dehydrogenase not acyltransferase",
            )

        # Exclude CoA-transferases (EC 2.8.3.x) - transfer CoA group, not acyl group
        # Pattern: acyl-CoA + acid → CoA-acid + carboxylate (same CoA, different acyl)
        # Key indicator: succinyl-CoA + substrate → product-CoA + succinate
        SUCCINYL_COA_CHEBIS = {"CHEBI:15380", "CHEBI:57292"}  # succinyl-CoA
        SUCCINATE_CHEBIS = {"CHEBI:15741", "CHEBI:30031"}  # succinate
        has_succinyl_coa = (
            any(p.chebi_id in SUCCINYL_COA_CHEBIS for p in reaction.left_participants)
            or "succinyl-coa" in substrate_str
        )
        has_succinate = (
            any(p.chebi_id in SUCCINATE_CHEBIS for p in reaction.right_participants)
            or "succinate" in product_str
        )
        # Also check for acetyl-CoA + acid → acyl-CoA + acetate pattern
        ACETATE_CHEBIS = {"CHEBI:30089", "CHEBI:40480"}  # acetate
        ACETYL_COA_CHEBIS = {"CHEBI:57288", "CHEBI:15351"}  # acetyl-CoA
        has_acetyl_coa_donor = (
            any(p.chebi_id in ACETYL_COA_CHEBIS for p in reaction.left_participants)
            or "acetyl-coa" in substrate_str
        )
        has_acetate_product = (
            any(p.chebi_id in ACETATE_CHEBIS for p in reaction.right_participants)
            or "acetate" in product_str
        )
        # Check for non-CoA acyl-CoA product (indicates CoA transfer)
        # Use label pattern: "-coa" in product but not free "coa"
        has_other_acyl_coa_product = (
            "-coa" in product_str and "coa +" not in product_str
        )
        # CoA-transferase: CoA is transferred from one acyl to another
        if has_succinyl_coa and has_succinate and has_other_acyl_coa_product:
            return ClassificationResult(
                is_member=False,
                explanation="CoA-transferase - transfers CoA group not acyl group",
            )
        if has_acetyl_coa_donor and has_acetate_product and has_other_acyl_coa_product:
            return ClassificationResult(
                is_member=False,
                explanation="CoA-transferase - transfers CoA group not acyl group",
            )
        if (
            any(_is_acyl_carrier_thioester(p) for p in reaction.left_participants)
            and any(_is_acyl_carrier_thioester(p) for p in reaction.right_participants)
            and not has_coa_product
        ):
            return ClassificationResult(
                is_member=False,
                explanation="CoA-transferase-like thioester exchange - transfers carrier not acyl group",
            )

        # Exclude simple hydrolysis (water + substrate → products + CoA)
        has_water = any(p.chebi_id == CHEBI_H2O for p in reaction.left_participants)

        # Count non-water, non-CoA substrates
        non_cofactor_substrates = [
            p
            for p in reaction.left_participants
            if p.chebi_id not in {CHEBI_H2O, CHEBI_COA, CHEBI_H_PLUS}  # H2O, CoA, H+
            and not False
        ]

        if has_water and len(non_cofactor_substrates) == 1 and has_coa_product:
            return ClassificationResult(
                is_member=False, explanation="Simple hydrolysis - not acyl transfer"
            )

        # Exclude ligase reactions (ATP consumption with bond formation)
        has_atp = any(p.chebi_id == CHEBI_ATP for p in reaction.left_participants)
        has_amp_or_adp = any(
            p.chebi_id in {CHEBI_AMP, CHEBI_ADP} for p in reaction.right_participants
        )

        if has_atp and has_amp_or_adp and len(non_cofactor_substrates) >= 2:
            return ClassificationResult(
                is_member=False,
                explanation="ATP-dependent ligase - not simple acyltransferase",
            )

        # Try to match patterns
        match = match_patterns(reaction, self.PATTERNS, strict=False)

        # Determine specific type
        explanation = "Acyltransferase: acyl group transfer"

        # Check for specific acyl groups
        # Specific acyltransferase type detection would need ChEBI IDs

        if match.matched:
            explanation += " [pattern matched]"

        return ClassificationResult(is_member=True, explanation=explanation)


def _specific_child_acyl_context(reaction: Reaction) -> ClassificationResult:
    aminoacyl_result = Aminoacyltransferase().check_membership(reaction)
    if aminoacyl_result.is_member:
        return ClassificationResult(
            is_member=True,
            explanation=(
                "Acyltransferase: matched aminoacyltransferase child context; "
                f"{aminoacyl_result.explanation}"
            ),
        )

    protein_n_acyl_result = ProteinNAcyltransferaseActivity().check_membership(reaction)
    if protein_n_acyl_result.is_member:
        return ClassificationResult(
            is_member=True,
            explanation=(
                "Acyltransferase: matched protein N-acyltransferase child context; "
                f"{protein_n_acyl_result.explanation}"
            ),
        )

    citrate_lyase_acp_result = (
        CitrateLyaseACPAcetyltransferaseActivity().check_membership(reaction)
    )
    if citrate_lyase_acp_result.is_member:
        return ClassificationResult(
            is_member=True,
            explanation=(
                "Acyltransferase: matched citrate lyase ACP acetyltransferase "
                f"child context; {citrate_lyase_acp_result.explanation}"
            ),
        )

    if has_n_acyltransferase_context(reaction) or has_o_acyltransferase_context(
        reaction
    ):
        return ClassificationResult(
            is_member=True,
            explanation="Acyltransferase: matched N/O-acyltransferase child context",
        )

    return ClassificationResult(
        is_member=False,
        explanation="No specific child acyltransferase context detected",
    )
