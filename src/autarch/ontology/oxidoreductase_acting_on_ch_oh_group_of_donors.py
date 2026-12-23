"""CH-OH Oxidoreductase - EC 1.1 intermediate class.

EC 1.1: Oxidoreductases acting on the CH-OH group of donors.
These enzymes catalyze oxidation of alcohols to aldehydes/ketones.

This is the parent class for:
- Dehydrogenase (EC 1.1.1): NAD/NADP as acceptor
- AlcoholOxidase (EC 1.1.3): O2 as acceptor

Pattern: R-CH(OH)-R' + acceptor → R-C(=O)-R' + reduced acceptor

Classification strategy:
1. ChEBI IDs for exact compound matching (cofactors, ammonia)
2. SMARTS-based structural detection (aldehydes, enoyl, disulfides)
3. Mechanistic exclusions using cofactors and structural moieties
"""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.molecules import (
    CHEBI_CO2,
    CHEBI_COA,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_NH3,
    CHEBI_NH4,
    CHEBI_O2,
    CHEBI_PHOSPHATE,
)
from autarch.moiety import (
    Moiety,
    has_disulfide,
    is_aldehyde,
    is_enoyl,
    is_ketone,
)
from autarch.ontology.oxidoreductase import Oxidoreductase
from autarch.ontology.oxidoreductase_acting_on_the_ch_oh_group_of_donors_oxygen_as_acceptor import (
    OxidoreductaseActingOnTheCHOHGroupOfDonorsOxygenAsAcceptor,
)


ALCOHOL_CARBON_PATTERN = Chem.MolFromSmarts("[CX4][OX2H]")
CARBONYL_PRODUCT_PATTERN = Chem.MolFromSmarts(
    "[$([CX3H1](=O)[#6]),$([CX3](=O)([#6])[#6]),$([CX3](=O)[OX2][#6])]"
)
CARBOXYL_PATTERN = Chem.MolFromSmarts("[C;X3](=[O;X1])[O;H1,X1-]")
AMIDE_PATTERN = Chem.MolFromSmarts("[NX3][CX3](=O)[#6]")
KETONE_PATTERN = Chem.MolFromSmarts("[#6][CX3](=O)[#6]")
PHENOL_PATTERN = Chem.MolFromSmarts("[c][OX2H]")
BETA_HYDROXYACYL_THIOESTER_PATTERN = Chem.MolFromSmarts(
    "[C;!R]([OX2H])-[C;!R]-[CX3](=O)-[SX2]"
)
BETA_KETOACYL_THIOESTER_PATTERN = Chem.MolFromSmarts("[CX3](=O)-[C;!R]-[CX3](=O)-[SX2]")
LACTONE_PATTERN = Chem.MolFromSmarts("[CX3;R](=O)[OX2;R]")
CYCLIC_HEMIACETAL_PATTERN = Chem.MolFromSmarts("[O;R][C;R]([O;H1,-])[#6]")
MECHANISM_SPECTATOR_IDS = {
    CHEBI_NAD_PLUS,
    CHEBI_NADH,
    CHEBI_NADP_PLUS,
    CHEBI_NADPH,
    CHEBI_H2O,
    CHEBI_H2O2,
    CHEBI_H_PLUS,
    CHEBI_O2,
    CHEBI_CO2,
}
LACTATE_IDS = {"CHEBI:16004", "CHEBI:16651", "CHEBI:24996"}
MALATE_IDS = {"CHEBI:15589", "CHEBI:30797"}
OXALOACETATE_IDS = {"CHEBI:16452", "CHEBI:30744"}
PYRUVATE_IDS = {"CHEBI:15361"}
FE_III_IDS = {"CHEBI:29034"}
FE_II_IDS = {"CHEBI:18070", "CHEBI:29033"}
IRON_SPECTATOR_IDS = FE_III_IDS | FE_II_IDS | {CHEBI_H_PLUS}
S_HYDROXYMETHYL_GLUTATHIONE_IDS = {"CHEBI:58758"}
S_FORMYLGLUTATHIONE_IDS = {"CHEBI:57688"}
PYRIDOXAL_IDS = {"CHEBI:17310"}
PYRIDOXOLACTONE_IDS = {"CHEBI:16871"}
HISTIDINOL_IDS = {"CHEBI:57699"}
HISTIDINE_IDS = {"CHEBI:57595"}
RIBITYLAMINO_URACIL_IDS = {"CHEBI:58421"}
RIBOSYLAMINO_URACIL_IDS = {"CHEBI:58453"}
MEVALONATE_IDS = {"CHEBI:36464"}
HMG_COA_IDS = {"CHEBI:43074"}
OXIDIZED_NAD_IDS = {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
REDUCED_NAD_IDS = {CHEBI_NADH, CHEBI_NADPH}


class OxidoreductaseActingOnCHOHGroupOfDonors(Oxidoreductase):
    """oxidoreductase acting on CH-OH group of donors

    These enzymes catalyze:
    - Oxidation: R-CHOH-R' → R-CO-R' (alcohol to carbonyl)
    - Reduction: R-CO-R' → R-CHOH-R' (carbonyl to alcohol)

    Key distinction from other oxidoreductase subclasses:
    - EC 1.1: CH-OH group (alcohol/hydroxyl)
    - EC 1.2: Aldehyde/oxo group (already oxidized carbon)
    - EC 1.3: CH-CH group (C=C bond formation/reduction)
    - EC 1.4: CH-NH2 group (amino group, releases ammonia)
    """

    GO_ID = "GO:0016614"  # oxidoreductase activity, acting on CH-OH group of donors
    EC_NUMBER_PREFIX = "1.1.-.-"

    PHOSPHATE_IDS = {CHEBI_PHOSPHATE, "CHEBI:16838"}
    ACP_CHEBI_IDS = {"CHEBI:78784", "CHEBI:78785"}  # enoyl-ACP, acyl-ACP

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        """Check if reaction acts on CH-OH group.

        Strategy:
        1. Must be an oxidoreductase (parent)
        2. Exclude CH-CH patterns (enoyl, unsaturated → EC 1.3)
        3. Exclude CH-NH2 patterns (ammonia release → EC 1.4)
        4. Exclude disulfide/thiol and ACP-linked chemistry
        5. Exclude oxygenase-like coupled redox (O2 + NAD(P)H + H2O/H2O2)
        6. Require NAD(P)+/NAD(P)H system
        """
        if _has_lactate_malate_transhydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: lactate/oxaloacetate "
                    "transhydrogenase chemistry"
                ),
            )

        if _has_glucose_fructose_transhydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: sugar-sugar redox to "
                    "gluconolactone and sorbitol"
                ),
            )

        # First check if it's an oxidoreductase
        parent_result = super().check_membership_impl(reaction)
        if not parent_result.is_member:
            return ClassificationResult(
                is_member=False,
                explanation=f"Not an oxidoreductase: {parent_result.explanation}",
            )

        oxygen_acceptor_result = OxidoreductaseActingOnTheCHOHGroupOfDonorsOxygenAsAcceptor().check_membership(
            reaction
        )
        if oxygen_acceptor_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    f"CH-OH oxidoreductase parent: {oxygen_acceptor_result.explanation}"
                ),
            )

        if _has_cytochrome_lactate_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: lactate to pyruvate redox "
                    "with cytochrome iron acceptor"
                ),
            )

        if _has_cytochrome_polyol_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: sugar alcohol to cyclic sugar "
                    "redox with cytochrome iron acceptor"
                ),
            )

        # Must use NAD+/NADP+ system for EC 1.1.1
        nad_system = {CHEBI_NAD_PLUS, CHEBI_NADH, CHEBI_NADP_PLUS, CHEBI_NADPH}
        has_nad_system = any(
            p.chebi_id in nad_system
            for p in reaction.left_participants + reaction.right_participants
        )

        if not has_nad_system:
            return ClassificationResult(
                is_member=False,
                explanation="No NAD+/NADP+ system - EC 1.1.1 requires NAD/NADP",
            )

        # Exclude CH-CH patterns (these are EC 1.3, not EC 1.1)
        # Primary check: SMARTS-based enoyl detection
        has_enoyl_structure = any(
            p.smiles and is_enoyl(p.smiles, p.chebi_id)
            for p in reaction.left_participants + reaction.right_participants
        )

        if has_enoyl_structure:
            return ClassificationResult(
                is_member=False,
                explanation="Enoyl group detected (SMARTS) - EC 1.3, not EC 1.1",
            )

        # Exclude CH-NH2 patterns (ammonia release → EC 1.4)
        ammonia_ids = {CHEBI_NH3, CHEBI_NH4}
        has_ammonia_by_id = any(
            p.chebi_id in ammonia_ids for p in reaction.right_participants
        )

        if has_ammonia_by_id:
            return ClassificationResult(
                is_member=False,
                explanation="Ammonia product (ChEBI) - EC 1.4 (CH-NH2), not EC 1.1",
            )

        # Exclude disulfide/thiol reactions
        has_disulfide_structure = any(
            p.smiles and has_disulfide(p.smiles, p.chebi_id)
            for p in reaction.left_participants + reaction.right_participants
        )

        if has_disulfide_structure:
            return ClassificationResult(
                is_member=False,
                explanation="Disulfide bond detected (SMARTS) - not CH-OH",
            )

        if _has_beta_hydroxyacyl_thioester_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: beta-hydroxyacyl thioester "
                    "to beta-keto thioester redox"
                ),
            )

        if _has_mevalonate_hmg_coa_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: two-NAD(P) mevalonate oxidation to HMG-CoA"
                ),
            )

        # Exclude ACP-linked fatty-acid chemistry using ChEBI IDs or ACP SMARTS.
        has_acp = any(
            p.chebi_id in self.ACP_CHEBI_IDS or p.has_moiety(Moiety.ACP_LINKAGE)
            for p in reaction.left_participants + reaction.right_participants
        )
        if has_acp:
            return ClassificationResult(
                is_member=False,
                explanation="ACP-linked acyl chemistry - not CH-OH donor class",
            )

        # Exclude oxygenase-like coupled redox chemistry.
        # CH-OH oxidoreductases in this branch should not require O2 co-substrate
        # together with NAD(P)H and peroxide/water oxygen reduction products.
        has_o2_left = any(p.chebi_id == CHEBI_O2 for p in reaction.left_participants)
        has_reduced_nad_left = any(
            p.chebi_id in {CHEBI_NADH, CHEBI_NADPH} for p in reaction.left_participants
        )
        has_oxygen_reduction_products = any(
            p.chebi_id in {CHEBI_H2O, CHEBI_H2O2} for p in reaction.right_participants
        )
        if has_o2_left and has_reduced_nad_left and has_oxygen_reduction_products:
            return ClassificationResult(
                is_member=False,
                explanation="O2/NAD(P)H coupled oxygenase signature - not CH-OH donor redox",
            )

        # Exclude aldehyde/oxo oxidoreductase signatures (EC 1.2, not EC 1.1).
        # EC 1.2 is characterized by aldehyde <-> carboxylate interconversion.
        # In contrast, EC 1.1 alcohol dehydrogenases often produce aldehydes.
        left_aldehydes = _side_aldehyde_count(reaction.left_participants)
        right_aldehydes = _side_aldehyde_count(reaction.right_participants)
        left_carboxyls = _side_carboxyl_count(reaction.left_participants)
        right_carboxyls = _side_carboxyl_count(reaction.right_participants)
        has_aldehyde_left_structure = left_aldehydes > 0
        has_aldehyde_right_structure = right_aldehydes > 0

        if left_aldehydes > right_aldehydes and right_carboxyls > left_carboxyls:
            return ClassificationResult(
                is_member=False,
                explanation="Aldehyde -> carboxylate pattern (SMARTS) - EC 1.2, not EC 1.1",
            )
        if left_carboxyls > right_carboxyls and right_aldehydes > left_aldehydes:
            return ClassificationResult(
                is_member=False,
                explanation="Carboxylate -> aldehyde reverse EC 1.2 pattern (SMARTS)",
            )

        # Exclude acyl-phosphate aldehyde dehydrogenase chemistry (EC 1.2).
        # Mechanistic signature: aldehyde + Pi + NAD(P)+ -> acyl phosphate + NAD(P)H.
        has_phosphate_left = any(
            p.chebi_id in self.PHOSPHATE_IDS for p in reaction.left_participants
        )
        has_phosphate_right = any(
            p.chebi_id in self.PHOSPHATE_IDS for p in reaction.right_participants
        )
        if (has_phosphate_left and has_aldehyde_left_structure) or (
            has_phosphate_right and has_aldehyde_right_structure
        ):
            return ClassificationResult(
                is_member=False,
                explanation="Aldehyde + phosphate signature (acyl-phosphate chemistry) - EC 1.2",
            )

        # Exclude CoA-coupled oxidative decarboxylation chemistry.
        has_coa = any(
            p.chebi_id == CHEBI_COA
            for p in reaction.left_participants + reaction.right_participants
        )
        has_co2 = any(
            p.chebi_id == CHEBI_CO2
            for p in reaction.left_participants + reaction.right_participants
        )
        if has_coa and has_co2:
            return ClassificationResult(
                is_member=False,
                explanation="CoA-coupled decarboxylative redox chemistry - not CH-OH donor class",
            )

        # Exclude transhydrogenase (NAD+ + NADPH → NADH + NADP+)
        # This is just electron transfer between cofactors, not substrate oxidation
        nad_ids = {CHEBI_NAD_PLUS, CHEBI_NADH, CHEBI_NADP_PLUS, CHEBI_NADPH}
        all_participants = reaction.left_participants + reaction.right_participants
        non_cofactor_participants = [
            p for p in all_participants if p.chebi_id not in nad_ids
        ]

        # If all participants are NAD/NADP cofactors, it's transhydrogenase
        if len(non_cofactor_participants) == 0:
            return ClassificationResult(
                is_member=False,
                explanation="NAD(P)+ transhydrogenase - electron transfer between cofactors",
            )

        child_result = _supported_alcohol_dehydrogenase_child_context(reaction)
        if child_result.is_member:
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase parent via supported alcohol "
                    f"dehydrogenase context: {child_result.explanation}"
                ),
            )

        # Exclude non-specific placeholders that are not chemically grounded.
        has_unresolved_participant = any(
            p.chebi_id is None and not p.smiles for p in non_cofactor_participants
        )
        if has_unresolved_participant:
            return ClassificationResult(
                is_member=False,
                explanation="Unresolved non-cofactor participants - cannot support CH-OH mechanistic call",
            )

        if _has_nucleotide_sugar_uronate_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: nucleotide-sugar primary alcohol "
                    "oxidation to a uronate"
                ),
            )

        if _has_nucleotide_heterocycle_oxidation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: water-coupled nucleotide "
                    "heterocycle oxidation"
                ),
            )

        if _has_cyclic_sugar_aldonate_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: cyclic sugar oxidation to an "
                    "aldonic acid product"
                ),
            )

        if _has_aldose_to_aldonolactone_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: acyclic aldose oxidation to "
                    "a cyclic aldonolactone"
                ),
            )

        if _has_hydroxymethyl_glutathione_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: S-hydroxymethyl glutathione "
                    "oxidation to S-formylglutathione"
                ),
            )

        if _has_pyridoxal_lactone_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: pyridoxal oxidation to 4-pyridoxolactone"
                ),
            )

        if _has_histidinol_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: two-step histidinol oxidation to histidine"
                ),
            )

        if _has_ribitylamino_uracil_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: ribitylamino-uracil oxidation "
                    "to cyclic ribosylamino-uracil"
                ),
            )

        if _has_polyol_to_cyclic_sugar_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: NAD(P)-dependent sugar alcohol "
                    "oxidation to a cyclic sugar product"
                ),
            )

        if _has_cyclic_hemiacetal_forming_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: NAD(P)-dependent cyclic "
                    "hemiacetal-forming redox"
                ),
            )

        if _has_cyclic_hemiacetal_pyranone_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: NAD(P)-dependent cyclic "
                    "hemiacetal oxidation to pyranone"
                ),
            )

        if _has_aromatizing_polyphenol_dehydrogenase(reaction):
            return ClassificationResult(
                is_member=True,
                explanation=(
                    "CH-OH oxidoreductase: NAD(P)-dependent aromatization "
                    "to a polyphenol product"
                ),
            )

        if not _has_alcohol_carbonyl_interconversion(reaction):
            return ClassificationResult(
                is_member=False,
                explanation="No alcohol/carbonyl interconversion evidence for CH-OH donor class",
            )

        return ClassificationResult(
            is_member=True,
            explanation="CH-OH oxidoreductase: NAD(P)-dependent alcohol/carbonyl interconversion",
        )


def _has_alcohol_carbonyl_interconversion(reaction: Reaction) -> bool:
    """Return True when alcohol and carbonyl counts move in opposite directions."""
    left_alcohols, left_carbonyls = _side_mechanism_counts(reaction.left_participants)
    right_alcohols, right_carbonyls = _side_mechanism_counts(
        reaction.right_participants
    )
    return (
        left_alcohols > right_alcohols
        and right_carbonyls > left_carbonyls
        or right_alcohols > left_alcohols
        and left_carbonyls > right_carbonyls
    )


def _has_lactate_malate_transhydrogenase(reaction: Reaction) -> bool:
    """Return True for lactate/oxaloacetate to pyruvate/malate redox."""
    return (
        _side_has_any(reaction.left_participants, LACTATE_IDS)
        and _side_has_any(reaction.left_participants, OXALOACETATE_IDS)
        and _side_has_any(reaction.right_participants, PYRUVATE_IDS)
        and _side_has_any(reaction.right_participants, MALATE_IDS)
        or _side_has_any(reaction.right_participants, LACTATE_IDS)
        and _side_has_any(reaction.right_participants, OXALOACETATE_IDS)
        and _side_has_any(reaction.left_participants, PYRUVATE_IDS)
        and _side_has_any(reaction.left_participants, MALATE_IDS)
    )


def _has_glucose_fructose_transhydrogenase(reaction: Reaction) -> bool:
    """Return True for cyclic-sugar transhydrogenase to lactone and polyol."""
    left = _substantive_mechanism_participants(reaction.left_participants)
    right = _substantive_mechanism_participants(reaction.right_participants)
    return _has_sugar_lactone_polyol_pair(
        left, right
    ) or _has_sugar_lactone_polyol_pair(right, left)


def _has_sugar_lactone_polyol_pair(
    substrates: list[Participant], products: list[Participant]
) -> bool:
    """Return True for cyclic sugar to aldonolactone plus ketose to polyol."""
    if len(substrates) != 2 or len(products) != 2:
        return False

    for sugar_index, sugar in enumerate(substrates):
        if not _is_cyclic_sugar_or_phosphate(sugar):
            continue
        for lactone_index, lactone in enumerate(products):
            if not (
                _is_cyclic_aldonolactone(lactone)
                and _same_atom_counts(sugar, lactone, {6, 8, 15})
            ):
                continue
            other_substrate = substrates[1 - sugar_index]
            other_product = products[1 - lactone_index]
            if _is_polyol_cyclic_sugar_pair(other_product, other_substrate):
                return True
    return False


def _has_cytochrome_lactate_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for lactate-to-pyruvate redox with cytochrome iron."""
    return (
        _has_iron_redox_conversion(reaction)
        and _has_lactate_pyruvate_pair(reaction)
        and _has_alcohol_carbonyl_interconversion(reaction)
    )


def _has_cytochrome_polyol_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for polyol to cyclic sugar redox with cytochrome iron."""
    if not _has_iron_redox_conversion(reaction):
        return False

    left = _participants_without_ids(reaction.left_participants, IRON_SPECTATOR_IDS)
    right = _participants_without_ids(reaction.right_participants, IRON_SPECTATOR_IDS)
    return (
        len(left) == 1
        and len(right) == 1
        and (
            _is_polyol_cyclic_sugar_pair(left[0], right[0])
            or _is_polyol_cyclic_sugar_pair(right[0], left[0])
        )
    )


def _has_iron_redox_conversion(reaction: Reaction) -> bool:
    """Return True when Fe(III) and Fe(II) are on opposite sides."""
    return (
        _side_has_any(reaction.left_participants, FE_III_IDS)
        and _side_has_any(reaction.right_participants, FE_II_IDS)
        or _side_has_any(reaction.left_participants, FE_II_IDS)
        and _side_has_any(reaction.right_participants, FE_III_IDS)
    )


def _has_lactate_pyruvate_pair(reaction: Reaction) -> bool:
    """Return True when lactate and pyruvate are on opposite sides."""
    return (
        _side_has_any(reaction.left_participants, LACTATE_IDS)
        and _side_has_any(reaction.right_participants, PYRUVATE_IDS)
        or _side_has_any(reaction.right_participants, LACTATE_IDS)
        and _side_has_any(reaction.left_participants, PYRUVATE_IDS)
    )


def _has_beta_hydroxyacyl_thioester_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for beta-hydroxyacyl thioester to beta-keto thioester redox."""
    if not _has_nad_redox_conversion(reaction):
        return False
    if any(
        participant.chebi_id == CHEBI_CO2
        for participant in reaction.left_participants + reaction.right_participants
    ):
        return False

    left_hydroxy = _side_pattern_count(
        reaction.left_participants, BETA_HYDROXYACYL_THIOESTER_PATTERN
    )
    right_hydroxy = _side_pattern_count(
        reaction.right_participants, BETA_HYDROXYACYL_THIOESTER_PATTERN
    )
    left_keto = _side_pattern_count(
        reaction.left_participants, BETA_KETOACYL_THIOESTER_PATTERN
    )
    right_keto = _side_pattern_count(
        reaction.right_participants, BETA_KETOACYL_THIOESTER_PATTERN
    )
    return (
        left_hydroxy > right_hydroxy
        and right_keto > left_keto
        or right_hydroxy > left_hydroxy
        and left_keto > right_keto
    )


def _has_mevalonate_hmg_coa_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for two-NAD(P) mevalonate oxidation to HMG-CoA."""
    return _has_mevalonate_hmg_coa_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_mevalonate_hmg_coa_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_mevalonate_hmg_coa_direction(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for one orientation of mevalonate to HMG-CoA redox."""
    return (
        _side_has_any(substrates, MEVALONATE_IDS)
        and _side_has_any(substrates, {CHEBI_COA})
        and _side_has_any(products, HMG_COA_IDS)
        and _side_count(substrates, OXIDIZED_NAD_IDS) >= 2
        and _side_count(products, REDUCED_NAD_IDS) >= 2
    )


def _has_aldose_to_aldonolactone_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for NAD(P)-linked acyclic aldose to aldonolactone redox."""
    if not _has_nad_redox_conversion(reaction):
        return False

    left = _substantive_mechanism_participants(reaction.left_participants)
    right = _substantive_mechanism_participants(reaction.right_participants)
    return (
        len(left) == 1
        and len(right) == 1
        and (
            _is_acyclic_aldose_aldonolactone_pair(left[0], right[0])
            or _is_acyclic_aldose_aldonolactone_pair(right[0], left[0])
        )
    )


def _has_hydroxymethyl_glutathione_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for S-hydroxymethyl glutathione to S-formylglutathione."""
    return _has_nad_redox_conversion(reaction) and (
        _side_has_any(reaction.left_participants, S_HYDROXYMETHYL_GLUTATHIONE_IDS)
        and _side_has_any(reaction.right_participants, S_FORMYLGLUTATHIONE_IDS)
        or _side_has_any(reaction.right_participants, S_HYDROXYMETHYL_GLUTATHIONE_IDS)
        and _side_has_any(reaction.left_participants, S_FORMYLGLUTATHIONE_IDS)
    )


def _has_pyridoxal_lactone_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for pyridoxal to 4-pyridoxolactone dehydrogenase."""
    return _has_nad_redox_conversion(reaction) and (
        _side_has_any(reaction.left_participants, PYRIDOXAL_IDS)
        and _side_has_any(reaction.right_participants, PYRIDOXOLACTONE_IDS)
        or _side_has_any(reaction.right_participants, PYRIDOXAL_IDS)
        and _side_has_any(reaction.left_participants, PYRIDOXOLACTONE_IDS)
    )


def _has_histidinol_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for two-NAD histidinol oxidation to histidine."""
    return (
        _side_has_any(reaction.left_participants, HISTIDINOL_IDS)
        and _side_has_any(reaction.right_participants, HISTIDINE_IDS)
        and _side_count(reaction.left_participants, {CHEBI_NAD_PLUS}) >= 2
        and _side_count(reaction.right_participants, {CHEBI_NADH}) >= 2
        and _side_has_any(reaction.left_participants, {CHEBI_H2O})
        or _side_has_any(reaction.right_participants, HISTIDINOL_IDS)
        and _side_has_any(reaction.left_participants, HISTIDINE_IDS)
        and _side_count(reaction.right_participants, {CHEBI_NAD_PLUS}) >= 2
        and _side_count(reaction.left_participants, {CHEBI_NADH}) >= 2
        and _side_has_any(reaction.right_participants, {CHEBI_H2O})
    )


def _has_ribitylamino_uracil_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for NADP-linked ribitylamino-uracil dehydrogenase."""
    return (
        _side_has_any(reaction.left_participants, RIBITYLAMINO_URACIL_IDS)
        and _side_has_any(reaction.right_participants, RIBOSYLAMINO_URACIL_IDS)
        and _side_has_any(reaction.left_participants, {CHEBI_NADP_PLUS})
        and _side_has_any(reaction.right_participants, {CHEBI_NADPH})
        or _side_has_any(reaction.right_participants, RIBITYLAMINO_URACIL_IDS)
        and _side_has_any(reaction.left_participants, RIBOSYLAMINO_URACIL_IDS)
        and _side_has_any(reaction.right_participants, {CHEBI_NADP_PLUS})
        and _side_has_any(reaction.left_participants, {CHEBI_NADPH})
    )


def _side_mechanism_counts(participants: list[Participant]) -> tuple[int, int]:
    """Return alcohol and carbonyl evidence counts for substantive participants."""
    alcohols = 0
    carbonyls = 0
    for participant in participants:
        if participant.chebi_id in MECHANISM_SPECTATOR_IDS:
            continue
        alcohols += _participant_pattern_count(participant, ALCOHOL_CARBON_PATTERN)
        carbonyls += _participant_pattern_count(participant, CARBONYL_PRODUCT_PATTERN)
    return alcohols, carbonyls


def _side_has_any(participants: list[Participant], chebi_ids: set[str]) -> bool:
    """Return True when one side has any selected ChEBI identifier."""
    return any(participant.chebi_id in chebi_ids for participant in participants)


def _participants_without_ids(
    participants: list[Participant], chebi_ids: set[str]
) -> list[Participant]:
    """Return participants after removing selected ChEBI identifiers."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in chebi_ids
    ]


def _side_aldehyde_count(participants: list[Participant]) -> int:
    """Return stoichiometric aldehyde count for one reaction side."""
    return sum(
        max(participant.count, 1)
        for participant in participants
        if participant.smiles and is_aldehyde(participant.smiles, participant.chebi_id)
    )


def _side_carboxyl_count(participants: list[Participant]) -> int:
    """Return stoichiometric carboxylate/carboxylic-acid count for one side."""
    return sum(
        _participant_pattern_count(participant, CARBOXYL_PATTERN)
        for participant in participants
    )


def _side_pattern_count(
    participants: list[Participant], pattern: Chem.Mol | None
) -> int:
    """Return stoichiometric pattern count across one reaction side."""
    return sum(
        _participant_pattern_count(participant, pattern) for participant in participants
    )


def _participant_pattern_count(
    participant: Participant, pattern: Chem.Mol | None
) -> int:
    """Count pattern matches in one participant, respecting stoichiometry."""
    mol = participant.get_mol()
    if mol is None or pattern is None:
        return 0
    return len(mol.GetSubstructMatches(pattern)) * max(participant.count, 1)


def _has_nucleotide_sugar_uronate_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for nucleotide sugars oxidized to uronates."""
    if (
        _side_count(
            reaction.left_participants,
            {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS},
        )
        < 2
    ):
        return False
    if _side_count(reaction.right_participants, {CHEBI_NADH, CHEBI_NADPH}) < 2:
        return False
    if not any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    ):
        return False

    left = _substantive_mechanism_participants(reaction.left_participants)
    right = _substantive_mechanism_participants(reaction.right_participants)
    return (
        len(left) == 1
        and len(right) == 1
        and _is_nucleotide_sugar_uronate_pair(left[0], right[0])
    )


def _is_nucleotide_sugar_uronate_pair(
    substrate: Participant, product: Participant
) -> bool:
    """Return True for nucleotide-sugar primary alcohol to uronate oxidation."""
    if substrate.get_mol() is None or product.get_mol() is None:
        return False
    if _atom_count(substrate, 15) < 2 or _atom_count(product, 15) < 2:
        return False
    if _atom_count(substrate, 7) < 2 or _atom_count(product, 7) < 2:
        return False
    if not (_has_ring_oxygen(substrate) and _has_ring_oxygen(product)):
        return False
    if any(
        _atom_count(substrate, atomic_number) != _atom_count(product, atomic_number)
        for atomic_number in (6, 7, 15)
    ):
        return False
    if _atom_count(product, 8) != _atom_count(substrate, 8) + 1:
        return False
    return _participant_pattern_count(product, CARBOXYL_PATTERN) == (
        _participant_pattern_count(substrate, CARBOXYL_PATTERN) + 1
    )


def _has_nucleotide_heterocycle_oxidation(reaction: Reaction) -> bool:
    """Return True for water-coupled NAD(P) nucleotide heterocycle oxidation."""
    return _has_nucleotide_heterocycle_oxidation_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_nucleotide_heterocycle_oxidation_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_nucleotide_heterocycle_oxidation_direction(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for one orientation of nucleotide heterocycle oxidation."""
    if _side_count(substrates, OXIDIZED_NAD_IDS) < 1:
        return False
    if _side_count(products, REDUCED_NAD_IDS) < 1:
        return False
    if not _side_has_any(substrates, {CHEBI_H2O}):
        return False

    substantive_substrates = _substantive_mechanism_participants(substrates)
    substantive_products = _substantive_mechanism_participants(products)
    if len(substantive_substrates) != 1 or len(substantive_products) != 1:
        return False

    substrate = substantive_substrates[0]
    product = substantive_products[0]
    if not (
        _has_only_atoms(substrate, {6, 7, 8, 15})
        and _has_only_atoms(product, {6, 7, 8, 15})
    ):
        return False
    if _atom_count(substrate, 7) < 4 or _atom_count(substrate, 15) < 1:
        return False
    if _ring_oxygen_count(substrate) < 1 or _ring_oxygen_count(product) < 1:
        return False
    return (
        _same_atom_counts(substrate, product, {6, 7, 15})
        and _atom_count(product, 8) == _atom_count(substrate, 8) + 1
    )


def _side_count(participants: list[Participant], chebi_ids: set[str]) -> int:
    """Return stoichiometric count of selected participants on one side."""
    return sum(
        max(participant.count, 1)
        for participant in participants
        if participant.chebi_id in chebi_ids
    )


def _has_cyclic_sugar_aldonate_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for cyclic sugars oxidized to aldonic acids."""
    if _side_count(reaction.left_participants, {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}) < 1:
        return False
    if _side_count(reaction.right_participants, {CHEBI_NADH, CHEBI_NADPH}) < 1:
        return False
    if not any(
        participant.chebi_id == CHEBI_H2O for participant in reaction.left_participants
    ):
        return False

    left = _substantive_mechanism_participants(reaction.left_participants)
    right = _substantive_mechanism_participants(reaction.right_participants)
    return (
        len(left) == 1
        and len(right) == 1
        and _is_cyclic_sugar_aldonate_pair(left[0], right[0])
    )


def _is_cyclic_sugar_aldonate_pair(
    substrate: Participant, product: Participant
) -> bool:
    """Return True for cyclic sugar hemiacetal oxidation to an aldonic acid."""
    if not _is_small_cyclic_sugar_or_n_acetyl_aminosugar(substrate):
        return False
    if not _has_only_atoms(product, {6, 7, 8}):
        return False
    if _atom_count(product, 6) != _atom_count(substrate, 6):
        return False
    if _atom_count(product, 7) != _atom_count(substrate, 7):
        return False
    if _atom_count(product, 8) != _atom_count(substrate, 8) + 1:
        return False
    return _participant_pattern_count(product, CARBOXYL_PATTERN) == (
        _participant_pattern_count(substrate, CARBOXYL_PATTERN) + 1
    )


def _is_acyclic_aldose_aldonolactone_pair(
    substrate: Participant, product: Participant
) -> bool:
    """Return True for an acyclic aldose and formula-matched aldonolactone."""
    if not (_is_small_acyclic_aldose(substrate) and _is_cyclic_aldonolactone(product)):
        return False
    return all(
        _atom_count(substrate, atomic_number) == _atom_count(product, atomic_number)
        for atomic_number in (6, 8)
    )


def _has_polyol_to_cyclic_sugar_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for acyclic sugar alcohols oxidized to cyclic sugars."""
    left = _substantive_mechanism_participants(reaction.left_participants)
    right = _substantive_mechanism_participants(reaction.right_participants)
    if len(left) != 1 or len(right) != 1:
        return False
    return _is_polyol_cyclic_sugar_pair(
        left[0], right[0]
    ) or _is_polyol_cyclic_sugar_pair(right[0], left[0])


def _has_cyclic_hemiacetal_forming_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for NAD(P)-linked redox forming a cyclic hemiacetal."""
    return _has_cyclic_hemiacetal_forming_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_cyclic_hemiacetal_forming_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_cyclic_hemiacetal_forming_direction(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for one orientation of cyclic hemiacetal-forming redox."""
    if _side_count(substrates, OXIDIZED_NAD_IDS) < 1:
        return False
    if _side_count(products, REDUCED_NAD_IDS) < 1:
        return False

    substantive_substrates = _substantive_mechanism_participants(substrates)
    substantive_products = _substantive_mechanism_participants(products)
    if len(substantive_substrates) != 1 or len(substantive_products) != 1:
        return False

    substrate = substantive_substrates[0]
    product = substantive_products[0]
    if not _same_atom_counts(substrate, product, {6, 7, 8, 15, 16}):
        return False
    if _participant_pattern_count(substrate, CYCLIC_HEMIACETAL_PATTERN) != 0:
        return False
    if _participant_pattern_count(product, CYCLIC_HEMIACETAL_PATTERN) < 1:
        return False
    return _ring_oxygen_count(product) > _ring_oxygen_count(substrate) and _ring_count(
        product
    ) > _ring_count(substrate)


def _has_aromatizing_polyphenol_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for NAD(P)-linked hydroxy-ketone aromatization."""
    return _has_aromatizing_polyphenol_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_aromatizing_polyphenol_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_aromatizing_polyphenol_direction(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for one orientation of aromatizing polyphenol redox."""
    if _side_count(substrates, OXIDIZED_NAD_IDS) < 1:
        return False
    if _side_count(products, REDUCED_NAD_IDS) < 1:
        return False

    substantive_substrates = _substantive_mechanism_participants(substrates)
    substantive_products = _substantive_mechanism_participants(products)
    if len(substantive_substrates) != 1 or len(substantive_products) != 1:
        return False

    substrate = substantive_substrates[0]
    product = substantive_products[0]
    if not (_has_only_atoms(substrate, {6, 8}) and _has_only_atoms(product, {6, 8})):
        return False
    if not _same_atom_counts(substrate, product, {6, 8}):
        return False
    if _atom_count(substrate, 6) < 8:
        return False
    if _ring_count(substrate) < 2 or _ring_count(product) < 2:
        return False
    if _participant_pattern_count(substrate, ALCOHOL_CARBON_PATTERN) < 1:
        return False
    if _participant_pattern_count(substrate, KETONE_PATTERN) < 1:
        return False
    if _participant_pattern_count(product, ALCOHOL_CARBON_PATTERN) != 0:
        return False
    if _participant_pattern_count(product, KETONE_PATTERN) != 0:
        return False
    if _participant_pattern_count(product, PHENOL_PATTERN) < (
        _participant_pattern_count(substrate, PHENOL_PATTERN) + 2
    ):
        return False
    return _aromatic_carbon_count(product) == _atom_count(
        product, 6
    ) and _aromatic_carbon_count(substrate) < _aromatic_carbon_count(product)


def _has_cyclic_hemiacetal_pyranone_dehydrogenase(reaction: Reaction) -> bool:
    """Return True for NAD(P)-linked cyclic hemiacetal to pyranone redox."""
    return _has_cyclic_hemiacetal_pyranone_direction(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_cyclic_hemiacetal_pyranone_direction(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_cyclic_hemiacetal_pyranone_direction(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    """Return True for one orientation of cyclic hemiacetal pyranone redox."""
    if _side_count(substrates, OXIDIZED_NAD_IDS) < 1:
        return False
    if _side_count(products, REDUCED_NAD_IDS) < 1:
        return False

    substantive_substrates = _substantive_mechanism_participants(substrates)
    substantive_products = _substantive_mechanism_participants(products)
    if len(substantive_substrates) != 1 or len(substantive_products) != 1:
        return False

    substrate = substantive_substrates[0]
    product = substantive_products[0]
    if not (_has_only_atoms(substrate, {6, 8}) and _has_only_atoms(product, {6, 8})):
        return False
    if not _same_atom_counts(substrate, product, {6, 8}):
        return False
    if _participant_pattern_count(substrate, CYCLIC_HEMIACETAL_PATTERN) < 1:
        return False
    if _participant_pattern_count(product, CYCLIC_HEMIACETAL_PATTERN) != 0:
        return False
    if _participant_pattern_count(substrate, ALCOHOL_CARBON_PATTERN) < 1:
        return False
    if _participant_pattern_count(product, ALCOHOL_CARBON_PATTERN) != 0:
        return False
    left_carboxyls = _participant_pattern_count(substrate, CARBOXYL_PATTERN)
    right_carboxyls = _participant_pattern_count(product, CARBOXYL_PATTERN)
    return (
        left_carboxyls == right_carboxyls
        and right_carboxyls >= 2
        and _ring_oxygen_count(substrate) == _ring_oxygen_count(product)
        and _ring_oxygen_count(product) >= 1
        and _ring_count(substrate) == _ring_count(product)
    )


def _has_nad_redox_conversion(reaction: Reaction) -> bool:
    """Return True when NAD(P)+ and NAD(P)H are on opposite sides."""
    oxidized = {CHEBI_NAD_PLUS, CHEBI_NADP_PLUS}
    reduced = {CHEBI_NADH, CHEBI_NADPH}
    return (
        _side_has_any(reaction.left_participants, oxidized)
        and _side_has_any(reaction.right_participants, reduced)
        or _side_has_any(reaction.left_participants, reduced)
        and _side_has_any(reaction.right_participants, oxidized)
    )


def _substantive_mechanism_participants(
    participants: list[Participant],
) -> list[Participant]:
    """Return participants after removing cofactors and solvent bookkeeping."""
    return [
        participant
        for participant in participants
        if participant.chebi_id not in MECHANISM_SPECTATOR_IDS
    ]


def _is_polyol_cyclic_sugar_pair(donor: Participant, product: Participant) -> bool:
    """Return True for an acyclic polyol and formula-matched cyclic sugar."""
    if not _is_small_acyclic_polyol_or_phosphate(donor):
        return False
    if not _is_cyclic_sugar_or_phosphate(product):
        return False
    return all(
        _atom_count(donor, atomic_number) == _atom_count(product, atomic_number)
        for atomic_number in (6, 8, 15)
    )


def _is_small_acyclic_polyol_or_phosphate(participant: Participant) -> bool:
    """Return True for a C4-C7 acyclic polyol, optionally monophosphorylated."""
    mol = participant.get_mol()
    if mol is None:
        return False
    carbon_count = _atom_count(participant, 6)
    oxygen_count = _atom_count(participant, 8)
    phosphorus_count = _atom_count(participant, 15)
    if carbon_count < 4 or carbon_count > 7 or phosphorus_count > 1:
        return False
    if oxygen_count != carbon_count + 3 * phosphorus_count:
        return False
    if any(atom.GetAtomicNum() not in {6, 8, 15} for atom in mol.GetAtoms()):
        return False
    if any(atom.IsInRing() for atom in mol.GetAtoms()):
        return False
    if _participant_pattern_count(participant, ALCOHOL_CARBON_PATTERN) < 2:
        return False
    smiles = participant.smiles or ""
    return not (
        is_aldehyde(smiles, participant.chebi_id)
        or is_ketone(smiles, participant.chebi_id)
    )


def _is_small_acyclic_aldose(participant: Participant) -> bool:
    """Return True for a C4-C7 acyclic aldose."""
    mol = participant.get_mol()
    if mol is None:
        return False
    carbon_count = _atom_count(participant, 6)
    oxygen_count = _atom_count(participant, 8)
    if carbon_count < 4 or carbon_count > 7 or oxygen_count != carbon_count:
        return False
    if not _has_only_atoms(participant, {6, 8}):
        return False
    if any(atom.IsInRing() for atom in mol.GetAtoms()):
        return False
    if not participant.smiles or not is_aldehyde(
        participant.smiles, participant.chebi_id
    ):
        return False
    return _participant_pattern_count(participant, ALCOHOL_CARBON_PATTERN) >= 3


def _is_cyclic_aldonolactone(participant: Participant) -> bool:
    """Return True for a small cyclic aldonolactone."""
    carbon_count = _atom_count(participant, 6)
    oxygen_count = _atom_count(participant, 8)
    if carbon_count < 4 or carbon_count > 7 or oxygen_count != carbon_count:
        return False
    return (
        _has_only_atoms(participant, {6, 8})
        and _has_ring_oxygen(participant)
        and _participant_pattern_count(participant, LACTONE_PATTERN) >= 1
        and _participant_pattern_count(participant, ALCOHOL_CARBON_PATTERN) >= 2
    )


def _is_cyclic_sugar_or_phosphate(participant: Participant) -> bool:
    """Return True for a cyclic C4-C7 sugar, optionally monophosphorylated."""
    mol = participant.get_mol()
    if mol is None:
        return False
    carbon_count = _atom_count(participant, 6)
    oxygen_count = _atom_count(participant, 8)
    phosphorus_count = _atom_count(participant, 15)
    if carbon_count < 4 or carbon_count > 7 or phosphorus_count > 1:
        return False
    if oxygen_count != carbon_count + 3 * phosphorus_count:
        return False
    if any(atom.GetAtomicNum() not in {6, 8, 15} for atom in mol.GetAtoms()):
        return False
    return (
        _has_ring_oxygen(participant)
        and _participant_pattern_count(participant, ALCOHOL_CARBON_PATTERN) >= 2
    )


def _is_small_cyclic_sugar_or_n_acetyl_aminosugar(participant: Participant) -> bool:
    """Return True for small cyclic sugars and N-acetyl amino sugars."""
    if not _has_only_atoms(participant, {6, 7, 8}):
        return False
    carbon_count = _atom_count(participant, 6)
    nitrogen_count = _atom_count(participant, 7)
    if carbon_count < 4 or carbon_count > 8 or nitrogen_count > 1:
        return False
    if (
        carbon_count == 8
        and _participant_pattern_count(participant, AMIDE_PATTERN) != 1
    ):
        return False
    return (
        _has_ring_oxygen(participant)
        and _participant_pattern_count(participant, ALCOHOL_CARBON_PATTERN) >= 2
    )


def _has_only_atoms(participant: Participant, atomic_numbers: set[int]) -> bool:
    """Return True when every atom belongs to the allowed set."""
    mol = participant.get_mol()
    if mol is None:
        return False
    return all(atom.GetAtomicNum() in atomic_numbers for atom in mol.GetAtoms())


def _has_ring_oxygen(participant: Participant) -> bool:
    """Return True when a participant has an oxygen atom in a ring."""
    mol = participant.get_mol()
    if mol is None:
        return False
    return any(atom.GetAtomicNum() == 8 and atom.IsInRing() for atom in mol.GetAtoms())


def _ring_oxygen_count(participant: Participant) -> int:
    """Return the count of ring oxygen atoms in a participant."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(
        1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == 8 and atom.IsInRing()
    )


def _ring_count(participant: Participant) -> int:
    """Return the participant ring count."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return mol.GetRingInfo().NumRings()


def _atom_count(participant: Participant, atomic_number: int) -> int:
    """Return the atom count for one participant molecule."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(1 for atom in mol.GetAtoms() if atom.GetAtomicNum() == atomic_number)


def _aromatic_carbon_count(participant: Participant) -> int:
    """Return the count of aromatic carbon atoms in a participant."""
    mol = participant.get_mol()
    if mol is None:
        return 0
    return sum(
        1
        for atom in mol.GetAtoms()
        if atom.GetAtomicNum() == 6 and atom.GetIsAromatic()
    )


def _same_atom_counts(
    left: Participant, right: Participant, atomic_numbers: set[int]
) -> bool:
    """Return True when selected heavy-atom counts match across two participants."""
    return all(
        _atom_count(left, atomic_number) == _atom_count(right, atomic_number)
        for atomic_number in atomic_numbers
    )


def _supported_alcohol_dehydrogenase_child_context(
    reaction: Reaction,
) -> ClassificationResult:
    """Return supported exact alcohol dehydrogenase child context, if present."""
    from autarch.ontology.alcohol_dehydrogenase_nad import AlcoholDehydrogenaseNAD
    from autarch.ontology.alcohol_dehydrogenase_nad_p import AlcoholDehydrogenaseNADP

    for child in (AlcoholDehydrogenaseNAD(), AlcoholDehydrogenaseNADP()):
        result = child.check_membership(reaction)
        if result.is_member:
            return result
    return ClassificationResult(
        is_member=False,
        explanation="No supported alcohol dehydrogenase child context detected",
    )
