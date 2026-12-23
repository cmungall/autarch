"""transferring one-carbon groups."""

from rdkit import Chem

from autarch.datamodel import ClassificationResult, Participant, Reaction
from autarch.ontology.ec_prefix_aggregate import ExplicitEcAggregate
from autarch.ontology.caffeine_synthase import CaffeineSynthase
from autarch.ontology.carboxyl_or_carbamoyltransferase import (
    CarboxylOrCarbamoyltransferase,
)
from autarch.ontology.demethylmenaquinone_methyltransferase import (
    DemethylmenaquinoneMethyltransferase,
)
from autarch.ontology.five_methyltetrahydropteroyltriglutamate_homocysteine_s_methyltransferase import (
    FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
)
from autarch.ontology.gibberellin_a4_carboxyl_methyltransferase import (
    GibberellinA4CarboxylMethyltransferase,
)
from autarch.ontology.gibberellin_a9_o_methyltransferase import (
    GibberellinA9OMethyltransferase,
)
from autarch.ontology.hydroxymethyl_formyl_and_related_transferase import (
    HydroxymethylFormylAndRelatedTransferase,
)
from autarch.ontology.l_histidine_n_alpha_methyltransferase import (
    LHistidineNAlphaMethyltransferase,
)
from autarch.ontology.methionine_s_methyltransferase import MethionineSMethyltransferase
from autarch.ontology.methoxylated_aromatic_compound_corrinoid_protein_co_methyltransferase import (
    MethoxylatedAromaticCompoundCorrinoidProteinCoMethyltransferase,
)
from autarch.ontology.methyl_co_iii_methylamine_specific_corrinoid_protein_coenzyme_m_methyltransferase_activity import (
    MethylCoIIIMethylamineSpecificCorrinoidProteinCoenzymeMMethyltransferaseActivity,
)
from autarch.ontology.methyltransferase import Methyltransferase
from autarch.ontology.nicotinamide_n_methyltransferase import (
    NicotinamideNMethyltransferase,
)
from autarch.ontology.n_methyltransferase import NMethyltransferase
from autarch.ontology.o_methyltransferase import OMethyltransferase
from autarch.ontology.phosphoethanolamine_n_methyltransferase import (
    PhosphoethanolamineNMethyltransferase,
)
from autarch.ontology.precorrin_3b_c17_methyltransferase import (
    Precorrin3BC17Methyltransferase,
)
from autarch.ontology.protein_methyltransferase_activity import (
    ProteinMethyltransferaseActivity,
)
from autarch.ontology.rrna_small_subunit_pseudouridine_methyltransferase_nep1 import (
    RRNASmallSubunitPseudouridineMethyltransferaseNep1,
)
from autarch.ontology.rs1_benzyl_1234_tetrahydroisoquinoline_n_methyltransferase import (
    RS1Benzyl1234TetrahydroisoquinolineNMethyltransferase,
)
from autarch.ontology.ten_hydroxydihydrosanguinarine_10_o_methyltransferase import (
    TenHydroxydihydrosanguinarine10OMethyltransferase,
)
from autarch.ontology.tocopherol_c_methyltransferase import TocopherolCMethyltransferase
from autarch.ontology.trimethylsulfonium_tetrahydrofolate_n_methyltransferase import (
    TrimethylsulfoniumTetrahydrofolateNMethyltransferase,
)
from autarch.ontology.trna_cytidine_5_methyltransferase import (
    TRNACytidine5Methyltransferase,
)
from autarch.ontology.tyramine_n_methyltransferase import TyramineNMethyltransferase

CHEBI_ARGININE = "CHEBI:32682"
CHEBI_COENZYME_M = "CHEBI:58319"
CHEBI_COI_CORRINOID = "CHEBI:85033"
CHEBI_DIHYDROFOLATE = "CHEBI:57451"
CHEBI_DIMETHYLAMINE = "CHEBI:58040"
CHEBI_H_PLUS = "CHEBI:15378"
CHEBI_H2O = "CHEBI:15377"
CHEBI_METHANOL = "CHEBI:17790"
CHEBI_METHANOL_COI_CORRINOID = "CHEBI:60494"
CHEBI_METHANOL_METHYL_CORRINOID = "CHEBI:16379"
CHEBI_METHANETHIOL = "CHEBI:16007"
CHEBI_METHYL_COM = "CHEBI:58286"
CHEBI_METHYL_THF = "CHEBI:18608"
CHEBI_METHYLAMINE = "CHEBI:59338"
CHEBI_METHYL_CORRINOID = "CHEBI:85035"
CHEBI_METHYLENE_THF = "CHEBI:15636"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_NADH = "CHEBI:57945"
CHEBI_NADPH = "CHEBI:57783"
CHEBI_NADP_PLUS = "CHEBI:58349"
CHEBI_NAD_PLUS = "CHEBI:57540"
CHEBI_NH4 = "CHEBI:28938"
CHEBI_ORNITHINE = "CHEBI:46911"
CHEBI_SE_METHYL_SELENOCYSTEINE = "CHEBI:58531"
CHEBI_SELENOCYSTEINE = "CHEBI:57843"
CHEBI_HYDROSULFIDE = "CHEBI:29919"
CHEBI_S_METHYL_METHIONINE = "CHEBI:58252"
CHEBI_THF = "CHEBI:57453"
CHEBI_TRIMETHYLAMINE = "CHEBI:58389"

COI_CORRINOID_IDS = {CHEBI_COI_CORRINOID, CHEBI_METHANOL_COI_CORRINOID}
METHYL_CORRINOID_IDS = {
    CHEBI_METHYL_CORRINOID,
    CHEBI_METHANOL_METHYL_CORRINOID,
}

_METHYL_CARBON = Chem.MolFromSmarts("[CH3]")
_IGNORED_METHYLATION_COFATORS = {
    CHEBI_H_PLUS,
    CHEBI_NADH,
    CHEBI_NADPH,
    CHEBI_NADP_PLUS,
    CHEBI_NAD_PLUS,
}


class TransferringOneCarbonGroups(ExplicitEcAggregate):
    """transferring one-carbon groups."""

    EC_NUMBER_PREFIX = "2.1.-.-"
    CHILD_CLASSES = (
        CaffeineSynthase,
        DemethylmenaquinoneMethyltransferase,
        FiveMethyltetrahydropteroyltriglutamateHomocysteineSMethyltransferase,
        GibberellinA4CarboxylMethyltransferase,
        GibberellinA9OMethyltransferase,
        LHistidineNAlphaMethyltransferase,
        MethionineSMethyltransferase,
        MethoxylatedAromaticCompoundCorrinoidProteinCoMethyltransferase,
        MethylCoIIIMethylamineSpecificCorrinoidProteinCoenzymeMMethyltransferaseActivity,
        NicotinamideNMethyltransferase,
        PhosphoethanolamineNMethyltransferase,
        Precorrin3BC17Methyltransferase,
        RRNASmallSubunitPseudouridineMethyltransferaseNep1,
        RS1Benzyl1234TetrahydroisoquinolineNMethyltransferase,
        TRNACytidine5Methyltransferase,
        TenHydroxydihydrosanguinarine10OMethyltransferase,
        TocopherolCMethyltransferase,
        TrimethylsulfoniumTetrahydrofolateNMethyltransferase,
        TyramineNMethyltransferase,
        NMethyltransferase,
        OMethyltransferase,
        CarboxylOrCarbamoyltransferase,
        HydroxymethylFormylAndRelatedTransferase,
        ProteinMethyltransferaseActivity,
        Methyltransferase,
    )

    @classmethod
    def supports_evaluation(cls, reaction: Reaction) -> bool:
        return super().supports_evaluation(
            reaction
        ) or _has_parent_one_carbon_fallback(reaction)

    def check_membership_impl(self, reaction: Reaction) -> ClassificationResult:
        child_result = super().check_membership_impl(reaction)
        if child_result.is_member:
            return child_result

        if _has_methylene_thf_methylation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="transferase transferring one-carbon groups: methylene-THF methylates a non-folate acceptor",
            )

        if _has_arginine_amidino_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="transferase transferring one-carbon groups: arginine amidino group transferred to an acceptor, releasing ornithine",
            )

        if _has_corrinoid_methyl_transfer(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="transferase transferring one-carbon groups: corrinoid carrier mediates methyl transfer",
            )

        if _has_demethylated_small_donor_methylation(reaction):
            return ClassificationResult(
                is_member=True,
                explanation="transferase transferring one-carbon groups: small methyl donor is demethylated while an acceptor gains a methyl group",
            )

        return child_result


def _has_parent_one_carbon_fallback(reaction: Reaction) -> bool:
    return (
        _has_methylene_thf_methylation(reaction)
        or _has_arginine_amidino_transfer(reaction)
        or _has_corrinoid_methyl_transfer(reaction)
        or _has_demethylated_small_donor_methylation(reaction)
    )


def _has_methylene_thf_methylation(reaction: Reaction) -> bool:
    """Return True for methylene-THF donation to a methylated acceptor."""
    return _has_directed_methylene_thf_methylation(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_directed_methylene_thf_methylation(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_directed_methylene_thf_methylation(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    return (
        any(_is_methylene_thf(participant) for participant in substrates)
        and any(_is_demethylated_folate(participant) for participant in products)
        and _nonfolate_methyl_count(products) > _nonfolate_methyl_count(substrates)
    )


def _is_methylene_thf(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id == CHEBI_METHYLENE_THF or (
        "methylene" in name and "tetrahydrofolate" in name
    )


def _is_demethylated_folate(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in {CHEBI_DIHYDROFOLATE, CHEBI_THF} or (
        ("dihydrofolate" in name or "tetrahydrofolate" in name)
        and "methyl" not in name
        and "methylene" not in name
    )


def _is_one_carbon_folate(participant: Participant) -> bool:
    return _is_methylene_thf(participant) or _is_demethylated_folate(participant)


def _nonfolate_methyl_count(participants: list[Participant]) -> int:
    count = 0
    for participant in participants:
        if (
            participant.chebi_id in _IGNORED_METHYLATION_COFATORS
            or _is_one_carbon_folate(participant)
        ):
            continue
        mol = participant.get_mol()
        if mol is not None and _METHYL_CARBON is not None:
            count += len(mol.GetSubstructMatches(_METHYL_CARBON))
        count += _methyl_name_count(participant)
    return count


def _methyl_name_count(participant: Participant) -> int:
    name = (participant.name or "").lower()
    name = name.replace("methylene", "")
    name = name.replace("methionine", "")
    return name.count("methyl")


def _has_arginine_amidino_transfer(reaction: Reaction) -> bool:
    """Return True for arginine-to-ornithine amidino/guanidino transfer."""
    return _has_directed_arginine_amidino_transfer(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_directed_arginine_amidino_transfer(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_directed_arginine_amidino_transfer(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    return (
        any(_is_arginine(participant) for participant in substrates)
        and any(_is_ornithine(participant) for participant in products)
        and any(_is_non_arginine_guanidino_product(participant) for participant in products)
    )


def _is_arginine(participant: Participant) -> bool:
    return participant.chebi_id == CHEBI_ARGININE or "arginine" in (
        participant.name or ""
    ).lower()


def _is_ornithine(participant: Participant) -> bool:
    return participant.chebi_id == CHEBI_ORNITHINE or "ornithine" in (
        participant.name or ""
    ).lower()


def _is_non_arginine_guanidino_product(participant: Participant) -> bool:
    if _is_arginine(participant) or _is_ornithine(participant):
        return False
    name = (participant.name or "").lower()
    return "guanidino" in name or "amidino" in name


def _has_corrinoid_methyl_transfer(reaction: Reaction) -> bool:
    """Return True for methyl transfer through a Co(I)/methyl-Co(III) carrier."""
    return (
        _has_corrinoid_methyl_loading(
            reaction.left_participants,
            reaction.right_participants,
        )
        or _has_corrinoid_methyl_loading(
            reaction.right_participants,
            reaction.left_participants,
        )
        or _has_methyl_corrinoid_donation(
            reaction.left_participants,
            reaction.right_participants,
        )
        or _has_methyl_corrinoid_donation(
            reaction.right_participants,
            reaction.left_participants,
        )
    )


def _has_corrinoid_methyl_loading(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    return (
        any(_is_coi_corrinoid(participant) for participant in substrates)
        and any(_is_methyl_corrinoid(participant) for participant in products)
        and _has_demethylated_donor_pair(substrates, products)
    )


def _has_methyl_corrinoid_donation(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    return (
        any(_is_methyl_corrinoid(participant) for participant in substrates)
        and any(_is_coi_corrinoid(participant) for participant in products)
        and (
            _has_participant(substrates, CHEBI_COENZYME_M, "coenzyme m")
            and _has_participant(products, CHEBI_METHYL_COM, "methyl-coenzyme m")
            or _has_participant(substrates, CHEBI_THF, "tetrahydrofolate")
            and _has_participant(products, CHEBI_METHYL_THF, "methyl")
            and _has_participant(products, CHEBI_METHYL_THF, "tetrahydrofolate")
        )
    )


def _has_demethylated_donor_pair(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    return (
        _has_participant(substrates, CHEBI_METHYLAMINE, "methylamine")
        and _has_participant(products, CHEBI_NH4, "ammonium")
        or _has_participant(substrates, CHEBI_DIMETHYLAMINE, "dimethylamine")
        and _has_participant(products, CHEBI_METHYLAMINE, "methylamine")
        or _has_participant(substrates, CHEBI_TRIMETHYLAMINE, "trimethylamine")
        and _has_participant(products, CHEBI_DIMETHYLAMINE, "dimethylamine")
        or _has_participant(substrates, CHEBI_METHANOL, "methanol")
        and _has_participant(products, CHEBI_H2O, "h2o")
    )


def _is_coi_corrinoid(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in COI_CORRINOID_IDS or name.startswith("co(i)-")


def _is_methyl_corrinoid(participant: Participant) -> bool:
    name = (participant.name or "").lower()
    return participant.chebi_id in METHYL_CORRINOID_IDS or name.startswith(
        "methyl-co("
    )


def _has_participant(
    participants: list[Participant],
    chebi_id: str,
    name_marker: str,
) -> bool:
    return any(
        participant.chebi_id == chebi_id
        or name_marker in (participant.name or "").lower()
        for participant in participants
    )


def _has_demethylated_small_donor_methylation(reaction: Reaction) -> bool:
    """Return True when a small methyl donor is demethylated onto an acceptor."""
    return _has_directed_demethylated_small_donor_methylation(
        reaction.left_participants,
        reaction.right_participants,
    ) or _has_directed_demethylated_small_donor_methylation(
        reaction.right_participants,
        reaction.left_participants,
    )


def _has_directed_demethylated_small_donor_methylation(
    substrates: list[Participant],
    products: list[Participant],
) -> bool:
    donor_pairs = (
        (CHEBI_METHYLAMINE, "methylamine", CHEBI_NH4, "ammonium"),
        (CHEBI_METHANETHIOL, "methanethiol", CHEBI_HYDROSULFIDE, "sulfide"),
        (
            CHEBI_S_METHYL_METHIONINE,
            "s-methyl-l-methionine",
            CHEBI_METHIONINE,
            "methionine",
        ),
    )
    for donor_id, donor_marker, product_id, product_marker in donor_pairs:
        if not (
            _has_participant(substrates, donor_id, donor_marker)
            and _has_participant(products, product_id, product_marker)
        ):
            continue
        if _methyl_count_excluding(substrates, donor_id, donor_marker) < _methyl_count_excluding(
            products,
            product_id,
            product_marker,
        ):
            return True
    return False


def _methyl_count_excluding(
    participants: list[Participant],
    ignored_chebi_id: str,
    ignored_name_marker: str,
) -> int:
    return _nonfolate_methyl_count(
        [
            participant
            for participant in participants
            if participant.chebi_id != ignored_chebi_id
            and ignored_name_marker not in (participant.name or "").lower()
        ]
    )
