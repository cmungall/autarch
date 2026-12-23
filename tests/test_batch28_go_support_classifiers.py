"""Focused tests for the next cache-backed GO support batch."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_DIPHOSPHATE, CHEBI_H2O, CHEBI_H_PLUS, CHEBI_O2
from autarch.ontology.abc_type_transporter_activity import ABCTypeTransporterActivity
from autarch.ontology.alcohol_dehydrogenase_nad import AlcoholDehydrogenaseNAD
from autarch.ontology.alcohol_dehydrogenase_nad_or_nadp import (
    AlcoholDehydrogenaseNADOrNADP,
)
from autarch.ontology.alcohol_dehydrogenase_nad_p import AlcoholDehydrogenaseNADP
from autarch.ontology.aldehyde_ketone_transferase import AldehydeKetoneTransferase
from autarch.ontology.aminoacyl_trna_ligase import AminoacylTRNALigase
from autarch.ontology.ammonia_lyase import AmmoniaLyase
from autarch.ontology.amine_n_methyltransferase_activity import (
    AmineNMethyltransferaseActivity,
)
from autarch.ontology.antioxidant_activity import AntioxidantActivity
from autarch.ontology.atp_dependent_activity import ATPDependentActivity
from autarch.ontology.aureusidin_synthase_activity import AureusidinSynthaseActivity
from autarch.ontology.carbon_nitrogen_lyase import CarbonNitrogenLyase
from autarch.ontology.carbon_oxygen_lyase import CarbonOxygenLyase
from autarch.ontology.carbohydrate_transmembrane_transporter_activity import (
    CarbohydrateTransmembraneTransporterActivity,
)
from autarch.ontology.disulfide_oxidoreductase_activity import (
    DisulfideOxidoreductaseActivity,
)
from autarch.ontology.feruloyl_coa_hydratase_lyase_activity import (
    FeruloylCoAHydrataseLyaseActivity,
)
from autarch.ontology.glyceollin_synthase_activity import GlyceollinSynthaseActivity
from autarch.ontology.hydrolase_acting_on_carbon_carbon_bonds import (
    HydrolaseActingOnCarbonCarbonBonds,
)
from autarch.ontology.hydrolase_acting_on_carbon_carbon_bonds_in_ketonic_substances import (
    HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances,
)
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBonds,
)
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_linear_amides import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides,
)
from autarch.ontology.hydrolase_acting_on_carbon_nitrogen_but_not_peptide_bonds_in_linear_amidines import (
    HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmidines,
)
from autarch.ontology.hydrolase_acting_on_carbon_sulfur_bonds import (
    HydrolaseActingOnCarbonSulfurBonds,
)
from autarch.ontology.hydrolase_acting_on_phosphorus_nitrogen_bonds import (
    HydrolaseActingOnPhosphorusNitrogenBonds,
)
from autarch.ontology.hydro_lyase import HydroLyase
from autarch.ontology.deaminase import Deaminase
from autarch.ontology.intramolecular_oxidoreductase import IntramolecularOxidoreductase
from autarch.ontology.intramolecular_oxidoreductase_interconverting_aldoses_and_ketoses import (
    IntramolecularOxidoreductaseInterconvertingAldosesAndKetoses,
)
from autarch.ontology.intramolecular_oxidoreductase_transposing_c_c_bonds import (
    IntramolecularOxidoreductaseTransposingCCBonds,
)
from autarch.ontology.limonene_12_monooxygenase_nadh_or_nadph_activity import (
    Limonene12MonooxygenaseNADHOrNADPHActivity,
)
from autarch.ontology.ligase_forming_carbon_nitrogen_bonds import (
    LigaseFormingCarbonNitrogenBonds,
)
from autarch.ontology.ligase_forming_phosphoric_ester_bonds import (
    LigaseFormingPhosphoricEsterBonds,
)
from autarch.ontology.lyases_acting_on_amides_amidines_etc import (
    LyasesActingOnAmidesAmidinesEtc,
)
from autarch.ontology.methyl_co_iii_methylamine_specific_corrinoid_protein_coenzyme_m_methyltransferase_activity import (
    MethylCoIIIMethylamineSpecificCorrinoidProteinCoenzymeMMethyltransferaseActivity,
)
from autarch.ontology.methyltransferase import Methyltransferase
from autarch.ontology.oxidoreductase_acting_on_a_sulfur_group_of_donors import (
    OxidoreductaseActingOnASulfurGroupOfDonors,
)
from autarch.ontology.oxidoreductase_acting_on_a_sulfur_group_of_donors_nad_p_as_acceptor import (
    OxidoreductaseActingOnASulfurGroupOfDonorsNADPAsAcceptor,
)
from autarch.ontology.oxidoreductase_acting_on_ch_or_ch2_groups import (
    OxidoreductaseActingOnCHOrCH2Groups,
)
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh2_group_of_donors import (
    OxidoreductaseActingOnTheCHNH2GroupOfDonors,
)
from autarch.ontology.oxidoreductase_forming_x_y_bond import (
    OxidoreductaseFormingXYBond,
)
from autarch.ontology.pentosyltransferase import Pentosyltransferase
from autarch.ontology.prenyltransferase import CHEBI_FPP, Prenyltransferase
from autarch.ontology.rna_methyltransferase import RNAMethyltransferase
from autarch.ontology.s_adenosylmethionine_dependent_methyltransferase import (
    SAdenosylmethionineDependentMethyltransferase,
)
from autarch.ontology.s_methyltransferase import SMethyltransferase
from autarch.ontology.transaminase import Transaminase
from autarch.ontology.transferase_transferring_alkyl_or_aryl_other_than_methyl_groups import (
    TransferaseTransferringAlkylOrArylOtherThanMethylGroups,
)
from autarch.ontology.transferase_transferring_nitrogenous_groups import (
    TransferaseTransferringNitrogenousGroups,
)
from autarch.ontology.transferase_transferring_one_carbon_groups import (
    TransferaseTransferringOneCarbonGroups,
)
from autarch.ontology.trna_methyltransferase import TRNAMethyltransferase

CHEBI_LIMONENE_S = "CHEBI:15383"
CHEBI_LIMONENE_EPOXIDE = "CHEBI:16431"
CHEBI_METHYL_CORRINOID = "CHEBI:85035"
CHEBI_CORRINOID_CO_I = "CHEBI:85033"
CHEBI_COENZYME_M = "CHEBI:58319"
CHEBI_METHYL_COM = "CHEBI:58286"
CHEBI_HOMOCYSTEINE = "CHEBI:58199"
CHEBI_METHIONINE = "CHEBI:57844"
CHEBI_AUREUSIDIN_SUBSTRATE = "CHEBI:77622"
CHEBI_AUREUSIDIN_PRODUCT = "CHEBI:66905"
CHEBI_GLYCEOLLIN_SUBSTRATE = "CHEBI:50036"
CHEBI_GLYCEOLLIN_PRODUCT = "CHEBI:16470"
CHEBI_REDUCED_HEMOPROTEIN_REDUCTASE = "CHEBI:57618"
CHEBI_OXIDIZED_HEMOPROTEIN_REDUCTASE = "CHEBI:58210"
CHEBI_CAFFEOYL_COA = "CHEBI:87136"
CHEBI_DIHYDROXYBENZALDEHYDE = "CHEBI:50205"
CHEBI_ACETYL_COA = "CHEBI:57288"
CHEBI_GENERIC_PRIMARY_AMINE = "CHEBI:65296"
CHEBI_GENERIC_METHYLATED_AMINE = "CHEBI:131823"
CHEBI_SAM_ZWITTERION = "CHEBI:59789"
CHEBI_SAH_ZWITTERION = "CHEBI:57856"
CHEBI_METHYLTHIOADENOSINE = "CHEBI:17509"
CHEBI_HOMOSERINE_LACTONE = "CHEBI:58633"
CHEBI_O_ACETYL_L_SERINE = "CHEBI:58340"
CHEBI_L_SERINE = "CHEBI:33384"
CHEBI_ACETATE = "CHEBI:30089"


class ParticipantInput(TypedDict, total=False):
    chebi_id: str
    smiles: str
    inchi: str
    name: str
    count: int


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    chebi_to_smiles = json.loads(Path("cache/chebi_smiles.json").read_text())
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] == rhea_id:
            reaction = term["reaction"]
            left_participants = []
            right_participants = []
            for participant in reaction["left_participants"]:
                chebi_id = participant.get("chebi_id")
                smiles = participant.get("smiles") or (
                    chebi_to_smiles.get(chebi_id) if chebi_id else None
                )
                left_participants.append(
                    Participant(
                        chebi_id=chebi_id,
                        smiles=smiles,
                        inchi=participant.get("inchi"),
                        count=participant.get("count", 1),
                        location=participant.get("location"),
                        name=participant.get("name"),
                        polymer_index=participant.get("polymer_index"),
                        polymer_type=participant.get("polymer_type"),
                    )
                )
            for participant in reaction["right_participants"]:
                chebi_id = participant.get("chebi_id")
                smiles = participant.get("smiles") or (
                    chebi_to_smiles.get(chebi_id) if chebi_id else None
                )
                right_participants.append(
                    Participant(
                        chebi_id=chebi_id,
                        smiles=smiles,
                        inchi=participant.get("inchi"),
                        count=participant.get("count", 1),
                        location=participant.get("location"),
                        name=participant.get("name"),
                        polymer_index=participant.get("polymer_index"),
                        polymer_type=participant.get("polymer_type"),
                    )
                )
            return Reaction(
                left_participants=left_participants,
                right_participants=right_participants,
                label=term.get("label", ""),
            )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def _reaction(left: list[ParticipantInput], right: list[ParticipantInput]) -> Reaction:
    return Reaction(
        left_participants=[Participant(**participant) for participant in left],
        right_participants=[Participant(**participant) for participant in right],
    )


@pytest.mark.parametrize(
    ("classifier", "rhea_id"),
    [
        (Limonene12MonooxygenaseNADHOrNADPHActivity, "RHEA:26085"),
        (
            MethylCoIIIMethylamineSpecificCorrinoidProteinCoenzymeMMethyltransferaseActivity,
            "RHEA:18773",
        ),
        (Methyltransferase, "RHEA:11172"),
        (Methyltransferase, "RHEA:18773"),
        (Methyltransferase, "RHEA:21196"),
        (Methyltransferase, "RHEA:22336"),
        (Methyltransferase, "RHEA:22788"),
        (Methyltransferase, "RHEA:26337"),
        (TransferaseTransferringOneCarbonGroups, "RHEA:18773"),
        (TransferaseTransferringOneCarbonGroups, "RHEA:22788"),
        (TransferaseTransferringOneCarbonGroups, "RHEA:26337"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:12721"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:19973"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:33387"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:36783"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:62432"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:63296"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:17317"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:33495"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:28070"),
        (TransferaseTransferringAlkylOrArylOtherThanMethylGroups, "RHEA:53008"),
        (Prenyltransferase, "RHEA:17317"),
        (Prenyltransferase, "RHEA:33495"),
        (Prenyltransferase, "RHEA:28070"),
        (Prenyltransferase, "RHEA:53008"),
        (Transaminase, "RHEA:10400"),
        (Transaminase, "RHEA:11468"),
        (Transaminase, "RHEA:15869"),
        (Transaminase, "RHEA:27586"),
        (TransferaseTransferringNitrogenousGroups, "RHEA:10400"),
        (TransferaseTransferringNitrogenousGroups, "RHEA:11468"),
        (TransferaseTransferringNitrogenousGroups, "RHEA:15869"),
        (TransferaseTransferringNitrogenousGroups, "RHEA:27586"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:11908"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:14549"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:16473"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:17161"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:19009"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:23396"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:25836"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:26168"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:26281"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:27870"),
        (HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances, "RHEA:32035"),
        (HydrolaseActingOnCarbonCarbonBonds, "RHEA:11908"),
        (HydrolaseActingOnCarbonCarbonBonds, "RHEA:26281"),
        (HydrolaseActingOnCarbonCarbonBonds, "RHEA:23396"),
        (HydrolaseActingOnCarbonCarbonBonds, "RHEA:32035"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides, "RHEA:17361"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides, "RHEA:18901"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides, "RHEA:20900"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides, "RHEA:50680"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBonds, "RHEA:11188"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBonds, "RHEA:17361"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBonds, "RHEA:18901"),
        (HydrolaseActingOnCarbonNitrogenButNotPeptideBonds, "RHEA:50680"),
        (HydroLyase, "RHEA:10320"),
        (HydroLyase, "RHEA:12673"),
        (HydroLyase, "RHEA:13097"),
        (HydroLyase, "RHEA:15385"),
        (CarbonOxygenLyase, "RHEA:13097"),
        (AureusidinSynthaseActivity, "RHEA:34195"),
        (GlyceollinSynthaseActivity, "RHEA:22844"),
        (FeruloylCoAHydrataseLyaseActivity, "RHEA:36307"),
        (AmineNMethyltransferaseActivity, "RHEA:23136"),
    ],
)
def test_batch28_positive_cached_examples(classifier, rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:41740",
        "RHEA:42780",
        "RHEA:42932",
        "RHEA:43084",
        "RHEA:43088",
        "RHEA:43136",
        "RHEA:43148",
        "RHEA:43208",
        "RHEA:48108",
        "RHEA:55584",
    ],
)
def test_one_carbon_parent_delegates_to_n_o_methyltransferase_wrappers(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:11568", "RHEA:12104", "RHEA:16873", "RHEA:29043"],
)
def test_one_carbon_parent_matches_methylene_thf_methylation(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:13201", "RHEA:13265"])
def test_one_carbon_parent_matches_arginine_amidino_transfer(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:26059",
        "RHEA:41175",
        "RHEA:45204",
        "RHEA:39287",
        "RHEA:45208",
        "RHEA:45200",
    ],
)
def test_one_carbon_parent_matches_corrinoid_methyl_transfer(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )
    assert Methyltransferase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:15837", "RHEA:26341", "RHEA:32667"])
def test_one_carbon_parent_matches_demethylated_small_donor_transfer(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )
    assert Methyltransferase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:11568", "RHEA:12104", "RHEA:16873", "RHEA:29043"],
)
def test_methyltransferase_matches_methylene_thf_methyl_transfer(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Methyltransferase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:10064", "RHEA:11280"])
def test_methyltransferase_rejects_water_coupled_methylene_thf_boundary(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Methyltransferase().check_membership(reaction).is_member is False


def test_one_carbon_parent_rejects_sulfur_carrier_thiolation() -> None:
    reaction = _load_rhea_reaction("RHEA:37067")
    assert Methyltransferase().check_membership(reaction).is_member is False
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is False
    )


@pytest.mark.parametrize("classifier", [RNAMethyltransferase, TRNAMethyltransferase])
def test_rna_methyltransferases_match_methoxy_t_rna_product(classifier) -> None:
    reaction = _load_rhea_reaction("RHEA:43208")
    assert classifier().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:37067", "RHEA:37075"])
@pytest.mark.parametrize("classifier", [RNAMethyltransferase, TRNAMethyltransferase])
def test_rna_methyltransferases_reject_sulfur_carrier_thiomethylation(
    classifier,
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:37067", "RHEA:37075"])
def test_s_methyltransferase_rejects_sulfur_carrier_thiomethylation(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert SMethyltransferase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13877",
        "RHEA:14077",
        "RHEA:14553",
        "RHEA:15497",
        "RHEA:16861",
        "RHEA:17021",
        "RHEA:18393",
        "RHEA:18809",
        "RHEA:19125",
        "RHEA:19249",
        "RHEA:19393",
        "RHEA:19813",
        "RHEA:19953",
        "RHEA:20445",
        "RHEA:22852",
        "RHEA:22884",
        "RHEA:22920",
        "RHEA:23836",
        "RHEA:31763",
        "RHEA:32263",
        "RHEA:32267",
    ],
)
def test_transaminase_recognizes_additional_amino_keto_pair_exchanges(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Transaminase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringNitrogenousGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11672",
        "RHEA:12268",
        "RHEA:13237",
        "RHEA:23988",
    ],
)
def test_transaminase_recognizes_glutamine_and_water_coupled_contexts(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Transaminase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringNitrogenousGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:11624", "RHEA:15265", "RHEA:54084"])
def test_nitrogenous_parent_recognizes_non_transaminase_transfers(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Transaminase().check_membership(reaction).is_member is False
    assert (
        TransferaseTransferringNitrogenousGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10996", "RHEA:24793", "RHEA:25108", "RHEA:32275"],
)
def test_nitrogenous_parent_rejects_adjacent_non_ec26_reactions(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        TransferaseTransferringNitrogenousGroups().check_membership(reaction).is_member
        is False
    )


def test_limonene_12_monooxygenase_requires_nicotinamide_pair() -> None:
    cls = Limonene12MonooxygenaseNADHOrNADPHActivity()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_LIMONENE_S},
            {"chebi_id": CHEBI_O2},
            {"chebi_id": CHEBI_H_PLUS},
        ],
        right=[{"chebi_id": CHEBI_LIMONENE_EPOXIDE}, {"chebi_id": CHEBI_H2O}],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_corrinoid_methyltransferase_requires_methyl_com() -> None:
    cls = MethylCoIIIMethylamineSpecificCorrinoidProteinCoenzymeMMethyltransferaseActivity()
    reaction = _reaction(
        left=[{"chebi_id": CHEBI_METHYL_CORRINOID}, {"chebi_id": CHEBI_COENZYME_M}],
        right=[{"chebi_id": CHEBI_CORRINOID_CO_I}, {"chebi_id": CHEBI_H_PLUS}],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_methyltransferase_rejects_homocysteine_to_methionine_without_donor() -> None:
    cls = Methyltransferase()
    reaction = _reaction(
        left=[{"chebi_id": CHEBI_HOMOCYSTEINE, "name": "L-homocysteine"}],
        right=[{"chebi_id": CHEBI_METHIONINE, "name": "L-methionine"}],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_methyltransferase_accepts_reverse_sam_sah_orientation() -> None:
    reaction = _load_rhea_reaction("RHEA:42712")
    assert Methyltransferase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )


def test_methyltransferase_rejects_nadp_cobalamin_redox_boundary() -> None:
    reaction = _load_rhea_reaction("RHEA:23908")
    assert Methyltransferase().check_membership(reaction).is_member is False
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is False
    )


def test_methyltransferase_rejects_atp_amp_ligase_with_sam_sah() -> None:
    reaction = _load_rhea_reaction("RHEA:35091")
    assert Methyltransferase().check_membership(reaction).is_member is False
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is False
    )


def test_methyltransferase_accepts_methylated_dna_protein_repair() -> None:
    reaction = _load_rhea_reaction("RHEA:24000")
    assert Methyltransferase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )


def test_methyltransferase_accepts_water_coupled_precorrin_sam_step() -> None:
    reaction = _load_rhea_reaction("RHEA:18261")
    assert Methyltransferase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringOneCarbonGroups().check_membership(reaction).is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:11172", "RHEA:24000"])
def test_sam_dependent_methyltransferase_requires_sam_sah_pair(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        SAdenosylmethionineDependentMethyltransferase()
        .check_membership(reaction)
        .is_member
        is False
    )


def test_sam_dependent_methyltransferase_accepts_sam_sah_pair() -> None:
    reaction = _load_rhea_reaction("RHEA:42712")
    assert (
        SAdenosylmethionineDependentMethyltransferase()
        .check_membership(reaction)
        .is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10508",
        "RHEA:11748",
        "RHEA:12605",
        "RHEA:14341",
        "RHEA:17053",
        "RHEA:21504",
        "RHEA:24264",
        "RHEA:25249",
        "RHEA:25593",
        "RHEA:27626",
        "RHEA:27654",
    ],
)
def test_aldehyde_ketone_transferase_accepts_ec22_contexts(rhea_id: str) -> None:
    cls = AldehydeKetoneTransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:15773",
        "RHEA:23844",
        "RHEA:17461",
        "RHEA:27489",
        "RHEA:12188",
        "RHEA:12765",
    ],
)
def test_aldehyde_ketone_transferase_rejects_nearby_non_ec22_contexts(
    rhea_id: str,
) -> None:
    cls = AldehydeKetoneTransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10460",
        "RHEA:10572",
        "RHEA:12348",
        "RHEA:13041",
        "RHEA:14889",
        "RHEA:15281",
        "RHEA:17265",
        "RHEA:18813",
        "RHEA:21516",
        "RHEA:23284",
        "RHEA:23480",
        "RHEA:23568",
        "RHEA:28182",
        "RHEA:33435",
    ],
)
def test_transposing_cc_bonds_accepts_marker_backed_ec533_contexts(
    rhea_id: str,
) -> None:
    cls = IntramolecularOxidoreductaseTransposingCCBonds()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10128",
        "RHEA:10600",
        "RHEA:13793",
        "RHEA:16021",
        "RHEA:17381",
    ],
)
def test_transposing_cc_bonds_rejects_nearby_isomerase_families(
    rhea_id: str,
) -> None:
    cls = IntramolecularOxidoreductaseTransposingCCBonds()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11816",
        "RHEA:12356",
        "RHEA:18585",
        "RHEA:22604",
        "RHEA:10572",
        "RHEA:23568",
        "RHEA:33435",
    ],
)
def test_intramolecular_oxidoreductase_parent_delegates_to_structural_children(
    rhea_id: str,
) -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10600",
        "RHEA:12893",
        "RHEA:13049",
        "RHEA:16021",
        "RHEA:17097",
        "RHEA:17137",
    ],
)
def test_intramolecular_oxidoreductase_parent_uses_rhea_label_families(
    rhea_id: str,
) -> None:
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_intramolecular_oxidoreductase_parent_rejects_carotenoid_label_neighbor() -> (
    None
):
    cls = IntramolecularOxidoreductase()
    reaction = _load_rhea_reaction("RHEA:30967")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:13049", "RHEA:19989", "RHEA:21540", "RHEA:25900", "RHEA:32243"],
)
def test_aldose_ketose_child_accepts_label_backed_sugar_pairs(rhea_id: str) -> None:
    cls = IntramolecularOxidoreductaseInterconvertingAldosesAndKetoses()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_aldose_ketose_child_rejects_amino_oxo_acid_isomerization() -> None:
    cls = IntramolecularOxidoreductaseInterconvertingAldosesAndKetoses()
    reaction = _load_rhea_reaction("RHEA:14265")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11820",
        "RHEA:18077",
        "RHEA:19149",
    ],
)
def test_pentosyltransferase_accepts_nad_adp_ribosyl_transfer(
    rhea_id: str,
) -> None:
    cls = Pentosyltransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_pentosyltransferase_rejects_nad_hydrolysis_without_acceptor() -> None:
    cls = Pentosyltransferase()
    reaction = _load_rhea_reaction("RHEA:16301")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:12733", "RHEA:18473", "RHEA:35815"])
def test_pentosyltransferase_accepts_prpp_ribosyl_transfer(
    rhea_id: str,
) -> None:
    cls = Pentosyltransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10148",
        "RHEA:10560",
        "RHEA:12172",
        "RHEA:12681",
        "RHEA:12741",
        "RHEA:12861",
        "RHEA:13037",
        "RHEA:14025",
        "RHEA:14537",
        "RHEA:14777",
        "RHEA:15929",
        "RHEA:16001",
        "RHEA:16933",
        "RHEA:19205",
        "RHEA:20716",
        "RHEA:20996",
        "RHEA:21868",
        "RHEA:22680",
        "RHEA:22908",
        "RHEA:22924",
        "RHEA:43168",
    ],
)
def test_deaminase_accepts_supported_hydrolytic_deamination_contexts(
    rhea_id: str,
) -> None:
    cls = Deaminase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10000",
        "RHEA:15889",
        "RHEA:21016",
    ],
)
def test_deaminase_rejects_simple_linear_amidase_contexts(rhea_id: str) -> None:
    cls = Deaminase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11740",
        "RHEA:14705",
        "RHEA:16757",
        "RHEA:17357",
        "RHEA:18749",
        "RHEA:18753",
        "RHEA:20345",
        "RHEA:21064",
        "RHEA:24424",
        "RHEA:34927",
    ],
)
def test_disulfide_oxidoreductase_accepts_supported_go_contexts(
    rhea_id: str,
) -> None:
    cls = DisulfideOxidoreductaseActivity()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11464",
        "RHEA:11724",
        "RHEA:11980",
        "RHEA:12613",
        "RHEA:12701",
        "RHEA:14141",
        "RHEA:14217",
        "RHEA:14505",
        "RHEA:14617",
        "RHEA:14881",
        "RHEA:15045",
        "RHEA:15121",
        "RHEA:17545",
        "RHEA:19993",
        "RHEA:20597",
        "RHEA:21260",
        "RHEA:21560",
        "RHEA:21976",
        "RHEA:23252",
        "RHEA:24112",
        "RHEA:24164",
        "RHEA:28026",
        "RHEA:28034",
        "RHEA:33059",
        "RHEA:57744",
    ],
)
def test_disulfide_oxidoreductase_rejects_adjacent_sulfur_redox_contexts(
    rhea_id: str,
) -> None:
    cls = DisulfideOxidoreductaseActivity()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12977",
        "RHEA:43380",
        "RHEA:47960",
        "RHEA:47964",
    ],
)
def test_phosphorus_nitrogen_hydrolase_accepts_real_pn_bond_hydrolysis(
    rhea_id: str,
) -> None:
    cls = HydrolaseActingOnPhosphorusNitrogenBonds()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11744",
        "RHEA:12172",
        "RHEA:17113",
        "RHEA:17889",
        "RHEA:18149",
        "RHEA:22936",
        "RHEA:27998",
    ],
)
def test_phosphorus_nitrogen_hydrolase_rejects_phosphate_or_amine_neighbors(
    rhea_id: str,
) -> None:
    cls = HydrolaseActingOnPhosphorusNitrogenBonds()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:16977", "RHEA:34927", "RHEA:78943"])
def test_sulfur_group_nadp_oxidoreductase_accepts_supported_exact_contexts(
    rhea_id: str,
) -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonorsNADPAsAcceptor()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11464",
        "RHEA:11980",
        "RHEA:12613",
        "RHEA:13125",
        "RHEA:14617",
        "RHEA:14705",
        "RHEA:14881",
        "RHEA:15045",
        "RHEA:16757",
        "RHEA:16977",
        "RHEA:17545",
        "RHEA:20597",
        "RHEA:24112",
        "RHEA:24424",
        "RHEA:24600",
        "RHEA:30231",
        "RHEA:34927",
    ],
)
def test_sulfur_group_parent_accepts_curated_child_contexts(
    rhea_id: str,
) -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonors()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10008",
        "RHEA:11848",
        "RHEA:12232",
        "RHEA:12701",
        "RHEA:12825",
        "RHEA:13937",
        "RHEA:14505",
        "RHEA:15121",
        "RHEA:21740",
        "RHEA:23252",
        "RHEA:28026",
        "RHEA:28034",
        "RHEA:57744",
    ],
)
def test_sulfur_group_parent_rejects_old_broad_heuristic_neighbors(
    rhea_id: str,
) -> None:
    cls = OxidoreductaseActingOnASulfurGroupOfDonors()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11224",
        "RHEA:12544",
        "RHEA:13285",
        "RHEA:13557",
        "RHEA:14197",
        "RHEA:14513",
        "RHEA:16085",
        "RHEA:16429",
        "RHEA:19397",
        "RHEA:23372",
    ],
)
def test_cn_ligase_parent_accepts_curated_child_contexts(rhea_id: str) -> None:
    cls = LigaseFormingCarbonNitrogenBonds()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10488",
        "RHEA:10932",
        "RHEA:13501",
        "RHEA:13777",
        "RHEA:15753",
        "RHEA:15805",
        "RHEA:16485",
        "RHEA:18029",
        "RHEA:18301",
        "RHEA:19317",
        "RHEA:20221",
        "RHEA:20896",
        "RHEA:21532",
        "RHEA:23032",
        "RHEA:23620",
        "RHEA:24328",
        "RHEA:26426",
        "RHEA:29563",
        "RHEA:36163",
        "RHEA:43744",
        "RHEA:10752",
    ],
)
def test_cn_ligase_parent_accepts_named_uncovered_contexts(rhea_id: str) -> None:
    cls = LigaseFormingCarbonNitrogenBonds()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10152",
        "RHEA:10756",
        "RHEA:20101",
        "RHEA:23788",
        "RHEA:24176",
        "RHEA:54564",
    ],
)
def test_cn_ligase_parent_rejects_old_broad_synthase_neighbors(
    rhea_id: str,
) -> None:
    cls = LigaseFormingCarbonNitrogenBonds()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12488",
        "RHEA:15313",
        "RHEA:15445",
        "RHEA:15605",
        "RHEA:22084",
        "RHEA:22736",
    ],
)
def test_ammonia_lyase_accepts_supported_named_contexts(rhea_id: str) -> None:
    cls = AmmoniaLyase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_ammonia_lyase_rejects_phosphoethanolamine_hydrolysis_neighbor() -> None:
    cls = AmmoniaLyase()
    reaction = _load_rhea_reaction("RHEA:17889")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11304",
        "RHEA:16853",
        "RHEA:16961",
        "RHEA:20505",
        "RHEA:20924",
        "RHEA:23920",
        "RHEA:24020",
    ],
)
def test_amide_amidine_lyase_accepts_supported_contexts(rhea_id: str) -> None:
    cls = LyasesActingOnAmidesAmidinesEtc()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12488",
        "RHEA:15313",
        "RHEA:15445",
        "RHEA:15605",
        "RHEA:22084",
        "RHEA:22736",
        "RHEA:11304",
        "RHEA:16853",
        "RHEA:16961",
        "RHEA:20505",
        "RHEA:20924",
        "RHEA:23920",
        "RHEA:24020",
    ],
)
def test_cn_lyase_parent_accepts_curated_child_contexts(rhea_id: str) -> None:
    cls = CarbonNitrogenLyase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_cn_lyase_parent_rejects_phosphoethanolamine_hydrolysis_neighbor() -> None:
    cls = CarbonNitrogenLyase()
    reaction = _load_rhea_reaction("RHEA:17889")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:22768", "RHEA:31507", "RHEA:34171", "RHEA:35095"],
)
def test_cn_lyase_parent_accepts_remaining_named_ec43_contexts(
    rhea_id: str,
) -> None:
    cls = CarbonNitrogenLyase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11848",
        "RHEA:12232",
        "RHEA:12737",
        "RHEA:12825",
        "RHEA:19885",
        "RHEA:22428",
        "RHEA:22616",
        "RHEA:23076",
        "RHEA:23564",
        "RHEA:24092",
        "RHEA:32479",
        "RHEA:34135",
        "RHEA:34195",
        "RHEA:34199",
        "RHEA:34203",
        "RHEA:34411",
    ],
)
def test_xy_bond_oxidoreductase_accepts_supported_contexts(rhea_id: str) -> None:
    cls = OxidoreductaseFormingXYBond()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_xy_bond_oxidoreductase_rejects_inorganic_iodide_peroxide() -> None:
    cls = OxidoreductaseFormingXYBond()
    reaction = _load_rhea_reaction("RHEA:23336")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:15937",
        "RHEA:16129",
        "RHEA:18525",
        "RHEA:19257",
        "RHEA:25033",
        "RHEA:25229",
        "RHEA:27445",
    ],
)
def test_alcohol_dehydrogenase_nadp_accepts_supported_contexts(
    rhea_id: str,
) -> None:
    cls = AlcoholDehydrogenaseNADP()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10392",
        "RHEA:10824",
        "RHEA:12000",
        "RHEA:12753",
    ],
)
def test_alcohol_dehydrogenase_nadp_rejects_adjacent_nadp_dehydrogenases(
    rhea_id: str,
) -> None:
    cls = AlcoholDehydrogenaseNADP()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10160",
        "RHEA:10664",
        "RHEA:10736",
        "RHEA:10740",
        "RHEA:12076",
        "RHEA:12548",
        "RHEA:14873",
        "RHEA:16949",
        "RHEA:18529",
        "RHEA:19401",
        "RHEA:21284",
        "RHEA:22056",
        "RHEA:24620",
        "RHEA:25290",
        "RHEA:33031",
        "RHEA:33199",
        "RHEA:55668",
        "RHEA:48488",
    ],
)
def test_alcohol_dehydrogenase_nad_accepts_supported_contexts(
    rhea_id: str,
) -> None:
    cls = AlcoholDehydrogenaseNAD()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10044",
        "RHEA:11092",
        "RHEA:13769",
        "RHEA:14929",
    ],
)
def test_alcohol_dehydrogenase_nad_rejects_adjacent_nad_dehydrogenases(
    rhea_id: str,
) -> None:
    cls = AlcoholDehydrogenaseNAD()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10160",
        "RHEA:16129",
        "RHEA:18525",
        "RHEA:25290",
        "RHEA:27445",
        "RHEA:55668",
    ],
)
def test_alcohol_dehydrogenase_nad_or_nadp_delegates_to_both_children(
    rhea_id: str,
) -> None:
    cls = AlcoholDehydrogenaseNADOrNADP()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:10044", "RHEA:10392", "RHEA:10824"])
def test_alcohol_dehydrogenase_nad_or_nadp_rejects_adjacent_dehydrogenases(
    rhea_id: str,
) -> None:
    cls = AlcoholDehydrogenaseNADOrNADP()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10192",
        "RHEA:11036",
        "RHEA:12332",
        "RHEA:13181",
        "RHEA:14429",
        "RHEA:14613",
        "RHEA:14633",
        "RHEA:15181",
        "RHEA:15557",
        "RHEA:17365",
        "RHEA:17873",
        "RHEA:18065",
        "RHEA:19121",
        "RHEA:19261",
        "RHEA:20832",
        "RHEA:21668",
        "RHEA:22020",
        "RHEA:29035",
        "RHEA:29767",
        "RHEA:29783",
        "RHEA:29795",
        "RHEA:29799",
        "RHEA:29811",
        "RHEA:29871",
        "RHEA:29895",
        "RHEA:29995",
        "RHEA:29999",
        "RHEA:32783",
        "RHEA:33147",
        "RHEA:33503",
        "RHEA:35027",
    ],
)
def test_abc_type_transporter_accepts_supported_atp_transport_contexts(
    rhea_id: str,
) -> None:
    cls = ABCTypeTransporterActivity()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10260",
        "RHEA:18105",
        "RHEA:18353",
        "RHEA:20621",
        "RHEA:20852",
        "RHEA:22044",
    ],
)
def test_abc_type_transporter_rejects_adjacent_p_type_atpases(rhea_id: str) -> None:
    cls = ABCTypeTransporterActivity()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:29023",
        "RHEA:29675",
        "RHEA:29799",
        "RHEA:29943",
        "RHEA:33171",
        "RHEA:34915",
        "RHEA:49236",
        "RHEA:49296",
    ],
)
def test_carbohydrate_transporter_accepts_supported_contexts(rhea_id: str) -> None:
    cls = CarbohydrateTransmembraneTransporterActivity()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10192", "RHEA:14613", "RHEA:28987", "RHEA:33147"],
)
def test_carbohydrate_transporter_rejects_non_carbohydrate_abc_contexts(
    rhea_id: str,
) -> None:
    cls = CarbohydrateTransmembraneTransporterActivity()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10008",
        "RHEA:11740",
        "RHEA:17545",
        "RHEA:19057",
        "RHEA:20345",
        "RHEA:21324",
        "RHEA:24424",
    ],
)
def test_antioxidant_activity_accepts_supported_redox_contexts(
    rhea_id: str,
) -> None:
    cls = AntioxidantActivity()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_antioxidant_activity_rejects_generic_dithiol_nadp_reductase() -> None:
    cls = AntioxidantActivity()
    reaction = _load_rhea_reaction("RHEA:18753")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12128",
        "RHEA:12472",
        "RHEA:13753",
        "RHEA:15165",
        "RHEA:15501",
        "RHEA:15821",
        "RHEA:16909",
        "RHEA:21768",
        "RHEA:24304",
        "RHEA:25876",
        "RHEA:30043",
        "RHEA:30207",
    ],
)
def test_ch_nh2_oxidoreductase_accepts_supported_ec14_contexts(
    rhea_id: str,
) -> None:
    cls = OxidoreductaseActingOnTheCHNH2GroupOfDonors()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_ch_nh2_oxidoreductase_rejects_non_ch_nh2_disulfide_reductase() -> None:
    cls = OxidoreductaseActingOnTheCHNH2GroupOfDonors()
    reaction = _load_rhea_reaction("RHEA:20345")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12701",
        "RHEA:21560",
        "RHEA:23252",
        "RHEA:28026",
        "RHEA:28034",
        "RHEA:57744",
    ],
)
def test_ch_ch2_oxidoreductase_parent_accepts_disulfide_acceptor_child(
    rhea_id: str,
) -> None:
    cls = OxidoreductaseActingOnCHOrCH2Groups()
    reaction = _load_rhea_reaction(rhea_id)

    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:18749", "RHEA:18753", "RHEA:20345", "RHEA:28651", "RHEA:78943"],
)
def test_ch_ch2_oxidoreductase_rejects_sulfur_redox_and_hypoxanthine_neighbors(
    rhea_id: str,
) -> None:
    cls = OxidoreductaseActingOnCHOrCH2Groups()
    reaction = _load_rhea_reaction(rhea_id)

    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:17313",
        "RHEA:20301",
        "RHEA:20792",
        "RHEA:24080",
        "RHEA:25678",
    ],
)
def test_aminoacyl_trna_ligase_accepts_duplicate_label_participants(
    rhea_id: str,
) -> None:
    cls = AminoacylTRNALigase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_aminoacyl_trna_ligase_rejects_trna_guanylylation() -> None:
    cls = AminoacylTRNALigase()
    reaction = _load_rhea_reaction("RHEA:54564")
    assert cls.check_membership(reaction).is_member is False


def test_alkyl_aryl_transferase_rejects_sam_lyase_mta_without_transfer_product() -> (
    None
):
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _reaction(
        left=[{"chebi_id": CHEBI_SAM_ZWITTERION, "name": "S-adenosyl-L-methionine"}],
        right=[
            {"chebi_id": CHEBI_HOMOSERINE_LACTONE, "name": "L-homoserine lactone"},
            {
                "chebi_id": CHEBI_METHYLTHIOADENOSINE,
                "name": "S-methyl-5'-thioadenosine",
            },
        ],
    )
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10048",
        "RHEA:10252",
        "RHEA:11496",
        "RHEA:12693",
        "RHEA:13117",
        "RHEA:14829",
        "RHEA:17333",
        "RHEA:20397",
        "RHEA:25686",
        "RHEA:26486",
        "RHEA:27822",
    ],
)
def test_alkyl_aryl_transferase_accepts_activated_serine_homoserine_substitution(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_rejects_activated_serine_hydrolysis() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _reaction(
        left=[
            {
                "chebi_id": CHEBI_O_ACETYL_L_SERINE,
                "name": "O-acetyl-L-serine",
                "smiles": "CC(=O)OC[C@H]([NH3+])C(=O)[O-]",
            },
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {
                "chebi_id": CHEBI_L_SERINE,
                "name": "L-serine",
                "smiles": "[NH3+][C@@H](CO)C(=O)[O-]",
            },
            {"chebi_id": CHEBI_ACETATE, "name": "acetate", "smiles": "CC(=O)[O-]"},
            {"chebi_id": CHEBI_H_PLUS, "name": "H(+)"},
        ],
    )
    assert cls.check_membership(reaction).is_member is False


def test_alkyl_aryl_transferase_rejects_selenocysteine_trna_synthesis() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:25041")
    assert cls.check_membership(reaction).is_member is False


def test_alkyl_aryl_transferase_rejects_phosphoseryl_trna_ligation() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:25678")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13421",
        "RHEA:14053",
        "RHEA:14717",
        "RHEA:18681",
        "RHEA:19273",
        "RHEA:21256",
    ],
)
def test_alkyl_aryl_transferase_accepts_pep_carboxyvinyl_transfer(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:19997", "RHEA:10756"])
def test_alkyl_aryl_transferase_rejects_pep_hydrolysis_and_kinase_boundary(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:11236", "RHEA:18645", "RHEA:33299"])
def test_alkyl_aryl_transferase_accepts_polyamine_aminobutyl_transfer(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_rejects_polyamine_oxidase_cleavage() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:14273")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:19949", "RHEA:22328", "RHEA:35951"])
def test_alkyl_aryl_transferase_accepts_organic_diphosphate_coupling(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:10556", "RHEA:25888", "RHEA:26152"])
def test_alkyl_aryl_transferase_accepts_small_carbonyl_phosphate_condensation(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:21080", "RHEA:31211"])
def test_alkyl_aryl_transferase_accepts_atp_methionine_adenosylation(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:19581", "RHEA:19845"])
def test_alkyl_aryl_transferase_accepts_structural_sam_mta_chain_transfer(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_accepts_sam_mta_self_condensation() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:16481")
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_accepts_sam_fluoride_adenosylation() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:16661")
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_accepts_thiamine_pyridinyl_exchange() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:17697")
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_accepts_riboflavin_synthase_condensation() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:20772")
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_accepts_porphobilinogen_condensation() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:13185")
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_accepts_aminodeoxyfutalosine_synthase() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:33075")
    assert cls.check_membership(reaction).is_member is True


def test_alkyl_aryl_transferase_accepts_alkylglycerone_phosphate_synthase() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:36171")
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:14417", "RHEA:31507"])
def test_alkyl_aryl_transferase_rejects_nearby_carbonyl_phosphate_boundaries(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:13481", "RHEA:16485"])
def test_alkyl_aryl_transferase_rejects_nearby_atp_adenosylation_boundaries(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


def test_alkyl_aryl_transferase_rejects_sam_sah_methyltransferase_boundary() -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction("RHEA:10072")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:13577", "RHEA:23088", "RHEA:36175"])
def test_alkyl_aryl_transferase_rejects_nearby_ether_lipid_boundaries(
    rhea_id: str,
) -> None:
    cls = TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


def test_prenyltransferase_rejects_single_prenyl_diphosphate_cyclization() -> None:
    reaction = _load_rhea_reaction("RHEA:30463")
    assert Prenyltransferase().check_membership(reaction).is_member is False
    assert (
        TransferaseTransferringAlkylOrArylOtherThanMethylGroups()
        .check_membership(reaction)
        .is_member
        is False
    )


def test_prenyltransferase_rejects_water_coupled_prenyl_diphosphate_hydrolysis() -> (
    None
):
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_FPP, "name": "(2E,6E)-farnesyl diphosphate"},
            {"chebi_id": CHEBI_H2O, "name": "water"},
        ],
        right=[
            {"chebi_id": "CHEBI:17560", "name": "farnesol"},
            {"chebi_id": CHEBI_DIPHOSPHATE, "name": "diphosphate"},
        ],
    )
    assert Prenyltransferase().check_membership(reaction).is_member is False


def test_transaminase_requires_complementary_amino_keto_pair() -> None:
    reaction = Reaction(
        left_participants=[
            Participant(chebi_id=CHEBI_SAM_ZWITTERION, name="S-adenosyl-L-methionine"),
            Participant(name="pyruvate"),
        ],
        right_participants=[
            Participant(
                chebi_id=CHEBI_SAH_ZWITTERION, name="S-adenosyl-L-homocysteine"
            ),
            Participant(name="L-alanine"),
        ],
        label="S-adenosyl-L-methionine + pyruvate = S-adenosyl-L-homocysteine + L-alanine",
    )
    assert Transaminase().check_membership_impl(reaction).is_member is False


def test_cc_hydrolase_rejects_formylbenzoate_aldolase_neighbor() -> None:
    reaction = _load_rhea_reaction("RHEA:16453")
    assert (
        HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances()
        .check_membership(reaction)
        .is_member
        is False
    )
    assert (
        HydrolaseActingOnCarbonCarbonBonds().check_membership(reaction).is_member
        is False
    )


def test_cc_hydrolase_rejects_nonhydrolytic_acetaldehyde_lyase_neighbor() -> None:
    reaction = _load_rhea_reaction("RHEA:10884")
    assert (
        HydrolaseActingOnCarbonCarbonBondsInKetonicSubstances()
        .check_membership(reaction)
        .is_member
        is False
    )
    assert (
        HydrolaseActingOnCarbonCarbonBonds().check_membership(reaction).is_member
        is False
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:20661", "RHEA:28783"])
def test_linear_amide_hydrolase_rejects_charged_peptide_hydrolysis(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmides()
        .check_membership(reaction)
        .is_member
        is False
    )


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:11016", "RHEA:15929", "RHEA:25241", "RHEA:26201", "RHEA:27485"],
)
def test_linear_amidine_hydrolase_accepts_ureido_and_ammeline_hydrolysis(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        HydrolaseActingOnCarbonNitrogenButNotPeptideBondsInLinearAmidines()
        .check_membership(reaction)
        .is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13065",
        "RHEA:15421",
        "RHEA:19713",
        "RHEA:20101",
        "RHEA:20373",
        "RHEA:33627",
    ],
)
def test_atp_dependent_activity_accepts_hydrolysis_and_fatty_acid_ligation(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert ATPDependentActivity().check_membership(reaction).is_member is True


def test_broad_cn_hydrolase_rejects_unsupported_peptide_hydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:28783")
    assert (
        HydrolaseActingOnCarbonNitrogenButNotPeptideBonds()
        .check_membership(reaction)
        .is_member
        is False
    )


def test_aureusidin_synthase_requires_oxygen() -> None:
    cls = AureusidinSynthaseActivity()
    reaction = _reaction(
        left=[{"chebi_id": CHEBI_AUREUSIDIN_SUBSTRATE}],
        right=[{"chebi_id": CHEBI_AUREUSIDIN_PRODUCT}, {"chebi_id": CHEBI_H2O}],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_glyceollin_synthase_requires_reductase() -> None:
    cls = GlyceollinSynthaseActivity()
    reaction = _reaction(
        left=[{"chebi_id": CHEBI_GLYCEOLLIN_SUBSTRATE}, {"chebi_id": CHEBI_O2}],
        right=[
            {"chebi_id": CHEBI_GLYCEOLLIN_PRODUCT},
            {"chebi_id": CHEBI_H2O},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_feruloyl_coa_hydratase_lyase_requires_water() -> None:
    cls = FeruloylCoAHydrataseLyaseActivity()
    reaction = _reaction(
        left=[{"chebi_id": CHEBI_CAFFEOYL_COA}],
        right=[
            {"chebi_id": CHEBI_DIHYDROXYBENZALDEHYDE},
            {"chebi_id": CHEBI_ACETYL_COA},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_amine_n_methyltransferase_requires_sah_product() -> None:
    cls = AmineNMethyltransferaseActivity()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_GENERIC_PRIMARY_AMINE},
            {"chebi_id": CHEBI_SAM_ZWITTERION},
        ],
        right=[
            {"chebi_id": CHEBI_GENERIC_METHYLATED_AMINE},
            {"chebi_id": CHEBI_H_PLUS},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_ligase_forming_phosphoric_ester_bonds_accepts_cyclic_rna_phosphate() -> None:
    cls = LigaseFormingPhosphoricEsterBonds()
    reaction = _load_rhea_reaction("RHEA:23976")

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True
    assert "cyclic rna phosphate" in result.explanation.lower()


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10220",
        "RHEA:24176",
        "RHEA:36163",
        "RHEA:54564",
    ],
)
def test_ligase_forming_phosphoric_ester_bonds_rejects_generic_nucleotide_labels(
    rhea_id: str,
) -> None:
    cls = LigaseFormingPhosphoricEsterBonds()
    reaction = _load_rhea_reaction(rhea_id)

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12945",
        "RHEA:13197",
        "RHEA:21708",
    ],
)
def test_carbon_sulfur_hydrolase_accepts_supported_cs_bond_hydrolysis(
    rhea_id: str,
) -> None:
    cls = HydrolaseActingOnCarbonSulfurBonds()
    reaction = _load_rhea_reaction(rhea_id)

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


def test_carbon_sulfur_hydrolase_rejects_methionine_gamma_lyase() -> None:
    cls = HydrolaseActingOnCarbonSulfurBonds()
    reaction = _load_rhea_reaction("RHEA:23800")

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
