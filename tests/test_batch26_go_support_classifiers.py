"""Focused tests for the next uncovered GO support batch."""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typing_extensions import TypedDict

from autarch.datamodel import Participant, Reaction
from autarch.molecules import CHEBI_ACETYL_COA, CHEBI_COA, CHEBI_H2O, CHEBI_H_PLUS
from autarch.ontology.adp_ribosylarginine_hydrolase_activity import (
    ADPRibosylarginineHydrolaseActivity,
)
from autarch.ontology.adenylyltransferase import Adenylyltransferase
from autarch.ontology.acyl_coa_hydrolase import AcylCoAHydrolase
from autarch.ontology.acyl_coa_mutase_activity import AcylCoAMutaseActivity
from autarch.ontology.alkylthioltransferase import Alkylthioltransferase
from autarch.ontology.amino_acid_racemase import AminoAcidRacemase
from autarch.ontology.antiporter_activity import AntiporterActivity
from autarch.ontology.atpase_coupled_transmembrane_transporter import (
    ATPaseCoupledTransmembraneTransporter,
)
from autarch.ontology.arginyl_trna_protein_transferase_activity import (
    ArginylTRNAProteinTransferaseActivity,
)
from autarch.ontology.biotin_biotin_carboxyl_carrier_protein_ligase import (
    BiotinBiotinCarboxylCarrierProteinLigase,
)
from autarch.ontology.c_acyltransferase_activity import CAcyltransferaseActivity
from autarch.ontology.carbon_phosphorus_lyase import CarbonPhosphorusLyase
from autarch.ontology.carboxylic_ester_hydrolase import CarboxylicEsterHydrolase
from autarch.ontology.carbohydrate_phosphatase_activity import (
    CarbohydratePhosphataseActivity,
)
from autarch.ontology.carboxyaminoimidazole_ribonucleotide_mutase_activity import (
    CarboxyaminoimidazoleRibonucleotideMutaseActivity,
)
from autarch.ontology.catalytic_activity_acting_on_a_protein import (
    CatalyticActivityActingOnAProtein,
)
from autarch.ontology.chorismate_mutase_activity import ChorismateMutaseActivity
from autarch.ontology.cis_trans_isomerase import CisTransIsomerase
from autarch.ontology.cobalt_precorrin_8_methylmutase_activity import (
    CobaltPrecorrin8MethylmutaseActivity,
)
from autarch.ontology.coa_transferase import CoATransferase
from autarch.ontology.d_ribose_pyranase_activity import DRibosePyranaseActivity
from autarch.ontology.delta24_sterol_reductase import Delta24SterolReductase
from autarch.ontology.epoxide_hydrolase import EpoxideHydrolase
from autarch.ontology.four_carboxymethyl_four_methylbutenolide_mutase_activity import (
    FourCarboxymethylFourMethylbutenolideMutaseActivity,
)
from autarch.ontology.hydroxycinnamoyltransferase_activity import (
    HydroxycinnamoyltransferaseActivity,
)
from autarch.ontology.hydroxyaminobenzene_mutase_activity import (
    HydroxyaminobenzeneMutaseActivity,
)
from autarch.ontology.hydrolase_acting_on_ester_bonds import HydrolaseActingOnEsterBonds
from autarch.ontology.hydrolase_acting_on_glycosyl_bonds import (
    HydrolaseActingOnGlycosylBonds,
)
from autarch.ontology.hydrolase_hydrolyzing_n_glycosyl_compounds import (
    HydrolaseHydrolyzingNGlycosylCompounds,
)
from autarch.ontology.hydrolase_acting_on_sulfur_sulfur_bonds import (
    HydrolaseActingOnSulfurSulfurBonds,
)
from autarch.ontology.intramolecular_transferase import IntramolecularTransferase
from autarch.ontology.isomerase import Isomerase
from autarch.ontology.isomaltulose_synthase_activity import IsomaltuloseSynthaseActivity
from autarch.ontology.isochorismate_synthase_activity import (
    IsochorismateSynthaseActivity,
)
from autarch.ontology.kinase import Kinase
from autarch.ontology.limonene_monooxygenase_activity import (
    LimoneneMonooxygenaseActivity,
)
from autarch.ontology.lysolecithin_acylmutase_activity import (
    LysolecithinAcylmutaseActivity,
)
from autarch.ontology.maltose_alpha_d_glucosyltransferase_activity import (
    MaltoseAlphaDGlucosyltransferaseActivity,
)
from autarch.ontology.methylaspartate_mutase_activity import (
    MethylaspartateMutaseActivity,
)
from autarch.ontology.nucleotidyltransferase import Nucleotidyltransferase
from autarch.ontology.nucleobase_containing_compound_kinase import (
    NucleobaseContainingCompoundKinase,
)
from autarch.ontology.octadecadienoate_8_hydroperoxide_isomerase_activity import (
    Octadecadienoate8HydroperoxideIsomeraseActivity,
)
from autarch.ontology.peptidase import Peptidase
from autarch.ontology.phosphoprotein_phosphatase_activity import (
    PhosphoproteinPhosphataseActivity,
)
from autarch.ontology.phosphatase import Phosphatase
from autarch.ontology.phosphotransferase_for_other_substituted_phosphate_groups import (
    PhosphotransferaseForOtherSubstitutedPhosphateGroups,
)
from autarch.ontology.phosphoric_diester_hydrolase import PhosphoricDiesterHydrolase
from autarch.ontology.phosphoric_ester_hydrolase import PhosphoricEsterHydrolase
from autarch.ontology.phosphoric_triester_hydrolase import PhosphoricTriesterHydrolase
from autarch.ontology.precorrin_8x_methylmutase_activity import (
    Precorrin8XMethylmutaseActivity,
)
from autarch.ontology.protein_deamidase_activity import ProteinDeamidaseActivity
from autarch.ontology.protein_kinase_activity import ProteinKinaseActivity
from autarch.ontology.protein_lipoyl_acyltransferase_activity import (
    ProteinLipoylAcyltransferaseActivity,
)
from autarch.ontology.protein_n_acetyltransferase_activity import (
    ProteinNAcetyltransferaseActivity,
)
from autarch.ontology.protein_n_acyltransferase_activity import (
    ProteinNAcyltransferaseActivity,
)
from autarch.ontology.protein_prenyltransferase_activity import (
    ProteinPrenyltransferaseActivity,
)
from autarch.ontology.protein_serine_threonine_kinase_activity import (
    ProteinSerineThreonineKinaseActivity,
)
from autarch.ontology.protein_specific_residual_activities import (
    AcylCarrierProteinPhosphodiesteraseActivity,
    CitrateLyaseACPAcetyltransferaseActivity,
    DeoxyhypusineMonooxygenaseActivity,
    GlutaminylPeptideCyclotransferaseActivity,
    Glucose1PhosphoDMannosylglycoproteinPhosphodiesteraseActivity,
    HolocytochromeCSynthaseActivity,
    LipoylOctanoylTransferaseActivity,
    LipoateProteinLigaseActivity,
    NADDependentProteinLysineDeacylaseActivity,
    PeptideGlutaryltransferaseActivity,
    PeptideMethionineROxideReductaseActivity,
    PeptideMethionineSOxideReductaseActivity,
    PeptidylamidoglycolateLyaseActivity,
    ProlipoproteinDiacylglycerylTransferaseActivity,
    ProteinArginineADPRibosyltransferaseActivity,
    ProteinCysteinePalmitoyltransferaseActivity,
    ProteinDisulfideReductaseGlutathioneActivity,
    ProteinDisulfideReductaseNADOrNADPActivity,
    ProteinGlutamineGammaGlutamyltransferaseActivity,
    ProteinGlutamateMethylesteraseActivity,
    ProteinGlucosylgalactosylhydroxylysineGlucosidaseActivity,
    ProteinLysine6OxidaseActivity,
    ProteinMethylesteraseActivity,
    ProteinPalmitoylThioesteraseActivity,
    SulfiredoxinActivity,
    TubulinTyrosineLigaseActivity,
)
from autarch.ontology.protein_two_oxoglutarate_dependent_dioxygenase_activity import (
    ProteinTwoOxoglutarateDependentDioxygenaseActivity,
)
from autarch.ontology.protein_tyrosine_sulfotransferase_activity import (
    ProteinTyrosineSulfotransferaseActivity,
)
from autarch.ontology.protein_uridylyltransferase_activity import (
    ProteinUridylyltransferaseActivity,
)
from autarch.ontology.racemase_and_epimerase import RacemaseAndEpimerase
from autarch.ontology.racemase_and_epimerase_acting_on_amino_acids_and_derivatives import (
    RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives,
)
from autarch.ontology.ribonucleoside_triphosphate_phosphatase_activity import (
    RibonucleosideTriphosphatePhosphataseActivity,
)
from autarch.ontology.rna_polymerase import RNAPolymerase
from autarch.ontology.succinyltransferase_activity import SuccinyltransferaseActivity
from autarch.ontology.squalene_hopene_cyclase_activity import (
    SqualeneHopeneCyclaseActivity,
)
from autarch.ontology.sulfurtransferase import Sulfurtransferase
from autarch.ontology.sulfuric_ester_hydrolase import SulfuricEsterHydrolase
from autarch.ontology.sugar_phosphatase_activity import SugarPhosphataseActivity
from autarch.ontology.thiolester_hydrolase import ThiolesterHydrolase
from autarch.ontology.three_hydroxyaminophenol_mutase_activity import (
    ThreeHydroxyaminophenolMutaseActivity,
)
from autarch.ontology.transferring_acyl_groups import TransferringAcylGroups
from autarch.ontology.transferring_amino_groups import TransferringAminoGroups
from autarch.ontology.translocase_linked_to_hydrolysis import (
    TranslocaseLinkedToHydrolysis,
)
from autarch.ontology.transferase_transferring_phosphorus_containing_groups import (
    TransferaseTransferringPhosphorusContainingGroups,
)
from autarch.ontology.transferase_transferring_sulfur_containing_groups import (
    TransferaseTransferringSulfurContainingGroups,
)
from autarch.ontology.two_acetolactate_mutase_activity import (
    TwoAcetolactateMutaseActivity,
)
from autarch.ontology.two_methyleneglutarate_mutase_activity import (
    TwoMethyleneglutarateMutaseActivity,
)
from autarch.ontology.udp_arabinopyranose_mutase_activity import (
    UDPArabinopyranoseMutaseActivity,
)
from autarch.ontology.udp_galactopyranose_mutase_activity import (
    UDPGalactopyranoseMutaseActivity,
)
from autarch.ontology.udp_xylosyltransferase_activity import (
    UDPXylosyltransferaseActivity,
)
from autarch.ontology.xylosyltransferase_activity import XylosyltransferaseActivity

CHEBI_WATER = CHEBI_H2O
CHEBI_PHOSPHATE = "CHEBI:16838"
CHEBI_FRUCTOSE_BISPHOSPHATE = "CHEBI:32966"
CHEBI_FRUCTOSE_PHOSPHATE = "CHEBI:57634"
CHEBI_UDP_XYLOSE = "CHEBI:57632"
CHEBI_UDP = "CHEBI:58223"
CHEBI_UDP_GLUCOSE = "CHEBI:18066"
CHEBI_GLUCOSE = "CHEBI:4167"
CHEBI_LIMONENE_S = "CHEBI:15383"
CHEBI_O2 = "CHEBI:15379"
CHEBI_OXIDIZED_REDUCTASE = "CHEBI:58210"
CHEBI_ISOPIPERITENOL = "CHEBI:15406"
CHEBI_PHOSPHOPROTEIN = "CHEBI:61978"
CHEBI_PROTEIN = "CHEBI:46858"
CHEBI_SUCCINYL_COA = "CHEBI:57292"
CHEBI_ARGININE = "CHEBI:32682"
CHEBI_SUCCINYL_ARGININE = "CHEBI:58241"
CHEBI_ATP = "CHEBI:30616"
CHEBI_ADP = "CHEBI:456216"
CHEBI_DTTP = "CHEBI:37568"
CHEBI_DTDP = "CHEBI:58369"
CHEBI_PROTEIN_AMINO = "CHEBI:29969"
CHEBI_N_ACETYL_PROTEIN = "CHEBI:61930"
CHEBI_HYDROSULFIDE = "CHEBI:29919"
CHEBI_THIOACETATE = "CHEBI:30320"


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
        (CAcyltransferaseActivity, "RHEA:21036"),
        (CarboxylicEsterHydrolase, "RHEA:22380"),
        (CarboxylicEsterHydrolase, "RHEA:15245"),
        (CarboxylicEsterHydrolase, "RHEA:32731"),
        (SugarPhosphataseActivity, "RHEA:16689"),
        (CarbohydratePhosphataseActivity, "RHEA:16689"),
        (HydroxycinnamoyltransferaseActivity, "RHEA:12124"),
        (HydroxycinnamoyltransferaseActivity, "RHEA:23204"),
        (HydrolaseActingOnEsterBonds, "RHEA:12044"),
        (HydrolaseActingOnEsterBonds, "RHEA:12957"),
        (HydrolaseActingOnEsterBonds, "RHEA:15245"),
        (HydrolaseActingOnEsterBonds, "RHEA:15517"),
        (HydrolaseActingOnEsterBonds, "RHEA:16781"),
        (HydrolaseActingOnEsterBonds, "RHEA:17261"),
        (HydrolaseActingOnEsterBonds, "RHEA:32731"),
        (SulfuricEsterHydrolase, "RHEA:15517"),
        (SulfuricEsterHydrolase, "RHEA:17261"),
        (ThiolesterHydrolase, "RHEA:16781"),
        (AcylCoAHydrolase, "RHEA:16781"),
        (UDPXylosyltransferaseActivity, "RHEA:14721"),
        (XylosyltransferaseActivity, "RHEA:14721"),
        (LimoneneMonooxygenaseActivity, "RHEA:17945"),
        (PhosphoproteinPhosphataseActivity, "RHEA:10684"),
        (PhosphoproteinPhosphataseActivity, "RHEA:43380"),
        (PhosphoproteinPhosphataseActivity, "RHEA:47004"),
        (CatalyticActivityActingOnAProtein, "RHEA:10684"),
        (CatalyticActivityActingOnAProtein, "RHEA:43380"),
        (CatalyticActivityActingOnAProtein, "RHEA:47004"),
        (Phosphatase, "RHEA:43380"),
        (Phosphatase, "RHEA:47004"),
        (Phosphatase, "RHEA:10144"),
        (Phosphatase, "RHEA:12484"),
        (Phosphatase, "RHEA:13057"),
        (Phosphatase, "RHEA:15017"),
        (Phosphatase, "RHEA:18221"),
        (Phosphatase, "RHEA:22140"),
        (Phosphatase, "RHEA:27429"),
        (Phosphatase, "RHEA:33155"),
        (HydrolaseActingOnEsterBonds, "RHEA:10144"),
        (HydrolaseActingOnEsterBonds, "RHEA:12484"),
        (HydrolaseActingOnEsterBonds, "RHEA:13057"),
        (HydrolaseActingOnEsterBonds, "RHEA:15017"),
        (HydrolaseActingOnEsterBonds, "RHEA:18221"),
        (HydrolaseActingOnEsterBonds, "RHEA:22140"),
        (HydrolaseActingOnEsterBonds, "RHEA:27429"),
        (HydrolaseActingOnEsterBonds, "RHEA:33155"),
        (ProteinNAcyltransferaseActivity, "RHEA:21992"),
        (ProteinNAcetyltransferaseActivity, "RHEA:21992"),
        (SuccinyltransferaseActivity, "RHEA:15185"),
        (SuccinyltransferaseActivity, "RHEA:15213"),
        (SuccinyltransferaseActivity, "RHEA:27786"),
        (BiotinBiotinCarboxylCarrierProteinLigase, "RHEA:11204"),
        (RibonucleosideTriphosphatePhosphataseActivity, "RHEA:19669"),
        (PhosphoricDiesterHydrolase, "RHEA:11828"),
        (PhosphoricDiesterHydrolase, "RHEA:12969"),
        (PhosphoricDiesterHydrolase, "RHEA:16493"),
        (PhosphoricDiesterHydrolase, "RHEA:17113"),
        (PhosphoricDiesterHydrolase, "RHEA:20537"),
        (PhosphoricDiesterHydrolase, "RHEA:20185"),
        (PhosphoricDiesterHydrolase, "RHEA:24902"),
        (PhosphoricDiesterHydrolase, "RHEA:34795"),
        (PhosphoricTriesterHydrolase, "RHEA:18053"),
        (HydrolaseActingOnEsterBonds, "RHEA:12969"),
        (HydrolaseActingOnEsterBonds, "RHEA:18053"),
        (HydrolaseActingOnEsterBonds, "RHEA:20185"),
        (ProteinKinaseActivity, "RHEA:10216"),
        (ProteinKinaseActivity, "RHEA:10596"),
        (ProteinKinaseActivity, "RHEA:11424"),
        (ProteinKinaseActivity, "RHEA:11860"),
        (ProteinKinaseActivity, "RHEA:12801"),
        (ProteinKinaseActivity, "RHEA:22720"),
        (ProteinKinaseActivity, "RHEA:53904"),
        (ProteinSerineThreonineKinaseActivity, "RHEA:10216"),
        (ProteinSerineThreonineKinaseActivity, "RHEA:11424"),
        (ProteinSerineThreonineKinaseActivity, "RHEA:12801"),
        (ProteinSerineThreonineKinaseActivity, "RHEA:53904"),
        (CatalyticActivityActingOnAProtein, "RHEA:10216"),
        (CatalyticActivityActingOnAProtein, "RHEA:10596"),
        (CatalyticActivityActingOnAProtein, "RHEA:11424"),
        (CatalyticActivityActingOnAProtein, "RHEA:11860"),
        (CatalyticActivityActingOnAProtein, "RHEA:12801"),
        (CatalyticActivityActingOnAProtein, "RHEA:22720"),
        (CatalyticActivityActingOnAProtein, "RHEA:53904"),
        (ArginylTRNAProteinTransferaseActivity, "RHEA:10208"),
        (CatalyticActivityActingOnAProtein, "RHEA:10208"),
        (HydrolaseHydrolyzingNGlycosylCompounds, "RHEA:12324"),
        (HydrolaseHydrolyzingNGlycosylCompounds, "RHEA:14493"),
        (HydrolaseHydrolyzingNGlycosylCompounds, "RHEA:14885"),
        (HydrolaseHydrolyzingNGlycosylCompounds, "RHEA:16301"),
        (HydrolaseHydrolyzingNGlycosylCompounds, "RHEA:19849"),
        (HydrolaseHydrolyzingNGlycosylCompounds, "RHEA:20784"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:12324"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:14493"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:14885"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:16301"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:19849"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:20784"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:10816"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:14041"),
        (HydrolaseActingOnGlycosylBonds, "RHEA:56008"),
        (ADPRibosylarginineHydrolaseActivity, "RHEA:14885"),
        (ADPRibosylarginineHydrolaseActivity, "RHEA:20784"),
        (CatalyticActivityActingOnAProtein, "RHEA:14885"),
        (CatalyticActivityActingOnAProtein, "RHEA:20784"),
        (ProteinPrenyltransferaseActivity, "RHEA:13345"),
        (ProteinPrenyltransferaseActivity, "RHEA:21240"),
        (CatalyticActivityActingOnAProtein, "RHEA:13345"),
        (CatalyticActivityActingOnAProtein, "RHEA:21240"),
        (ProteinTwoOxoglutarateDependentDioxygenaseActivity, "RHEA:11508"),
        (ProteinTwoOxoglutarateDependentDioxygenaseActivity, "RHEA:16569"),
        (ProteinTwoOxoglutarateDependentDioxygenaseActivity, "RHEA:18945"),
        (CatalyticActivityActingOnAProtein, "RHEA:11508"),
        (CatalyticActivityActingOnAProtein, "RHEA:16569"),
        (CatalyticActivityActingOnAProtein, "RHEA:18945"),
        (ProteinDeamidaseActivity, "RHEA:16441"),
        (ProteinDeamidaseActivity, "RHEA:50676"),
        (ProteinDeamidaseActivity, "RHEA:50680"),
        (CatalyticActivityActingOnAProtein, "RHEA:16441"),
        (CatalyticActivityActingOnAProtein, "RHEA:50676"),
        (CatalyticActivityActingOnAProtein, "RHEA:50680"),
        (ProteinUridylyltransferaseActivity, "RHEA:13673"),
        (CatalyticActivityActingOnAProtein, "RHEA:13673"),
        (ProteinTyrosineSulfotransferaseActivity, "RHEA:16801"),
        (CatalyticActivityActingOnAProtein, "RHEA:16801"),
        (ProteinLipoylAcyltransferaseActivity, "RHEA:15213"),
        (ProteinLipoylAcyltransferaseActivity, "RHEA:17017"),
        (CatalyticActivityActingOnAProtein, "RHEA:15213"),
        (CatalyticActivityActingOnAProtein, "RHEA:17017"),
        (DeoxyhypusineMonooxygenaseActivity, "RHEA:14101"),
        (CatalyticActivityActingOnAProtein, "RHEA:14101"),
        (PeptideMethionineSOxideReductaseActivity, "RHEA:14217"),
        (CatalyticActivityActingOnAProtein, "RHEA:14217"),
        (PeptideMethionineROxideReductaseActivity, "RHEA:24164"),
        (CatalyticActivityActingOnAProtein, "RHEA:24164"),
        (ProteinDisulfideReductaseNADOrNADPActivity, "RHEA:18749"),
        (ProteinDisulfideReductaseNADOrNADPActivity, "RHEA:18753"),
        (ProteinDisulfideReductaseNADOrNADPActivity, "RHEA:20345"),
        (CatalyticActivityActingOnAProtein, "RHEA:18749"),
        (CatalyticActivityActingOnAProtein, "RHEA:18753"),
        (CatalyticActivityActingOnAProtein, "RHEA:20345"),
        (ProteinDisulfideReductaseGlutathioneActivity, "RHEA:21064"),
        (CatalyticActivityActingOnAProtein, "RHEA:21064"),
        (SulfiredoxinActivity, "RHEA:17545"),
        (PeptidylamidoglycolateLyaseActivity, "RHEA:20924"),
        (CatalyticActivityActingOnAProtein, "RHEA:20924"),
        (ProteinArginineADPRibosyltransferaseActivity, "RHEA:19149"),
        (CatalyticActivityActingOnAProtein, "RHEA:19149"),
        (HolocytochromeCSynthaseActivity, "RHEA:22648"),
        (CatalyticActivityActingOnAProtein, "RHEA:22648"),
        (ProteinGlucosylgalactosylhydroxylysineGlucosidaseActivity, "RHEA:11068"),
        (CatalyticActivityActingOnAProtein, "RHEA:11068"),
        (TubulinTyrosineLigaseActivity, "RHEA:17605"),
        (CatalyticActivityActingOnAProtein, "RHEA:17605"),
        (ProteinLysine6OxidaseActivity, "RHEA:24544"),
        (CatalyticActivityActingOnAProtein, "RHEA:24544"),
        (LipoylOctanoylTransferaseActivity, "RHEA:17665"),
        (CatalyticActivityActingOnAProtein, "RHEA:17665"),
        (LipoateProteinLigaseActivity, "RHEA:49288"),
        (CatalyticActivityActingOnAProtein, "RHEA:49288"),
        (AcylCarrierProteinPhosphodiesteraseActivity, "RHEA:20537"),
        (CatalyticActivityActingOnAProtein, "RHEA:20537"),
        (CitrateLyaseACPAcetyltransferaseActivity, "RHEA:20393"),
        (CatalyticActivityActingOnAProtein, "RHEA:20393"),
        (PeptideGlutaryltransferaseActivity, "RHEA:18009"),
        (CatalyticActivityActingOnAProtein, "RHEA:18009"),
        (ProteinPalmitoylThioesteraseActivity, "RHEA:19233"),
        (CatalyticActivityActingOnAProtein, "RHEA:19233"),
        (ProteinCysteinePalmitoyltransferaseActivity, "RHEA:36683"),
        (CatalyticActivityActingOnAProtein, "RHEA:36683"),
        (ProteinGlutamateMethylesteraseActivity, "RHEA:23236"),
        (CatalyticActivityActingOnAProtein, "RHEA:23236"),
        (NADDependentProteinLysineDeacylaseActivity, "RHEA:43636"),
        (NADDependentProteinLysineDeacylaseActivity, "RHEA:23500"),
        (CatalyticActivityActingOnAProtein, "RHEA:43636"),
        (CatalyticActivityActingOnAProtein, "RHEA:23500"),
        (ProteinMethylesteraseActivity, "RHEA:23236"),
        (ProteinMethylesteraseActivity, "RHEA:48520"),
        (ProteinMethylesteraseActivity, "RHEA:48548"),
        (CatalyticActivityActingOnAProtein, "RHEA:48520"),
        (CatalyticActivityActingOnAProtein, "RHEA:48548"),
        (ProteinGlutamineGammaGlutamyltransferaseActivity, "RHEA:54816"),
        (CatalyticActivityActingOnAProtein, "RHEA:54816"),
        (GlutaminylPeptideCyclotransferaseActivity, "RHEA:23652"),
        (CatalyticActivityActingOnAProtein, "RHEA:23652"),
        (ProlipoproteinDiacylglycerylTransferaseActivity, "RHEA:56712"),
        (CatalyticActivityActingOnAProtein, "RHEA:56712"),
        (CatalyticActivityActingOnAProtein, "RHEA:48876"),
        (CatalyticActivityActingOnAProtein, "RHEA:48892"),
        (CatalyticActivityActingOnAProtein, "RHEA:30983"),
        (CatalyticActivityActingOnAProtein, "RHEA:54540"),
        (
            Glucose1PhosphoDMannosylglycoproteinPhosphodiesteraseActivity,
            "RHEA:18045",
        ),
        (CatalyticActivityActingOnAProtein, "RHEA:18045"),
        (CisTransIsomerase, "RHEA:13169"),
        (CisTransIsomerase, "RHEA:21848"),
        (CisTransIsomerase, "RHEA:34455"),
        (Adenylyltransferase, "RHEA:12120"),
        (Adenylyltransferase, "RHEA:17237"),
        (Adenylyltransferase, "RHEA:21360"),
        (Adenylyltransferase, "RHEA:16529"),
        (Adenylyltransferase, "RHEA:16577"),
        (Adenylyltransferase, "RHEA:18133"),
        (Adenylyltransferase, "RHEA:19197"),
        (Adenylyltransferase, "RHEA:34407"),
        (Adenylyltransferase, "RHEA:34935"),
        (Adenylyltransferase, "RHEA:11332"),
        (Nucleotidyltransferase, "RHEA:13989"),
        (Nucleotidyltransferase, "RHEA:15225"),
        (Nucleotidyltransferase, "RHEA:16529"),
        (Nucleotidyltransferase, "RHEA:16577"),
        (Nucleotidyltransferase, "RHEA:17165"),
        (Nucleotidyltransferase, "RHEA:18133"),
        (Nucleotidyltransferase, "RHEA:18153"),
        (Nucleotidyltransferase, "RHEA:19197"),
        (Nucleotidyltransferase, "RHEA:24898"),
        (Nucleotidyltransferase, "RHEA:34407"),
        (Nucleotidyltransferase, "RHEA:34935"),
        (Nucleotidyltransferase, "RHEA:11332"),
        (Nucleotidyltransferase, "RHEA:14785"),
        (Nucleotidyltransferase, "RHEA:21248"),
        (Nucleotidyltransferase, "RHEA:22508"),
        (Nucleotidyltransferase, "RHEA:22096"),
        (Nucleotidyltransferase, "RHEA:10628"),
        (Nucleotidyltransferase, "RHEA:35647"),
        (Nucleotidyltransferase, "RHEA:35655"),
        (AntiporterActivity, "RHEA:28835"),
        (AntiporterActivity, "RHEA:28839"),
        (AntiporterActivity, "RHEA:34999"),
        (NucleobaseContainingCompoundKinase, "RHEA:11216"),
        (NucleobaseContainingCompoundKinase, "RHEA:11600"),
        (NucleobaseContainingCompoundKinase, "RHEA:12973"),
        (NucleobaseContainingCompoundKinase, "RHEA:19961"),
        (NucleobaseContainingCompoundKinase, "RHEA:20061"),
        (NucleobaseContainingCompoundKinase, "RHEA:20824"),
        (NucleobaseContainingCompoundKinase, "RHEA:27710"),
        (TransferringAminoGroups, "RHEA:10284"),
        (TransferringAminoGroups, "RHEA:14265"),
        (TransferringAminoGroups, "RHEA:14893"),
        (TransferringAminoGroups, "RHEA:18241"),
        (AcylCoAMutaseActivity, "RHEA:13141"),
        (AcylCoAMutaseActivity, "RHEA:22888"),
        (CarboxyaminoimidazoleRibonucleotideMutaseActivity, "RHEA:13193"),
        (ChorismateMutaseActivity, "RHEA:13897"),
        (CobaltPrecorrin8MethylmutaseActivity, "RHEA:16209"),
        (DRibosePyranaseActivity, "RHEA:25432"),
        (DRibosePyranaseActivity, "RHEA:25609"),
        (FourCarboxymethylFourMethylbutenolideMutaseActivity, "RHEA:19237"),
        (HydroxyaminobenzeneMutaseActivity, "RHEA:19245"),
        (IsomaltuloseSynthaseActivity, "RHEA:24032"),
        (IsochorismateSynthaseActivity, "RHEA:18985"),
        (LysolecithinAcylmutaseActivity, "RHEA:24356"),
        (MaltoseAlphaDGlucosyltransferaseActivity, "RHEA:15145"),
        (MethylaspartateMutaseActivity, "RHEA:12857"),
        (Octadecadienoate8HydroperoxideIsomeraseActivity, "RHEA:25399"),
        (Precorrin8XMethylmutaseActivity, "RHEA:22512"),
        (SqualeneHopeneCyclaseActivity, "RHEA:17637"),
        (ThreeHydroxyaminophenolMutaseActivity, "RHEA:20577"),
        (TransferringAcylGroups, "RHEA:24356"),
        (TwoAcetolactateMutaseActivity, "RHEA:16361"),
        (TwoMethyleneglutarateMutaseActivity, "RHEA:13793"),
        (UDPArabinopyranoseMutaseActivity, "RHEA:28350"),
        (UDPGalactopyranoseMutaseActivity, "RHEA:24132"),
        (IntramolecularTransferase, "RHEA:10284"),
        (IntramolecularTransferase, "RHEA:12857"),
        (IntramolecularTransferase, "RHEA:13141"),
        (IntramolecularTransferase, "RHEA:13193"),
        (IntramolecularTransferase, "RHEA:13793"),
        (IntramolecularTransferase, "RHEA:13897"),
        (IntramolecularTransferase, "RHEA:15145"),
        (IntramolecularTransferase, "RHEA:16361"),
        (IntramolecularTransferase, "RHEA:16209"),
        (IntramolecularTransferase, "RHEA:17637"),
        (IntramolecularTransferase, "RHEA:18985"),
        (IntramolecularTransferase, "RHEA:19237"),
        (IntramolecularTransferase, "RHEA:19245"),
        (IntramolecularTransferase, "RHEA:20577"),
        (IntramolecularTransferase, "RHEA:22512"),
        (IntramolecularTransferase, "RHEA:22888"),
        (IntramolecularTransferase, "RHEA:24032"),
        (IntramolecularTransferase, "RHEA:24132"),
        (IntramolecularTransferase, "RHEA:24356"),
        (IntramolecularTransferase, "RHEA:25399"),
        (IntramolecularTransferase, "RHEA:25432"),
        (IntramolecularTransferase, "RHEA:25609"),
        (IntramolecularTransferase, "RHEA:28350"),
        (IntramolecularTransferase, "RHEA:14265"),
        (IntramolecularTransferase, "RHEA:14893"),
        (IntramolecularTransferase, "RHEA:18241"),
    ],
)
def test_batch26_positive_cached_examples(classifier, rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10216",
        "RHEA:13413",
        "RHEA:14913",
        "RHEA:53904",
    ],
)
def test_broad_kinase_delegates_to_specific_kinase_children(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Kinase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10188", "RHEA:11516", "RHEA:15185", "RHEA:18565"],
)
def test_c_acyltransferase_rejects_adjacent_acyltransferase_contexts(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert CAcyltransferaseActivity().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:11516", "RHEA:17661", "RHEA:22120", "RHEA:19481"],
)
def test_succinyltransferase_rejects_hydrolysis_and_ntp_ligase_contexts(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    assert SuccinyltransferaseActivity().check_membership(reaction).is_member is False


def test_carbon_phosphorus_lyase_accepts_nonhydrolytic_phosphonate_cleavage() -> None:
    reaction = Reaction(
        left_participants=[Participant(name="alkyl phosphonate")],
        right_participants=[
            Participant(name="alkene"),
            Participant(name="phosphate"),
        ],
        label="alkyl phosphonate = alkene + phosphate",
    )

    assert CarbonPhosphorusLyase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:16749", "RHEA:18065", "RHEA:34679"],
)
def test_carbon_phosphorus_lyase_rejects_non_lyase_phosphonate_contexts(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    assert CarbonPhosphorusLyase().check_membership(reaction).is_member is False


def test_protein_prenyltransferase_rejects_nonprotein_prenyl_acceptor() -> None:
    reaction = _load_rhea_reaction("RHEA:14173")
    assert (
        ProteinPrenyltransferaseActivity().check_membership(reaction).is_member is False
    )


def test_protein_two_oxoglutarate_dioxygenase_rejects_nonprotein_donor() -> None:
    reaction = _load_rhea_reaction("RHEA:10104")
    result = ProteinTwoOxoglutarateDependentDioxygenaseActivity().check_membership(
        reaction
    )
    assert result.is_member is False


def test_protein_deamidase_rejects_c_terminal_peptidyl_glutamine() -> None:
    reaction = _load_rhea_reaction("RHEA:10032")
    result = ProteinDeamidaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_uridylyltransferase_rejects_small_molecule_uridylylation() -> None:
    reaction = _load_rhea_reaction("RHEA:19889")
    result = ProteinUridylyltransferaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_tyrosine_sulfotransferase_rejects_small_molecule_sulfation() -> None:
    reaction = _load_rhea_reaction("RHEA:10908")
    result = ProteinTyrosineSulfotransferaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_lipoyl_acyltransferase_rejects_small_molecule_acylation() -> None:
    reaction = _load_rhea_reaction("RHEA:10060")
    result = ProteinLipoylAcyltransferaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_tubulin_tyrosine_ligase_rejects_generic_atp_hydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:13065")
    result = TubulinTyrosineLigaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_disulfide_nad_reductase_rejects_glutathione_reductase() -> None:
    reaction = _load_rhea_reaction("RHEA:11740")
    result = ProteinDisulfideReductaseNADOrNADPActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_disulfide_glutathione_reductase_rejects_small_disulfide() -> None:
    reaction = _load_rhea_reaction("RHEA:11740")
    result = ProteinDisulfideReductaseGlutathioneActivity().check_membership(reaction)
    assert result.is_member is False


def test_peptide_methionine_r_oxide_reductase_rejects_small_methionine() -> None:
    reaction = _load_rhea_reaction("RHEA:21260")
    result = PeptideMethionineROxideReductaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_adp_ribosyltransferase_rejects_nad_deacylase() -> None:
    reaction = _load_rhea_reaction("RHEA:43636")
    result = ProteinArginineADPRibosyltransferaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_palmitoyl_thioesterase_rejects_transferase_direction() -> None:
    reaction = _load_rhea_reaction("RHEA:36683")
    result = ProteinPalmitoylThioesteraseActivity().check_membership(reaction)
    assert result.is_member is False


def test_protein_palmitoyltransferase_rejects_hydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:19233")
    result = ProteinCysteinePalmitoyltransferaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_nad_dependent_lysine_deacylase_rejects_adp_ribosylation() -> None:
    reaction = _load_rhea_reaction("RHEA:19149")
    result = NADDependentProteinLysineDeacylaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_lipoate_protein_ligase_rejects_octanoyl_transferase() -> None:
    reaction = _load_rhea_reaction("RHEA:17665")
    result = LipoateProteinLigaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_holocytochrome_c_synthase_rejects_protein_disulfide_redox() -> None:
    reaction = _load_rhea_reaction("RHEA:18749")
    result = HolocytochromeCSynthaseActivity().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:41944", "RHEA:48432", "RHEA:59832"])
def test_protein_kinase_rejects_non_residue_protein_conjugate_phosphorylation(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert ProteinKinaseActivity().check_membership(reaction).is_member is False


def test_protein_serine_threonine_kinase_rejects_arginine_phosphorylation() -> None:
    reaction = _load_rhea_reaction("RHEA:43384")
    assert (
        ProteinSerineThreonineKinaseActivity().check_membership(reaction).is_member
        is False
    )


def test_n_glycosyl_hydrolase_rejects_pseudouridine_phosphate_hydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:10944")
    result = HydrolaseHydrolyzingNGlycosylCompounds().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:13721", "RHEA:19053", "RHEA:24902"])
def test_glycosyl_bond_hydrolase_rejects_weak_non_carbohydrate_contexts(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    result = HydrolaseActingOnGlycosylBonds().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10772",
        "RHEA:15049",
        "RHEA:15073",
        "RHEA:17369",
        "RHEA:17465",
        "RHEA:20421",
        "RHEA:23008",
        "RHEA:28102",
        "RHEA:28130",
        "RHEA:30927",
        "RHEA:34491",
        "RHEA:36051",
        "RHEA:54540",
        "RHEA:56052",
    ],
)
def test_glycosyl_bond_hydrolase_recognizes_named_glycosidic_hydrolysis(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    result = HydrolaseActingOnGlycosylBonds().check_membership(reaction)
    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:21728", "RHEA:22132", "RHEA:23420"])
def test_glycosyl_bond_hydrolase_rejects_named_non_glycosidase_neighbors(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    result = HydrolaseActingOnGlycosylBonds().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:21152", "RHEA:23568", "RHEA:23716"])
def test_cis_trans_isomerase_rejects_adjacent_rearrangements(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert CisTransIsomerase().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:29463", "RHEA:29675", "RHEA:32823"])
def test_isomerase_rejects_transport_reactions(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Isomerase().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:10660", "RHEA:28346"])
def test_racemase_parent_cached_residuals(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert RacemaseAndEpimerase().check_membership(reaction).is_member is True


def test_atp_dependent_phenylalanine_racemase_context() -> None:
    reaction = _load_rhea_reaction("RHEA:20201")

    assert (
        RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives()
        .check_membership(reaction)
        .is_member
        is True
    )
    assert AminoAcidRacemase().check_membership(reaction).is_member is True
    assert RacemaseAndEpimerase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:15393", "RHEA:18317", "RHEA:22864"])
def test_amino_acid_racemase_accepts_free_amino_acid_scope(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert AminoAcidRacemase().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10660", "RHEA:14813", "RHEA:20033", "RHEA:22792", "RHEA:28394"],
)
def test_amino_acid_racemase_rejects_derivatized_residuals(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    assert (
        RacemaseAndEpimeraseActingOnAminoAcidsAndDerivatives()
        .check_membership(reaction)
        .is_member
        is True
    )
    assert AminoAcidRacemase().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:12048", "RHEA:25480"])
def test_coa_transferase_accepts_cached_acyl_carboxylate_exchange(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert CoATransferase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:20764", "RHEA:31555"])
def test_coa_transferase_rejects_adjacent_acyl_group_rearrangements(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert CoATransferase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:12532", "RHEA:27349", "RHEA:37067", "RHEA:37075"],
)
def test_alkylthioltransferase_cached_contexts(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Alkylthioltransferase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringSulfurContainingGroups()
        .check_membership(reaction)
        .is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:16585", "RHEA:26297", "RHEA:26333"])
def test_alkylthioltransferase_rejects_sulfur_atom_transfer_neighbors(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Alkylthioltransferase().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:16585", "RHEA:26297", "RHEA:26333"])
def test_sulfurtransferase_accepts_specialized_cached_contexts(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Sulfurtransferase().check_membership(reaction).is_member is True
    assert (
        TransferaseTransferringSulfurContainingGroups()
        .check_membership(reaction)
        .is_member
        is True
    )


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:15045", "RHEA:37067", "RHEA:37075", "RHEA:48740"],
)
def test_sulfurtransferase_rejects_adjacent_sulfur_chemistry(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Sulfurtransferase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10700", "RHEA:16665", "RHEA:19037", "RHEA:23900"],
)
def test_epoxide_hydrolase_accepts_epoxide_to_diol_hydration(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert EpoxideHydrolase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11112", "RHEA:15825", "RHEA:22544"])
def test_epoxide_hydrolase_rejects_non_epoxide_ether_hydrolysis(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert EpoxideHydrolase().check_membership(reaction).is_member is False


def test_rna_polymerase_accepts_generic_ribonucleoside_triphosphate() -> None:
    reaction = _load_rhea_reaction("RHEA:21248")
    assert RNAPolymerase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11332", "RHEA:22096", "RHEA:22508"])
def test_rna_polymerase_rejects_adjacent_polymer_nucleotide_contexts(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert RNAPolymerase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:13685", "RHEA:36391", "RHEA:36395", "RHEA:36399"],
)
def test_delta24_sterol_reductase_accepts_delta24_sterol_pairs(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Delta24SterolReductase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:18501", "RHEA:18561", "RHEA:23984"])
def test_delta24_sterol_reductase_rejects_adjacent_sterol_reductases(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Delta24SterolReductase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:18473",
        "RHEA:36327",
        "RHEA:36331",
        "RHEA:17041",
        "RHEA:24252",
        "RHEA:32039",
    ],
)
def test_adenylyltransferase_rejects_adjacent_nucleotide_transfer_contexts(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Adenylyltransferase().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:17041", "RHEA:24252", "RHEA:32039"])
def test_nucleotidyltransferase_residual_contexts_reject_hydrolases(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert Nucleotidyltransferase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11652",
        "RHEA:12068",
        "RHEA:13581",
        "RHEA:16049",
        "RHEA:21224",
        "RHEA:21920",
        "RHEA:22440",
        "RHEA:22656",
        "RHEA:23560",
        "RHEA:28090",
        "RHEA:28126",
        "RHEA:28386",
        "RHEA:34515",
    ],
)
def test_substituted_phosphate_transfer_cached_contexts(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseForOtherSubstitutedPhosphateGroups().check_membership(
        reaction
    )
    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:13017",
        "RHEA:17185",
        "RHEA:19397",
        "RHEA:21692",
        "RHEA:22484",
        "RHEA:25213",
        "RHEA:25424",
    ],
)
def test_substituted_phosphate_transfer_rejects_adjacent_contexts(rhea_id) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    result = PhosphotransferaseForOtherSubstitutedPhosphateGroups().check_membership(
        reaction
    )
    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10152",
        "RHEA:10756",
        "RHEA:11652",
        "RHEA:12068",
        "RHEA:12260",
        "RHEA:13581",
        "RHEA:13989",
        "RHEA:15225",
        "RHEA:16049",
        "RHEA:17165",
        "RHEA:18381",
        "RHEA:18629",
        "RHEA:19197",
        "RHEA:21224",
        "RHEA:21360",
        "RHEA:21920",
        "RHEA:22440",
        "RHEA:22656",
        "RHEA:23560",
        "RHEA:23880",
        "RHEA:27510",
        "RHEA:28090",
        "RHEA:28126",
        "RHEA:28386",
        "RHEA:34515",
        "RHEA:49240",
        "RHEA:22508",
        "RHEA:21248",
        "RHEA:49236",
        "RHEA:49296",
    ],
)
def test_phosphorus_transfer_aggregate_delegates_to_child_contexts(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    result = TransferaseTransferringPhosphorusContainingGroups().check_membership(
        reaction
    )
    assert result.is_member is True


def test_phosphorus_transfer_aggregate_rejects_ctp_ligase_activation() -> None:
    reaction = _load_rhea_reaction("RHEA:19397")
    result = TransferaseTransferringPhosphorusContainingGroups().check_membership(
        reaction
    )
    assert result.is_member is False


def test_phosphorus_transfer_aggregate_rejects_phosphohistidine_hydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:47964")
    result = TransferaseTransferringPhosphorusContainingGroups().check_membership(
        reaction
    )
    assert result.is_member is False


def test_antiporter_label_fallback_rejects_atpase_coupled_ion_pump() -> None:
    reaction = _load_rhea_reaction("RHEA:18353")
    assert AntiporterActivity().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "classifier",
    [ATPaseCoupledTransmembraneTransporter, TranslocaseLinkedToHydrolysis],
)
def test_atpase_coupled_translocases_accept_atp_hydrolysis_cargo(
    classifier,
) -> None:
    reaction = _load_rhea_reaction("RHEA:10192")
    assert classifier().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "classifier",
    [ATPaseCoupledTransmembraneTransporter, TranslocaseLinkedToHydrolysis],
)
def test_atpase_coupled_translocases_reject_atp_adp_exchange(classifier) -> None:
    reaction = _load_rhea_reaction("RHEA:34999")
    assert classifier().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:10216", "RHEA:25037", "RHEA:34999"])
def test_nucleobase_compound_kinase_rejects_adjacent_phosphorylations(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        NucleobaseContainingCompoundKinase().check_membership(reaction).is_member
        is False
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:13193", "RHEA:21540"])
def test_transferring_amino_groups_rejects_adjacent_intramolecular_transfers(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert TransferringAminoGroups().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:10572", "RHEA:20553", "RHEA:32131"])
def test_acyl_coa_mutase_rejects_adjacent_coa_contexts(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert AcylCoAMutaseActivity().check_membership(reaction).is_member is False


def test_chorismate_mutase_rejects_isochorismate_branch() -> None:
    reaction = _load_rhea_reaction("RHEA:18985")
    assert ChorismateMutaseActivity().check_membership(reaction).is_member is False


def test_isochorismate_synthase_rejects_prephenate_branch() -> None:
    reaction = _load_rhea_reaction("RHEA:13897")
    assert IsochorismateSynthaseActivity().check_membership(reaction).is_member is False


def test_hydroxyaminobenzene_mutase_rejects_hydroxyaminophenol_branch() -> None:
    reaction = _load_rhea_reaction("RHEA:20577")
    assert (
        HydroxyaminobenzeneMutaseActivity().check_membership(reaction).is_member
        is False
    )


def test_three_hydroxyaminophenol_mutase_rejects_aminophenol_branch() -> None:
    reaction = _load_rhea_reaction("RHEA:19245")
    assert (
        ThreeHydroxyaminophenolMutaseActivity().check_membership(reaction).is_member
        is False
    )


def test_maltose_alpha_glucosyltransferase_rejects_sucrose_isomerase() -> None:
    reaction = _load_rhea_reaction("RHEA:24032")
    assert (
        MaltoseAlphaDGlucosyltransferaseActivity().check_membership(reaction).is_member
        is False
    )


def test_isomaltulose_synthase_rejects_maltose_trehalose_branch() -> None:
    reaction = _load_rhea_reaction("RHEA:15145")
    assert IsomaltuloseSynthaseActivity().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    ("classifier", "rhea_id"),
    [
        (MethylaspartateMutaseActivity, "RHEA:13793"),
        (TwoMethyleneglutarateMutaseActivity, "RHEA:16361"),
        (TwoAcetolactateMutaseActivity, "RHEA:19237"),
        (FourCarboxymethylFourMethylbutenolideMutaseActivity, "RHEA:12857"),
    ],
)
def test_small_organic_acid_mutases_reject_adjacent_branches(
    classifier,
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    ("classifier", "rhea_id"),
    [
        (UDPGalactopyranoseMutaseActivity, "RHEA:28350"),
        (UDPArabinopyranoseMutaseActivity, "RHEA:24132"),
        (DRibosePyranaseActivity, "RHEA:24132"),
    ],
)
def test_sugar_ring_mutases_reject_adjacent_sugar_branches(
    classifier,
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    ("classifier", "rhea_id"),
    [
        (CarboxyaminoimidazoleRibonucleotideMutaseActivity, "RHEA:19317"),
        (CobaltPrecorrin8MethylmutaseActivity, "RHEA:22512"),
        (LysolecithinAcylmutaseActivity, "RHEA:16781"),
        (Octadecadienoate8HydroperoxideIsomeraseActivity, "RHEA:25395"),
        (Precorrin8XMethylmutaseActivity, "RHEA:16209"),
    ],
)
def test_final_intramolecular_transferase_children_reject_adjacent_contexts(
    classifier,
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:25282", "RHEA:30675", "RHEA:32295"])
def test_squalene_hopene_cyclase_rejects_adjacent_squalene_contexts(
    rhea_id: str,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert SqualeneHopeneCyclaseActivity().check_membership(reaction).is_member is False


def test_adp_ribosylarginine_hydrolase_rejects_dinitrogen_reductase_sibling() -> None:
    reaction = _load_rhea_reaction("RHEA:14493")

    assert HydrolaseHydrolyzingNGlycosylCompounds().check_membership(reaction).is_member
    assert (
        ADPRibosylarginineHydrolaseActivity().check_membership(reaction).is_member
        is False
    )


def test_sulfur_sulfur_hydrolase_accepts_trithionate_hydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:21884")

    assert HydrolaseActingOnSulfurSulfurBonds().check_membership(reaction).is_member


def test_sulfur_sulfur_hydrolase_rejects_sulfate_ester_hydrolysis() -> None:
    reaction = _load_rhea_reaction("RHEA:15517")

    assert (
        HydrolaseActingOnSulfurSulfurBonds().check_membership(reaction).is_member
        is False
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:10492", "RHEA:18053", "RHEA:22908"])
def test_phosphoric_diester_hydrolase_rejects_non_diester_hydrolysis(
    rhea_id,
) -> None:
    reaction = _load_rhea_reaction(rhea_id)
    assert PhosphoricDiesterHydrolase().check_membership(reaction).is_member is False


def test_structural_phosphomonoester_rule_rejects_acyl_phosphate() -> None:
    reaction = _load_rhea_reaction("RHEA:14965")

    assert Phosphatase().check_membership(reaction).is_member is False
    assert HydrolaseActingOnEsterBonds().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:11744", "RHEA:14157", "RHEA:15809"])
def test_phosphatase_rejects_non_phosphomonoester_hydrolysis(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    assert Phosphatase().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "classifier",
    [Phosphatase, PhosphoricEsterHydrolase, HydrolaseActingOnEsterBonds],
)
def test_phosphatase_rejects_threonine_synthase_rearrangement(classifier) -> None:
    reaction = _load_rhea_reaction("RHEA:10840")

    assert classifier().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:20661", "RHEA:28398", "RHEA:28783", "RHEA:28807", "RHEA:31563"],
)
def test_peptidase_accepts_peptide_fragment_hydrolysis(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    assert Peptidase().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11544", "RHEA:12476", "RHEA:15889"])
def test_peptidase_rejects_non_peptide_amide_hydrolysis(rhea_id: str) -> None:
    reaction = _load_rhea_reaction(rhea_id)

    assert Peptidase().check_membership(reaction).is_member is False


def test_phosphodiester_rule_rejects_acylphosphoadenosine() -> None:
    reaction = _load_rhea_reaction("RHEA:16837")

    assert PhosphoricDiesterHydrolase().check_membership(reaction).is_member is False
    assert HydrolaseActingOnEsterBonds().check_membership(reaction).is_member is False


def test_sugar_phosphatase_rejects_phosphoprotein_hydrolysis() -> None:
    cls = SugarPhosphataseActivity()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_PHOSPHOPROTEIN, "name": "phosphoprotein"},
            {"chebi_id": CHEBI_WATER, "name": "water"},
        ],
        right=[
            {"chebi_id": CHEBI_PROTEIN, "name": "protein"},
            {"chebi_id": CHEBI_PHOSPHATE, "name": "phosphate"},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:11064", "RHEA:16689", "RHEA:19289", "RHEA:23420"],
)
def test_sugar_phosphatase_accepts_supported_sugar_phosphate_hydrolysis(
    rhea_id: str,
) -> None:
    cls = SugarPhosphataseActivity()
    reaction = _load_rhea_reaction(rhea_id)

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:10092", "RHEA:22320", "RHEA:67004"])
def test_sugar_phosphatase_rejects_nucleotide_and_glycoside_contexts(
    rhea_id: str,
) -> None:
    cls = SugarPhosphataseActivity()
    reaction = _load_rhea_reaction(rhea_id)

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_udp_xylosyltransferase_rejects_udp_glucose_donor() -> None:
    cls = UDPXylosyltransferaseActivity()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_UDP_GLUCOSE, "name": "UDP-glucose"},
            {"chebi_id": CHEBI_GLUCOSE, "name": "glucose"},
        ],
        right=[
            {"chebi_id": CHEBI_UDP, "name": "UDP"},
            {"chebi_id": CHEBI_GLUCOSE, "name": "glycosylated product"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_limonene_monooxygenase_rejects_missing_oxygen() -> None:
    cls = LimoneneMonooxygenaseActivity()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_LIMONENE_S, "name": "(4S)-limonene"},
        ],
        right=[
            {"chebi_id": CHEBI_ISOPIPERITENOL, "name": "isopiperitenol"},
            {"chebi_id": CHEBI_OXIDIZED_REDUCTASE, "name": "oxidized reductase"},
            {"chebi_id": CHEBI_WATER, "name": "water"},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


def test_protein_n_acetyltransferase_rejects_thioacetate_transfer() -> None:
    cls = ProteinNAcetyltransferaseActivity()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_ACETYL_COA, "name": "acetyl-CoA"},
            {"chebi_id": CHEBI_HYDROSULFIDE, "name": "hydrosulfide"},
        ],
        right=[
            {"chebi_id": CHEBI_COA, "name": "CoA"},
            {"chebi_id": CHEBI_THIOACETATE, "name": "thioacetate"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:13065", "RHEA:19669", "RHEA:23680", "RHEA:28330", "RHEA:29387"],
)
def test_ribonucleoside_triphosphate_phosphatase_accepts_direct_ntp_hydrolysis(
    rhea_id: str,
) -> None:
    cls = RibonucleosideTriphosphatePhosphataseActivity()
    reaction = _load_rhea_reaction(rhea_id)

    result = cls.check_membership_impl(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10192", "RHEA:12544", "RHEA:20852", "RHEA:30199", "RHEA:36163"],
)
def test_ribonucleoside_triphosphate_phosphatase_rejects_atp_coupled_reactions(
    rhea_id: str,
) -> None:
    cls = RibonucleosideTriphosphatePhosphataseActivity()
    reaction = _load_rhea_reaction(rhea_id)

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False


def test_ribonucleoside_triphosphate_phosphatase_rejects_deoxy_triphosphate() -> None:
    cls = RibonucleosideTriphosphatePhosphataseActivity()
    reaction = _reaction(
        left=[
            {"chebi_id": CHEBI_DTTP, "name": "dTTP"},
            {"chebi_id": CHEBI_WATER, "name": "water"},
        ],
        right=[
            {"chebi_id": CHEBI_DTDP, "name": "dTDP"},
            {"chebi_id": CHEBI_PHOSPHATE, "name": "phosphate"},
            {"chebi_id": CHEBI_H_PLUS, "name": "hydron"},
        ],
    )
    assert cls.check_membership_impl(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:19797", "RHEA:17193"])
def test_carbohydrate_phosphatase_rejects_inositol_and_pi_lipid_phosphatases(
    rhea_id: str,
) -> None:
    cls = CarbohydratePhosphataseActivity()
    reaction = _load_rhea_reaction(rhea_id)

    result = cls.check_membership_impl(reaction)

    assert result.is_member is False
