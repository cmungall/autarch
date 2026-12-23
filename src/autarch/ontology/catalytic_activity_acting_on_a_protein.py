"""catalytic activity, acting on a protein."""

from autarch.ontology.arginyl_trna_protein_transferase_activity import (
    ArginylTRNAProteinTransferaseActivity,
)
from autarch.ontology.adp_ribosylarginine_hydrolase_activity import (
    ADPRibosylarginineHydrolaseActivity,
)
from autarch.ontology.biotin_biotin_carboxyl_carrier_protein_ligase import (
    BiotinBiotinCarboxylCarrierProteinLigase,
)
from autarch.ontology.catalytic_activity_acting_on_a_glycoprotein import (
    CatalyticActivityActingOnAGlycoprotein,
)
from autarch.ontology.go_aggregate import ExplicitGoAggregate
from autarch.ontology.leucyl_trna_protein_transferase_activity import (
    LeucylTRNAProteinTransferaseActivity,
)
from autarch.ontology.lysine_n_methyltransferase_activity import (
    LysineNMethyltransferaseActivity,
)
from autarch.ontology.peptide_o_fucosyltransferase import PeptideOFucosyltransferase
from autarch.ontology.peptidyl_prolyl_cis_trans_isomerase import (
    PeptidylProlylCisTransIsomerase,
)
from autarch.ontology.protein_deglycase import ProteinDeglycase
from autarch.ontology.protein_deamidase_activity import ProteinDeamidaseActivity
from autarch.ontology.protein_histidine_phosphatase_activity import (
    ProteinHistidinePhosphataseActivity,
)
from autarch.ontology.protein_kinase_activity import ProteinKinaseActivity
from autarch.ontology.protein_lipoyl_acyltransferase_activity import (
    ProteinLipoylAcyltransferaseActivity,
)
from autarch.ontology.protein_lysine_n_methyltransferase_activity import (
    ProteinLysineNMethyltransferaseActivity,
)
from autarch.ontology.protein_methyltransferase_activity import (
    ProteinMethyltransferaseActivity,
)
from autarch.ontology.protein_n_acetyltransferase_activity import (
    ProteinNAcetyltransferaseActivity,
)
from autarch.ontology.protein_n_acyltransferase_activity import (
    ProteinNAcyltransferaseActivity,
)
from autarch.ontology.protein_o_acetylglucosaminyltransferase_activity import (
    ProteinOAcetylglucosaminyltransferaseActivity,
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
from autarch.ontology.phosphoprotein_phosphatase_activity import (
    PhosphoproteinPhosphataseActivity,
)
from autarch.ontology.sumo_transferase import SUMOTransferase
from autarch.ontology.ubiquitin_protein_ligase import UbiquitinProteinLigase


class CatalyticActivityActingOnAProtein(ExplicitGoAggregate):
    """catalytic activity, acting on a protein."""

    GO_ID = "GO:0140096"
    CONCEPT_PHRASE = "catalytic activity, acting on a protein"
    CHILD_CLASSES = (
        ProteinDeglycase,
        SUMOTransferase,
        UbiquitinProteinLigase,
        BiotinBiotinCarboxylCarrierProteinLigase,
        PeptidylProlylCisTransIsomerase,
        PeptideOFucosyltransferase,
        ProteinMethyltransferaseActivity,
        ProteinNAcyltransferaseActivity,
        ProteinNAcetyltransferaseActivity,
        ProteinKinaseActivity,
        ProteinSerineThreonineKinaseActivity,
        PhosphoproteinPhosphataseActivity,
        ProteinHistidinePhosphataseActivity,
        ProteinOAcetylglucosaminyltransferaseActivity,
        ProteinPrenyltransferaseActivity,
        ProteinTwoOxoglutarateDependentDioxygenaseActivity,
        ProteinDeamidaseActivity,
        ProteinUridylyltransferaseActivity,
        ProteinTyrosineSulfotransferaseActivity,
        ProteinLipoylAcyltransferaseActivity,
        DeoxyhypusineMonooxygenaseActivity,
        PeptideMethionineSOxideReductaseActivity,
        PeptideMethionineROxideReductaseActivity,
        ProteinDisulfideReductaseNADOrNADPActivity,
        ProteinDisulfideReductaseGlutathioneActivity,
        PeptidylamidoglycolateLyaseActivity,
        ProteinArginineADPRibosyltransferaseActivity,
        HolocytochromeCSynthaseActivity,
        ProteinGlucosylgalactosylhydroxylysineGlucosidaseActivity,
        TubulinTyrosineLigaseActivity,
        ProteinLysine6OxidaseActivity,
        LipoylOctanoylTransferaseActivity,
        LipoateProteinLigaseActivity,
        AcylCarrierProteinPhosphodiesteraseActivity,
        CitrateLyaseACPAcetyltransferaseActivity,
        PeptideGlutaryltransferaseActivity,
        ProteinPalmitoylThioesteraseActivity,
        ProteinCysteinePalmitoyltransferaseActivity,
        ProteinGlutamateMethylesteraseActivity,
        NADDependentProteinLysineDeacylaseActivity,
        ProteinMethylesteraseActivity,
        ProteinGlutamineGammaGlutamyltransferaseActivity,
        GlutaminylPeptideCyclotransferaseActivity,
        ProlipoproteinDiacylglycerylTransferaseActivity,
        Glucose1PhosphoDMannosylglycoproteinPhosphodiesteraseActivity,
        CatalyticActivityActingOnAGlycoprotein,
        ArginylTRNAProteinTransferaseActivity,
        LeucylTRNAProteinTransferaseActivity,
        ADPRibosylarginineHydrolaseActivity,
        ProteinLysineNMethyltransferaseActivity,
        LysineNMethyltransferaseActivity,
    )
