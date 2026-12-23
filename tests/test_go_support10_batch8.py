from pathlib import Path
import json

import pytest

from autarch.datamodel import Participant, Reaction
from autarch.evaluation import evaluate_reaction_class
from autarch.molecules import CHEBI_CO2, CHEBI_O2
from autarch.ontology.acetyltransferase import Acetyltransferase
from autarch.ontology.acyl_coa_dehydrogenase_activity import (
    AcylCoADehydrogenaseActivity,
)
from autarch.ontology.acyltransferase_transferring_groups_other_than_amino_acyl_groups import (
    AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups,
)
from autarch.ontology.acyltransferase import Acyltransferase
from autarch.ontology.aminoacyltransferase import Aminoacyltransferase
from autarch.ontology.amino_acid_dehydrogenase_nad_or_nadp import (
    AminoAcidDehydrogenaseNADOrNADP,
)
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh2_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHNH2GroupOfDonorsNADOrNADPAsAcceptor,
)
from autarch.ontology.beta_glucosidase_activity import BetaGlucosidaseActivity
from autarch.ontology.catalytic_activity_acting_on_a_protein import (
    CatalyticActivityActingOnAProtein,
)
from autarch.ontology.catalytic_activity_acting_on_a_glycoprotein import (
    CatalyticActivityActingOnAGlycoprotein,
)
from autarch.ontology.coa_ligase import CoALigase
from autarch.ontology.deacetylase_activity import DeacetylaseActivity
from autarch.ontology.deacylase_activity import DeacylaseActivity
from autarch.ontology.demethylase_activity import (
    CHEBI_2_OXOGLUTARATE,
    CHEBI_FORMALDEHYDE,
    CHEBI_SUCCINATE,
    DemethylaseActivity,
)
from autarch.ontology.hydro_lyase import HydroLyase
from autarch.ontology.l_amino_acid_n_acetyltransferase_activity import (
    LAminoAcidNAcetyltransferaseActivity,
)
from autarch.ontology.n_acyltransferase import NAcyltransferase
from autarch.ontology.n_acetyltransferase import NAcetyltransferase
from autarch.ontology.n_methyltransferase import NMethyltransferase
from autarch.ontology.o_acetyltransferase import OAcetyltransferase
from autarch.ontology.o_acyltransferase import OAcyltransferase
from autarch.ontology.o_methyltransferase import OMethyltransferase
from autarch.ontology.protein_methyltransferase_activity import (
    ProteinMethyltransferaseActivity,
)
from autarch.ontology.s_methyltransferase import SMethyltransferase
from autarch.ontology.steroid_dehydrogenase_activity import (
    SteroidDehydrogenaseActivity,
)
from autarch.ontology.steroid_dehydrogenase_activity_acting_on_the_ch_oh_group_of_donors_nad_or_nadp_as_acceptor import (
    SteroidDehydrogenaseActivityActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor,
)
from autarch.ontology.steroid_hydroxylase_activity import (
    SteroidHydroxylaseActivity,
)


def _load_rhea_reaction(rhea_id: str):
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


@pytest.mark.parametrize(
    ("classifier", "rhea_id"),
    [
        (ProteinMethyltransferaseActivity, "RHEA:10024"),
        (ProteinMethyltransferaseActivity, "RHEA:24000"),
        (ProteinMethyltransferaseActivity, "RHEA:48108"),
        (CatalyticActivityActingOnAProtein, "RHEA:10024"),
        (CatalyticActivityActingOnAProtein, "RHEA:11456"),
        (NMethyltransferase, "RHEA:11164"),
        (NMethyltransferase, "RHEA:15837"),
        (NMethyltransferase, "RHEA:16785"),
        (NMethyltransferase, "RHEA:43136"),
        (OMethyltransferase, "RHEA:11432"),
        (OMethyltransferase, "RHEA:17877"),
        (OMethyltransferase, "RHEA:67020"),
        (SMethyltransferase, "RHEA:11172"),
        (SMethyltransferase, "RHEA:18277"),
        (SMethyltransferase, "RHEA:22336"),
        (SMethyltransferase, "RHEA:24000"),
        (SteroidHydroxylaseActivity, "RHEA:15629"),
        (SteroidDehydrogenaseActivity, "RHEA:14929"),
        (
            SteroidDehydrogenaseActivityActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor,
            "RHEA:14929",
        ),
        (DeacetylaseActivity, "RHEA:15941"),
        (DeacetylaseActivity, "RHEA:10464"),
        (DemethylaseActivity, "RHEA:13021"),
        (AminoAcidDehydrogenaseNADOrNADP, "RHEA:11156"),
        (AminoAcidDehydrogenaseNADOrNADP, "RHEA:21768"),
        (BetaGlucosidaseActivity, "RHEA:11956"),
        (HydroLyase, "RHEA:10112"),
        (HydroLyase, "RHEA:10164"),
        (HydroLyase, "RHEA:10532"),
        (HydroLyase, "RHEA:12460"),
        (HydroLyase, "RHEA:21612"),
        (HydroLyase, "RHEA:24512"),
        (HydroLyase, "RHEA:26434"),
        (CoALigase, "RHEA:10132"),
        (CoALigase, "RHEA:19389"),
        (CoALigase, "RHEA:30543"),
        (DeacylaseActivity, "RHEA:11516"),
        (DeacylaseActivity, "RHEA:11752"),
        (DeacylaseActivity, "RHEA:17793"),
        (DeacylaseActivity, "RHEA:43636"),
        (Acyltransferase, "RHEA:10668"),
        (Acyltransferase, "RHEA:14417"),
        (Acyltransferase, "RHEA:17469"),
        (Aminoacyltransferase, "RHEA:10668"),
        (Aminoacyltransferase, "RHEA:20489"),
        (AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups, "RHEA:14417"),
        (AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups, "RHEA:15349"),
        (AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups, "RHEA:17469"),
        (AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups, "RHEA:18061"),
        (AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups, "RHEA:20325"),
        (AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups, "RHEA:23204"),
        (Acetyltransferase, "RHEA:15349"),
        (Acetyltransferase, "RHEA:20325"),
        (NAcetyltransferase, "RHEA:15349"),
        (NAcyltransferase, "RHEA:15349"),
        (NAcyltransferase, "RHEA:18061"),
        (NAcyltransferase, "RHEA:20633"),
        (NAcyltransferase, "RHEA:12921"),
        (NAcyltransferase, "RHEA:20720"),
        (NAcyltransferase, "RHEA:24180"),
        (OAcetyltransferase, "RHEA:15713"),
        (OAcetyltransferase, "RHEA:20325"),
        (OAcetyltransferase, "RHEA:22388"),
        (OAcyltransferase, "RHEA:12024"),
        (OAcyltransferase, "RHEA:17469"),
        (OAcyltransferase, "RHEA:20325"),
        (OAcyltransferase, "RHEA:21204"),
        (OAcyltransferase, "RHEA:23204"),
        (CatalyticActivityActingOnAGlycoprotein, "RHEA:11456"),
        (CatalyticActivityActingOnAGlycoprotein, "RHEA:48876"),
        (CatalyticActivityActingOnAGlycoprotein, "RHEA:48892"),
        (CatalyticActivityActingOnAGlycoprotein, "RHEA:30983"),
        (CatalyticActivityActingOnAGlycoprotein, "RHEA:54540"),
        (AcylCoADehydrogenaseActivity, "RHEA:24004"),
        (LAminoAcidNAcetyltransferaseActivity, "RHEA:24292"),
    ],
)
def test_go_support10_batch8_positive_examples(classifier, rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id", ["RHEA:11164", "RHEA:13681", "RHEA:16785", "RHEA:17105"]
)
def test_protein_methyltransferase_rejects_nonprotein_methyl_acceptors(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = ProteinMethyltransferaseActivity().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:37067", "RHEA:67020"])
def test_n_methyltransferase_requires_new_n_methyl_product(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = NMethyltransferase().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:19369", "RHEA:21556", "RHEA:24312"])
def test_n_methyltransferase_accepts_protein_residue_n_methylation(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = NMethyltransferase().check_membership(reaction)
    assert result.is_member is True


def test_n_methyltransferase_rejects_histidyl_protein_phosphorylation():
    reaction = _load_rhea_reaction("RHEA:11860")
    result = NMethyltransferase().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:26341", "RHEA:32667"])
def test_n_methyltransferase_rejects_non_n_acceptor_small_donor_transfer(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = NMethyltransferase().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:11164", "RHEA:13761", "RHEA:24000"])
def test_o_methyltransferase_requires_new_o_methyl_product(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = OMethyltransferase().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:11164", "RHEA:11432", "RHEA:42916"])
def test_s_methyltransferase_requires_new_s_methyl_product(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = SMethyltransferase().check_membership(reaction)
    assert result.is_member is False


def test_glycoprotein_hydrolase_exact_rule_rejects_generic_glycoside():
    reaction = _load_rhea_reaction("RHEA:56008")
    result = CatalyticActivityActingOnAGlycoprotein().check_membership(reaction)
    assert result.is_member is False


def test_hydro_lyase_rejects_lactone_hydrolysis():
    reaction = _load_rhea_reaction("RHEA:13337")
    result = HydroLyase().check_membership(reaction)
    assert result.is_member is False


def test_coa_ligase_rejects_coa_transfer_without_atp():
    reaction = _load_rhea_reaction("RHEA:20764")
    result = CoALigase().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10188", "RHEA:10432", "RHEA:16749", "RHEA:20764", "RHEA:54448"],
)
def test_deacylase_rejects_non_deacylation_contexts(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = DeacylaseActivity().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10432", "RHEA:18261", "RHEA:20289", "RHEA:25294"],
)
def test_deacetylase_rejects_adjacent_acetate_release_contexts(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    result = DeacetylaseActivity().check_membership(reaction)
    assert result.is_member is False


def test_aminoacyltransferase_rejects_trna_formylation():
    reaction = _load_rhea_reaction("RHEA:24380")
    result = Aminoacyltransferase().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:11016", "RHEA:12476"])
def test_catalytic_activity_acting_on_protein_rejects_small_molecule_hydrolysis(
    rhea_id,
):
    reaction = _load_rhea_reaction(rhea_id)
    result = CatalyticActivityActingOnAProtein().check_membership(reaction)
    assert result.is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:12252", "RHEA:14041", "RHEA:21488", "RHEA:31347"],
)
def test_beta_glucosidase_accepts_beta_d_glucoside_hydrolysis(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert BetaGlucosidaseActivity().check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:10076", "RHEA:20421", "RHEA:32675", "RHEA:28130"],
)
def test_beta_glucosidase_rejects_non_beta_glucoside_hydrolysis(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert BetaGlucosidaseActivity().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:12296", "RHEA:15013", "RHEA:21756"])
def test_beta_glucosidase_rejects_retained_glucoside_products(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert BetaGlucosidaseActivity().check_membership(reaction).is_member is False


def test_demethylase_accepts_generic_dna_nucleobase_demethylation():
    reaction = Reaction(
        left_participants=[
            Participant(name="a methylated nucleobase within DNA"),
            Participant(chebi_id=CHEBI_2_OXOGLUTARATE),
            Participant(chebi_id=CHEBI_O2),
        ],
        right_participants=[
            Participant(name="a nucleobase within DNA"),
            Participant(chebi_id=CHEBI_FORMALDEHYDE),
            Participant(chebi_id=CHEBI_SUCCINATE),
            Participant(chebi_id=CHEBI_CO2),
        ],
    )
    assert DemethylaseActivity().check_membership(reaction).is_member is True


def test_ch_nh2_nadp_acceptor_accepts_dehydroquinate_synthase_context():
    cls = OxidoreductaseActingOnTheCHNH2GroupOfDonorsNADOrNADPAsAcceptor()
    reaction = _load_rhea_reaction("RHEA:25956")

    result = cls.check_membership(reaction)

    assert result.is_member is True
    assert "dehydroquinate" in result.explanation.lower()


def test_ch_nh2_nadp_acceptor_rejects_folate_glycine_decarboxylation():
    cls = OxidoreductaseActingOnTheCHNH2GroupOfDonorsNADOrNADPAsAcceptor()
    reaction = _load_rhea_reaction("RHEA:27758")

    result = cls.check_membership(reaction)

    assert result.is_member is False
    assert "folate" in result.explanation.lower()


def test_amino_acid_dehydrogenase_rejects_dehydroquinate_synthase_boundary():
    reaction = _load_rhea_reaction("RHEA:25956")

    result = AminoAcidDehydrogenaseNADOrNADP().check_membership(reaction)

    assert result.is_member is False
    assert "dehydroquinate" in result.explanation.lower()


@pytest.mark.parametrize(
    "class_name",
    [
        "CatalyticActivityActingOnAProtein",
        "ProteinMethyltransferaseActivity",
        "NMethyltransferase",
        "OMethyltransferase",
        "SMethyltransferase",
        "SteroidHydroxylaseActivity",
        "SteroidDehydrogenaseActivity",
        "SteroidDehydrogenaseActivityActingOnTheCHOHGroupOfDonorsNADOrNADPAsAcceptor",
        "DeacetylaseActivity",
        "Aminoacyltransferase",
        "DemethylaseActivity",
        "AminoAcidDehydrogenaseNADOrNADP",
        "BetaGlucosidaseActivity",
        "HydroLyase",
        "CoALigase",
        "DeacylaseActivity",
        "Acyltransferase",
        "AcyltransferaseTransferringGroupsOtherThanAminoAcylGroups",
        "Acetyltransferase",
        "NAcetyltransferase",
        "NAcyltransferase",
        "OAcetyltransferase",
        "OAcyltransferase",
        "CatalyticActivityActingOnAGlycoprotein",
        "AcylCoADehydrogenaseActivity",
        "LAminoAcidNAcetyltransferaseActivity",
    ],
)
def test_go_support10_batch8_eval_smoke(class_name):
    metrics = evaluate_reaction_class(class_name, cache_dir="cache", go_only=True)
    assert metrics.true_positives > 0
