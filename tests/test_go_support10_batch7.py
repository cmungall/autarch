from pathlib import Path

import pytest

from autarch.datamodel import RheaTerm
from autarch.evaluation import evaluate_reaction_class
from autarch.ontology.acyl_coa_desaturase_activity import AcylCoADesaturaseActivity
from autarch.ontology.glucosidase_activity import GlucosidaseActivity
from autarch.ontology.glycerophospholipase_activity import GlycerophospholipaseActivity
from autarch.ontology.inositol_phosphate_kinase_activity import (
    InositolPhosphateKinaseActivity,
)
from autarch.ontology.inositol_phosphate_phosphatase_activity import (
    InositolPhosphatePhosphataseActivity,
)
from autarch.ontology.lipid_kinase_activity import LipidKinaseActivity
from autarch.ontology.phosphatidylinositol_phosphate_phosphatase_activity import (
    PhosphatidylinositolPhosphatePhosphataseActivity,
)
from autarch.ontology.phospholipase_activity import PhospholipaseActivity
from autarch.ontology.prenyl_diphosphate_synthase_activity import (
    PrenylDiphosphateSynthaseActivity,
)
from autarch.ontology.sphingomyelin_phosphodiesterase_activity import (
    SphingomyelinPhosphodiesteraseActivity,
)


def _load_rhea_reaction(rhea_id: str):
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = RheaTerm.model_validate_json(line)
        if term.rhea_id == rhea_id:
            assert term.reaction is not None
            return term.reaction
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


@pytest.mark.parametrize(
    ("classifier", "rhea_id"),
    [
        (PrenylDiphosphateSynthaseActivity, "RHEA:22408"),
        (InositolPhosphatePhosphataseActivity, "RHEA:19797"),
        (PhosphatidylinositolPhosphatePhosphataseActivity, "RHEA:17193"),
        (LipidKinaseActivity, "RHEA:12709"),
        (InositolPhosphateKinaseActivity, "RHEA:11020"),
        (GlycerophospholipaseActivity, "RHEA:10604"),
        (SphingomyelinPhosphodiesteraseActivity, "RHEA:19253"),
        (GlucosidaseActivity, "RHEA:11956"),
        (AcylCoADesaturaseActivity, "RHEA:19721"),
    ],
)
def test_go_support10_batch7_positive_examples(classifier, rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert classifier().check_membership_impl(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12252",
        "RHEA:20421",
        "RHEA:21488",
        "RHEA:33795",
        "RHEA:55988",
        "RHEA:55996",
        "RHEA:56000",
    ],
)
def test_glucosidase_accepts_named_glucoside_hydrolysis(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert GlucosidaseActivity().check_membership_impl(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10076",
        "RHEA:10816",
        "RHEA:15073",
        "RHEA:28663",
        "RHEA:30927",
        "RHEA:34179",
        "RHEA:22132",
        "RHEA:56028",
    ],
)
def test_glucosidase_rejects_non_glucoside_or_non_glucose_hydrolysis(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert GlucosidaseActivity().check_membership_impl(reaction).is_member is False


def test_phospholipase_activity_wraps_glycerophospholipase():
    reaction = _load_rhea_reaction("RHEA:10604")
    assert PhospholipaseActivity().check_membership_impl(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:22408",
        "RHEA:27551",
        "RHEA:27555",
        "RHEA:27559",
        "RHEA:27563",
        "RHEA:27594",
        "RHEA:27794",
        "RHEA:27798",
        "RHEA:27802",
        "RHEA:27810",
        "RHEA:53008",
    ],
)
def test_prenyl_diphosphate_synthase_accepts_ipp_chain_extension(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert PrenylDiphosphateSynthaseActivity().check_membership_impl(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:14009", "RHEA:21676"])
def test_prenyl_diphosphate_synthase_rejects_non_ipp_dimerization(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert PrenylDiphosphateSynthaseActivity().check_membership_impl(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:19253", "RHEA:20984"])
def test_phospholipase_activity_wraps_sphingomyelin_phosphodiesterase(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert PhospholipaseActivity().check_membership_impl(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:19253", "RHEA:20984"])
def test_sphingomyelin_phosphodiesterase_accepts_sphingomyelin_hydrolysis(
    rhea_id,
):
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        SphingomyelinPhosphodiesteraseActivity()
        .check_membership_impl(reaction)
        .is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:16273", "RHEA:18765"])
def test_sphingomyelin_phosphodiesterase_rejects_sphingomyelin_synthesis(
    rhea_id,
):
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        SphingomyelinPhosphodiesteraseActivity()
        .check_membership_impl(reaction)
        .is_member
        is False
    )


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10604",
        "RHEA:10832",
        "RHEA:14445",
        "RHEA:15177",
        "RHEA:15801",
        "RHEA:18689",
        "RHEA:32907",
        "RHEA:32967",
        "RHEA:32979",
        "RHEA:32987",
        "RHEA:33159",
        "RHEA:33179",
    ],
)
def test_glycerophospholipase_accepts_acyl_glycerophospholipid_hydrolysis(
    rhea_id,
):
    reaction = _load_rhea_reaction(rhea_id)
    assert GlycerophospholipaseActivity().check_membership_impl(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10180",
        "RHEA:10412",
        "RHEA:14033",
        "RHEA:15221",
        "RHEA:17777",
        "RHEA:19253",
        "RHEA:19545",
        "RHEA:22544",
    ],
)
def test_glycerophospholipase_rejects_non_acyl_glycerophospholipid_hydrolysis(
    rhea_id,
):
    reaction = _load_rhea_reaction(rhea_id)
    assert GlycerophospholipaseActivity().check_membership_impl(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:12316",
        "RHEA:17193",
        "RHEA:22764",
        "RHEA:25017",
        "RHEA:25528",
        "RHEA:25674",
        "RHEA:32955",
    ],
)
def test_phosphatidylinositol_phosphate_phosphatase_accepts_pi_lipid_context(
    rhea_id,
):
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        PhosphatidylinositolPhosphatePhosphataseActivity()
        .check_membership(reaction)
        .is_member
        is True
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:10192", "RHEA:13065", "RHEA:28050"])
def test_phosphatidylinositol_phosphate_phosphatase_rejects_non_pi_phosphates(
    rhea_id,
):
    reaction = _load_rhea_reaction(rhea_id)
    assert (
        PhosphatidylinositolPhosphatePhosphataseActivity()
        .check_membership(reaction)
        .is_member
        is False
    )


@pytest.mark.parametrize("rhea_id", ["RHEA:27670", "RHEA:30735", "RHEA:30739"])
def test_inositol_phosphate_phosphatase_accepts_myo_inositol_products(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert InositolPhosphatePhosphataseActivity().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:11064", "RHEA:13333", "RHEA:17289"])
def test_inositol_phosphate_phosphatase_rejects_fructose_phosphates(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert InositolPhosphatePhosphataseActivity().check_membership(reaction).is_member is False


def test_inositol_phosphate_phosphatase_rejects_pyrophosphate_hydrolysis():
    reaction = _load_rhea_reaction("RHEA:22384")
    assert InositolPhosphatePhosphataseActivity().check_membership(reaction).is_member is False


@pytest.mark.parametrize("rhea_id", ["RHEA:10272", "RHEA:25948"])
def test_lipid_kinase_accepts_diacylglycerol_branches(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert LipidKinaseActivity().check_membership(reaction).is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:10224", "RHEA:10596", "RHEA:21544"])
def test_lipid_kinase_rejects_non_lipid_phosphorylations(rhea_id):
    reaction = _load_rhea_reaction(rhea_id)
    assert LipidKinaseActivity().check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "class_name",
    [
        "PrenylDiphosphateSynthaseActivity",
        "InositolPhosphatePhosphataseActivity",
        "PhosphatidylinositolPhosphatePhosphataseActivity",
        "LipidKinaseActivity",
        "InositolPhosphateKinaseActivity",
        "GlycerophospholipaseActivity",
        "SphingomyelinPhosphodiesteraseActivity",
        "GlucosidaseActivity",
        "AcylCoADesaturaseActivity",
    ],
)
def test_go_support10_batch7_eval_smoke(class_name):
    metrics = evaluate_reaction_class(class_name, cache_dir="cache", go_only=True)
    assert metrics.true_positives > 0
