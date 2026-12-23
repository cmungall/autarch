"""Focused tests for broad acyltransferase child-context bridges."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.acyltransferase import Acyltransferase


def _load_rhea_reaction(rhea_id: str) -> Reaction:
    """Load a cached RHEA reaction by master identifier."""
    for line in Path("cache/rhea_reactions.jsonl").read_text().splitlines():
        if not line.strip():
            continue
        term = json.loads(line)
        if term["rhea_id"] != rhea_id:
            continue
        return Reaction.model_validate(
            {
                **term["reaction"],
                "label": term.get("label", ""),
            }
        )
    raise AssertionError(f"Missing cached RHEA reaction: {rhea_id}")


def test_acyltransferase_parent_accepts_protein_n_acyl_child_context() -> None:
    """Accept protein N-terminal acylation through the broad acyltransferase parent."""
    reaction = _load_rhea_reaction("RHEA:50504")

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10584",
        "RHEA:10588",
        "RHEA:12240",
        "RHEA:14993",
        "RHEA:18565",
        "RHEA:22896",
        "RHEA:23068",
    ],
)
def test_acyltransferase_parent_accepts_reductive_malonyl_chain_assembly(
    rhea_id: str,
) -> None:
    """Accept NADPH-coupled malonyl-CoA chain assembly as acyltransferase."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:20393", "RHEA:22836"])
def test_acyltransferase_parent_accepts_acyl_carrier_contexts(rhea_id: str) -> None:
    """Accept exact ACP acyl-transfer child and malonyl-ACP condensation rows."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is True


def test_acyltransferase_parent_accepts_trehalose_mycolyl_transesterification() -> None:
    """Accept trehalose mycolyl transfer without requiring a CoA/ACP carrier."""
    reaction = _load_rhea_reaction("RHEA:23472")

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is True


def test_acyltransferase_parent_accepts_sulfur_oxyanion_acyl_phosphate_transfer() -> (
    None
):
    """Accept acyl-phosphate transfer to a sulfur oxyanion with phosphate release."""
    reaction = _load_rhea_reaction("RHEA:24204")

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:20473", "RHEA:37059"])
def test_acyltransferase_parent_accepts_acyl_adenylate_transfer(
    rhea_id: str,
) -> None:
    """Accept activated acyl adenylates transferring acyl groups with AMP release."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    ["RHEA:23500", "RHEA:24364", "RHEA:43636", "RHEA:63640"],
)
def test_acyltransferase_parent_accepts_nad_dependent_acyl_adp_ribose_transfer(
    rhea_id: str,
) -> None:
    """Accept NAD-dependent transfer from acyl-lysyl protein to ADP-ribose."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is True


@pytest.mark.parametrize("rhea_id", ["RHEA:13273", "RHEA:15921"])
def test_acyltransferase_parent_rejects_neighboring_lipid_sugar_transfers(
    rhea_id: str,
) -> None:
    """Reject lipid glycosyl/sulfate transfers that retain existing acyl esters."""
    reaction = _load_rhea_reaction(rhea_id)

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is False


def test_acyltransferase_parent_rejects_nad_glycohydrolase_without_acyl_lysyl() -> None:
    """Reject NAD hydrolysis without acyl-lysyl protein transfer."""
    reaction = _load_rhea_reaction("RHEA:16301")

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is False


def test_acyltransferase_parent_rejects_sam_methylation_acyl_carrier() -> None:
    """Keep ordinary SAM methylation around an acyl carrier out."""
    reaction = _load_rhea_reaction("RHEA:16925")

    result = Acyltransferase().check_membership(reaction)

    assert result.is_member is False
