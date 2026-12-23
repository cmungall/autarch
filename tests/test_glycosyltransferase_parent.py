"""Focused tests for broad glycosyltransferase parent boundaries."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.glycosyltransferase import Glycosyltransferase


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


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:19153",
        "RHEA:24392",
        "RHEA:27722",
        "RHEA:28366",
        "RHEA:28759",
        "RHEA:34183",
        "RHEA:34487",
        "RHEA:56188",
        "RHEA:16213",
        "RHEA:48904",
        "RHEA:46884",
    ],
)
def test_glycosyltransferase_accepts_label_backed_ndp_sugar_transfers(
    rhea_id: str,
) -> None:
    """Accept direct NDP-sugar transfers whose donor is visible in the label."""
    cls = Glycosyltransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11652",
        "RHEA:13581",
        "RHEA:20181",
        "RHEA:22440",
        "RHEA:28090",
        "RHEA:28126",
        "RHEA:30387",
        "RHEA:27698",
    ],
)
def test_glycosyltransferase_rejects_ump_and_phosphorylase_neighbors(
    rhea_id: str,
) -> None:
    """Reject UMP-release and NDP-sugar phosphorylase neighbors."""
    cls = Glycosyltransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:11176",
        "RHEA:13233",
        "RHEA:14125",
        "RHEA:11820",
        "RHEA:18361",
        "RHEA:35371",
    ],
)
def test_glycosyltransferase_accepts_hexosyl_and_pentosyl_child_contexts(
    rhea_id: str,
) -> None:
    """Accept glycosyl-transfer contexts already covered by curated children."""
    cls = Glycosyltransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is True


def test_glycosyltransferase_accepts_lipid_linked_oligosaccharyl_transfer() -> None:
    """Accept dolichyl-linked oligosaccharide transfer to asparaginyl protein."""
    cls = Glycosyltransferase()
    reaction = _load_rhea_reaction("RHEA:22980")
    assert cls.check_membership(reaction).is_member is True


def test_glycosyltransferase_rejects_protein_diacylglyceryl_transfer() -> None:
    """Reject lipid transfer to protein cysteine as a glycosyltransferase neighbor."""
    cls = Glycosyltransferase()
    reaction = _load_rhea_reaction("RHEA:56712")
    assert cls.check_membership(reaction).is_member is False


@pytest.mark.parametrize(
    "rhea_id",
    [
        "RHEA:10144",
        "RHEA:12484",
        "RHEA:23680",
    ],
)
def test_glycosyltransferase_rejects_nucleoside_phosphate_hydrolysis(
    rhea_id: str,
) -> None:
    """Reject water hydrolysis that can resemble reverse pentose phosphorolysis."""
    cls = Glycosyltransferase()
    reaction = _load_rhea_reaction(rhea_id)
    assert cls.check_membership(reaction).is_member is False
