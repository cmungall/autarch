"""Focused tests for NAD(P)-accepting CH-NH oxidoreductase boundaries."""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from autarch.datamodel import Reaction
from autarch.ontology.oxidoreductase_acting_on_the_ch_nh_group_of_donors_nad_or_nadp_as_acceptor import (
    OxidoreductaseActingOnTheCHNHGroupOfDonorsNADOrNADPAsAcceptor,
)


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
        "RHEA:13409",
        "RHEA:19817",
        "RHEA:19821",
        "RHEA:21268",
        "RHEA:22812",
        "RHEA:22892",
    ],
)
def test_chnh_nadp_acceptor_accepts_parent_family_nicotinamide_redox(
    rhea_id: str,
) -> None:
    """Accept parent CH-NH families when NAD(P)+ is the electron acceptor."""
    reaction = _load_rhea_reaction(rhea_id)
    result = OxidoreductaseActingOnTheCHNHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert result.is_member is True


def test_chnh_nadp_acceptor_rejects_methylammonium_release() -> None:
    """Methylammonium release is CH-NH2 dehydrogenase chemistry."""
    reaction = _load_rhea_reaction("RHEA:21768")
    result = OxidoreductaseActingOnTheCHNHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert result.is_member is False


def test_chnh_nadp_acceptor_rejects_reverse_nadph_methyltransferase() -> None:
    """Do not use parent labels to accept reverse NADPH methyl-transfer context."""
    reaction = _load_rhea_reaction("RHEA:62372")
    result = OxidoreductaseActingOnTheCHNHGroupOfDonorsNADOrNADPAsAcceptor().check_membership(
        reaction
    )

    assert result.is_member is False
