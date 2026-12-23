"""Focused tests for missing EC level-3 shells with support >= 6."""

from __future__ import annotations

from autarch.classifier import ReactionClassifier
from autarch.ontology.ec_prefix_aggregate import aggregate_child_classes
from autarch.ontology.transferring_hydroxy_groups import TransferringHydroxyGroups


ALL_LEVEL3_SUPPORT6_EC_SHELLS = {
    "ActingOnGTPInvolvedInCellularAndSubcellularMovement",
    "ActingOnIronSulfurProteinsAsDonorsWithNADOrNADPAsAcceptor",
    "ActingOnOtherCompounds",
    "ActingOnOtherNitrogenousCompoundsAsDonorsWithACytochromeAsAcceptor",
    "ActingOnTheCHNHGroupOfDonorsWithOtherAcceptors",
    "CycloLigases",
    "FormingCarbonCarbonBonds",
    "InterconvertingKetoAndEnolGroups",
    "LyasesActingOnAmidesAmidinesEtc",
    "OxidizingMetalIonsWithNADOrNADPAsAcceptor",
    "PhosphorusOxygenLyases",
    "TransferringHydroxyGroups",
}


def test_level3_support6_ec_shells_are_discoverable() -> None:
    classifier = ReactionClassifier()
    assert ALL_LEVEL3_SUPPORT6_EC_SHELLS <= set(classifier.reaction_classes)


def test_level3_support6_ec_shells_without_curated_children_are_empty() -> None:
    expected_empty = {
        "1.16.1.-",
        "1.18.1.-",
        "1.5.99.-",
        "1.7.2.-",
        "3.6.5.-",
        "4.6.1.-",
        "5.1.99.-",
        "5.3.2.-",
        "6.3.3.-",
        "6.4.1.-",
    }

    for ec_prefix in expected_empty:
        assert aggregate_child_classes(ec_prefix, "Dummy") == ()


def test_ec_432_shell_has_peptidylamidoglycolate_lyase_child() -> None:
    child_names = {
        child.__name__ for child in aggregate_child_classes("4.3.2.-", "Dummy")
    }

    assert "PeptidylamidoglycolateLyaseActivity" in child_names


def test_ec_544_shell_has_expected_child() -> None:
    child_names = {child.__name__ for child in TransferringHydroxyGroups.CHILD_CLASSES}

    assert {
        "HydroxyaminobenzeneMutaseActivity",
        "IsochorismateSynthaseActivity",
        "ThreeHydroxyaminophenolMutaseActivity",
    } <= child_names
