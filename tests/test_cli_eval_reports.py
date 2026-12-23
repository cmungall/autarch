"""Tests for evaluation report file maintenance."""

from autarch.cli import (
    _remove_stale_prediction_error_reports,
    _write_prediction_error_report,
)


def test_prediction_error_report_removes_stale_file_when_empty(tmp_path) -> None:
    """Remove an obsolete FP/FN report when the current run has no rows."""
    class_dir = tmp_path / "exampleclass"
    class_dir.mkdir()
    stale_report = class_dir / "false_negatives.txt"
    stale_report.write_text("stale false negative report")

    report_file = _write_prediction_error_report(
        class_name="ExampleClass",
        class_dir=class_dir,
        filename="false_negatives.txt",
        title="False Negatives",
        rhea_ids=[],
        explanations={},
        rhea_reactions={},
    )

    assert report_file is None
    assert not stale_report.exists()


def test_prediction_error_report_writes_current_rows(tmp_path) -> None:
    """Write current FP/FN rows with labels and explanations."""
    class_dir = tmp_path / "exampleclass"
    class_dir.mkdir()

    report_file = _write_prediction_error_report(
        class_name="ExampleClass",
        class_dir=class_dir,
        filename="false_positives.txt",
        title="False Positives",
        rhea_ids=["RHEA:12345"],
        explanations={"RHEA:12345": "matched example pattern"},
        rhea_reactions={"RHEA:12345": {"label": "A + B = C"}},
    )

    assert report_file is not None
    assert report_file == class_dir / "false_positives.txt"
    report_text = report_file.read_text()
    assert "False Positives for ExampleClass" in report_text
    assert "Total: 1" in report_text
    assert "RHEA:12345: A + B = C" in report_text
    assert "matched example pattern" in report_text


def test_remove_stale_prediction_error_reports_clears_old_report_set(
    tmp_path,
) -> None:
    """Remove old per-class FP/FN reports without touching other outputs."""
    output_dir = tmp_path / "eval-results"
    class_dir = output_dir / "exampleclass"
    class_dir.mkdir(parents=True)
    (class_dir / "false_positives.txt").write_text("old fp")
    (class_dir / "false_negatives.txt").write_text("old fn")
    summary_file = output_dir / "summary_statistics.txt"
    summary_file.write_text("summary")

    removed = _remove_stale_prediction_error_reports(output_dir)

    assert removed == 2
    assert not (class_dir / "false_positives.txt").exists()
    assert not (class_dir / "false_negatives.txt").exists()
    assert summary_file.read_text() == "summary"
