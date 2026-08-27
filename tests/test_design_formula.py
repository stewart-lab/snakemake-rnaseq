"""Unit tests for app/workflow/scripts/design_formula.py."""
import pytest

from design_formula import (
    DEFAULT_DESIGN_FORMULA,
    parse_terms,
    validate_design_formula,
)


# --------------------------------------------------------------------------- #
# parse_terms
# --------------------------------------------------------------------------- #
def test_default_formula_is_single_condition_term():
    assert parse_terms(DEFAULT_DESIGN_FORMULA) == ["condition"]


def test_within_subject_formula_keeps_term_order():
    assert parse_terms("~ subject + condition") == ["subject", "condition"]


def test_whitespace_is_ignored():
    assert parse_terms("  ~subject+condition  ") == ["subject", "condition"]


@pytest.mark.parametrize("formula, expected", [
    ("~ genotype * treatment", ["genotype", "treatment"]),
    ("~ batch + condition + batch:condition", ["batch", "condition"]),
    ("~ 0 + condition", ["condition"]),
    ("~ condition + condition", ["condition"]),
])
def test_operators_and_repeats(formula, expected):
    assert parse_terms(formula) == expected


def test_function_names_are_not_treated_as_columns():
    assert parse_terms("~ factor(batch) + condition") == ["batch", "condition"]


def test_dotted_and_underscored_column_names():
    assert parse_terms("~ subject.id + time_point") == ["subject.id", "time_point"]


@pytest.mark.parametrize("formula", ["", "   ", None])
def test_empty_formula_is_rejected(formula):
    with pytest.raises(ValueError, match="empty|missing"):
        parse_terms(formula)


def test_formula_without_tilde_is_rejected():
    with pytest.raises(ValueError, match="must start with '~'"):
        parse_terms("condition")


def test_two_sided_formula_is_rejected():
    with pytest.raises(ValueError, match="one-sided"):
        parse_terms("y ~ condition")
    with pytest.raises(ValueError, match="one-sided"):
        parse_terms("~ condition ~ subject")


def test_formula_with_no_variables_is_rejected():
    with pytest.raises(ValueError, match="names no variables"):
        parse_terms("~ 1")


@pytest.mark.parametrize("formula", [
    "~ condition; rm -rf /",
    "~ `condition`",
    "~ condition $x",
    "~ condition\nsystem('ls')",
])
def test_unsupported_characters_are_rejected(formula):
    with pytest.raises(ValueError, match="unsupported character"):
        parse_terms(formula)


# --------------------------------------------------------------------------- #
# validate_design_formula
# --------------------------------------------------------------------------- #
def test_default_formula_validates_against_a_minimal_design():
    assert validate_design_formula("~ condition", ["sample", "condition"]) == ["condition"]


def test_all_terms_present_is_accepted():
    columns = ["sample", "subject", "condition"]
    assert validate_design_formula("~ subject + condition", columns) == ["subject", "condition"]


def test_missing_column_is_reported():
    with pytest.raises(ValueError) as excinfo:
        validate_design_formula("~ subject + condition", ["sample", "condition"])
    message = str(excinfo.value)
    assert "'subject'" in message
    assert "not a column of the design CSV" in message
    # the message lists what *is* available, so the fix is obvious
    assert "'sample', 'condition'" in message


def test_every_missing_column_is_reported():
    with pytest.raises(ValueError) as excinfo:
        validate_design_formula("~ subject + batch + condition", ["sample", "condition"])
    message = str(excinfo.value)
    assert "'subject'" in message
    assert "'batch'" in message


def test_function_wrapped_column_must_still_exist():
    with pytest.raises(ValueError, match="'batch'"):
        validate_design_formula("~ factor(batch) + condition", ["sample", "condition"])


def test_formula_without_condition_is_rejected():
    with pytest.raises(ValueError, match="must include 'condition'"):
        validate_design_formula("~ subject + batch", ["sample", "subject", "batch"])


def test_column_named_like_a_term_but_not_used_is_fine():
    columns = ["sample", "condition", "batch", "subject"]
    assert validate_design_formula("~ condition", columns) == ["condition"]
