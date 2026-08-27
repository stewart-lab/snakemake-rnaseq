#!/usr/bin/env python3
"""Parsing and validation for the user-supplied DESeq2 design formula.

The design formula is set in the config YAML (``design_formula``) and defaults
to ``~ condition``. It is an R formula, so a within-subject (paired) design is
written ``~ subject + condition`` and a batch-corrected design
``~ batch + condition``.

Every variable named in the formula must be a column in the design CSV, so a
typo (or a column the user forgot to add) fails immediately with a readable
message instead of an opaque R error deep into the pipeline.
"""
import re

DEFAULT_DESIGN_FORMULA = "~ condition"

# The column every formula must use: the contrasts CSV names control/treatment
# levels of `condition`, and DESeq2 is asked for `contrast = c("condition", ...)`.
REQUIRED_TERM = "condition"

# R identifiers: start with a letter or a dot, then letters/digits/dot/underscore.
_IDENTIFIER_RE = re.compile(r"[A-Za-z.][A-Za-z0-9._]*")

# Characters an R formula may contain. Deliberately strict: it keeps typos
# obvious, and the formula is interpolated into a shell command by the Snakefile.
_ALLOWED_CHARS_RE = re.compile(r"^[A-Za-z0-9._~+*:/^()|,\-\s]*$")


def parse_terms(formula):
    """Return the variable names used in an R design formula, in order.

    Function calls are stepped over, so ``~ factor(batch) + condition`` yields
    ``["batch", "condition"]``. Numeric literals (``~ 0 + condition``) are not
    variables and are ignored.
    """
    if formula is None:
        raise ValueError("design formula is missing; expected something like '~ condition'")

    formula = formula.strip()
    if not formula:
        raise ValueError("design formula is empty; expected something like '~ condition'")

    if not _ALLOWED_CHARS_RE.match(formula):
        bad = sorted({c for c in formula if not _ALLOWED_CHARS_RE.match(c)})
        raise ValueError(
            f"design formula '{formula}' contains unsupported character(s): "
            f"{', '.join(repr(c) for c in bad)}"
        )

    if formula.count("~") > 1 or (not formula.startswith("~") and "~" in formula):
        raise ValueError(
            f"design formula '{formula}' must be one-sided: exactly one '~', with "
            "nothing to the left of it"
        )

    if not formula.startswith("~"):
        raise ValueError(
            f"design formula '{formula}' must start with '~' (e.g. '~ condition')"
        )

    rhs = formula[1:]

    terms = []
    for match in _IDENTIFIER_RE.finditer(rhs):
        if rhs[match.end():].lstrip().startswith("("):
            continue  # a function name, not a column
        name = match.group()
        if name not in terms:
            terms.append(name)

    if not terms:
        raise ValueError(
            f"design formula '{formula}' names no variables; expected something "
            "like '~ condition' or '~ subject + condition'"
        )

    return terms


def validate_design_formula(formula, columns):
    """Check the formula against the design CSV's columns; return its terms.

    Raises ValueError naming the offending variables if any term is not a
    column of the design CSV, or if the formula omits `condition`.
    """
    terms = parse_terms(formula)
    columns = list(columns)

    missing = [t for t in terms if t not in columns]
    if missing:
        raise ValueError(
            f"design formula '{formula.strip()}' uses "
            f"{'variables' if len(missing) > 1 else 'variable'} "
            f"{', '.join(repr(m) for m in missing)}, which "
            f"{'are' if len(missing) > 1 else 'is'} not "
            f"{'columns' if len(missing) > 1 else 'a column'} of the design CSV. "
            f"Columns in the design CSV: {', '.join(repr(c) for c in columns)}."
        )

    if REQUIRED_TERM not in terms:
        raise ValueError(
            f"design formula '{formula.strip()}' must include '{REQUIRED_TERM}': "
            f"the contrasts CSV names {REQUIRED_TERM} levels to compare, and each "
            f"contrast is tested on the {REQUIRED_TERM} coefficients."
        )

    return terms
