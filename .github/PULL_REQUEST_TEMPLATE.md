## What this changes and why

<!-- Not what the diff shows (the diff already shows that) -- why this
change exists. -->

## Design decision

<!-- If this introduces or changes an architectural decision, link the
new/updated entry in docs/DESIGN_DECISIONS.md. If it's a small, purely
corrective fix with no design decision behind it, say so instead. -->

## Testing

<!-- What did you actually run, and what happened? "Added tests" is
not the same as "ran the tests and confirmed they pass." -->

- [ ] `pytest tests/ -m "not slow"` passes
- [ ] `pytest tests/` (full suite, including `slow`) passes, if this
      touches a real GROMACS/ACPYPE/CGenFF/OpenFF/docking-engine
      boundary
- [ ] New tests added for the new/changed behavior

## Evidence ledger

<!-- If this change adds a real, verified claim (new capability,
benchmark result, validated consistency check), add a corresponding
entry to the evidence ledger (docs/EVIDENCE_LEDGER.md is the index; entries
go in the part file under docs/evidence/ that it names). If not applicable,
say so. -->

## Checklist

- [ ] Scoped to one logical change (see CONTRIBUTING.md)
- [ ] No new mocking introduced at a real scientific-tool boundary
- [ ] Docs updated if this changes user-facing behavior
