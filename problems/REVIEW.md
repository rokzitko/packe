# Scientific review

Each entry starts as a candidate. An independent researcher evaluates the
physical conventions, numerical accuracy and proposed use of individual
[observable ranges](EVALUATION.md). A verification run, agreement between
solvers and a review by the calculation's author do not constitute independent
approval. No recommendation follows automatically from passing tests.

## Reviewer workflow

Use the checkout under review and record the commit in `checks_performed`.

```sh
mkdir -p runs
python -m packe verify sc-002
python -m packe evaluate sc-002
python -m packe evaluate sc-002 --json > runs/sc-assessment.json
python -m packe review sc-002 --template runs/sc-review.json
```

1. Reconstruct the model, units, operator definitions, basis order and limits
   from the notes and YAML. Check the stored quantities against the HDF5
   axes and the normalization of a second calculation or analytical result.
2. Record the checks actually performed, including parameters, solver and
   version, discrepancies, evidence location and independence from the primary
   implementation. For a numerical reference, inspect individual convergence
   series, shared approximations and the resolution of the proposed inference.
3. Enter the reviewer's name, ISO date, independence attestation and
   `checks_performed`. For each range give a reason and a decision:
   `accept` for the stated use, `withhold` when useful only as a diagnostic,
   or `revise` for a correction requiring another review. Remove any ranges
   not reviewed; they remain pending. A range labelled `unresolved` cannot
   be accepted. Preserve `id`, `revision`, evidence hashes and scope keys.
4. Validate the proposed record. The editor checks identity, independence,
   reasoning and supporting material before retaining the reviewed file
   under `problems/sc-002/reviews/<reviewer>.json` in a reviewed commit.

```sh
python -m packe review sc-002 --check runs/sc-review.json
python -m packe review sc-002
python -m packe audit
```

The [validator](../packe/review.py) checks consistency, not identity or
scientific judgement. Records bind the model, data, validation, entry and
shared notes, CT-HYB evidence where present, and the complete evaluated
dataset. Changed evidence invalidates old decisions. Preserve superseded
reviews in version history and request a new assessment. A request to
revise takes priority over withholding, which takes priority over acceptance.
Review is complete only with at least one accepted range, explicit decisions
on all ranges and no outstanding revisions. A release must distinguish
accepted and withheld values. An editor decides whether to publish.
