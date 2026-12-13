# Versioned editions

An edition fixes the entire catalogue. The version record identifies the
source commit and the SHA-256 digests of the ZIP and every payload file.
Use a new edition for corrections. A corrected numerical result also needs
a new entry revision; a changed Hamiltonian needs a new problem ID.

## Freeze a private candidate

From a clean source commit with the [Python dependencies](../README.md#reproduce-the-reference):

```sh
python -m packe audit --recompute
python -m unittest discover -s tests
python -m packe site --output runs/site
python -m packe release 0.1.0-rc.1 --lock
python -m packe check-release runs/releases/packe-0.1.0-rc.1.zip --record releases/0.1.0-rc.1.json
```

Commit the new version record after verification. Never edit or replace an
existing record. The ZIP is generated locally under `runs/releases/`. Its
contents are the reference data, notes, external validation records and
replicas, reviewed assessments where available, Python sources, tests,
dependency list, site generator, `catalogue.json` and `manifest.json`.
Raw working directories, credentials, local environments, Git history and
generated previews are excluded. The website can be generated from the
extracted archive with Pandoc. No network service is needed to read the data.

To reproduce a version, use a clean checkout of `source_commit` in the
record, then `python -m packe release 0.1.0-rc.1 --output runs/rebuilt`
without `--lock`. Check this file against the original version record from
the later commit. ZIP members use fixed metadata and no compression. The
external record, obtained from a trusted checkout, anchors the hash of
the entire archive, including its manifest. This detects replacements;
it does not authenticate whoever supplied the record.

## Reviewed edition and DOI

Stable versions require [completed scientific review](REVIEW.md) for
every entry. Only ranges marked `accept` are eligible for recommendation.
Retain withheld ranges as labelled diagnostics. The editor must review
the scope, creators, licensing and release metadata before deposit.

1. If publication is authorized, create a dataset draft and
   [reserve a version DOI](https://help.zenodo.org/docs/deposit/describe-records/reserve-doi/).
   Zenodo makes [metadata public](https://help.zenodo.org/docs/deposit/about-records/#access)
   even when file access is restricted. A private GitHub repository does
   not require a GitHub–Zenodo integration.
2. Provide `--metadata runs/deposit.json` with `creators` (array of
   credited names), `license` (agreed SPDX identifier), `publication_date`
   (ISO date) and `version_doi` (reserved identifier, without URL prefix).
   Use `python -m packe release 1.0.0 --metadata runs/deposit.json --lock`
   to include `CITATION.cff`. Retain the metadata with the editorial record.
   The command neither reserves an identifier nor publishes a deposit.
3. Check the ZIP against its version record, upload both to the matching
   draft, confirm the record metadata and access policy, and publish.
   Confirm the minted DOI resolves to that version and recheck downloaded
   bytes. Use [New version](https://help.zenodo.org/docs/deposit/manage-versions/)
   and a new version DOI for each subsequent edition.

For private work cite the edition, source commit, problem ID, entry
revision, observable path and sampled parameters. For a published edition
cite the **version DOI** with those data coordinates; the concept DOI
alone does not select an immutable set of numerical values.
