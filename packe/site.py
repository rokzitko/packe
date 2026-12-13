"""Build a self-contained, searchable edition of the catalogue."""

import json
import re
import shutil
import subprocess
import tempfile
from html import escape
from html.parser import HTMLParser
from pathlib import Path
from urllib.parse import unquote, urlsplit

from . import review
from .reference import PROBLEMS, load_problem

ROOT = PROBLEMS.parent
GROUPS = {
    "bath": "Bath",
    "bethe": "Bethe ansatz",
    "charge": "Charge response",
    "cosine": "Fourier coefficients",
    "dynamics": "Real time",
    "green": "Matsubara Green function",
    "levels": "Energy levels",
    "limits": "Analytical limits",
    "local": "Local observables",
    "phase": "Phase",
    "phonon": "Phonon response",
    "poles": "Bound states",
    "resolved": "Finite resolution",
    "self_energy": "Self-energy",
    "spectral": "Spectra",
    "spin": "Spin response",
    "susceptibility": "Susceptibility",
    "t_matrix": "T-matrix",
    "thermo": "Thermodynamics",
    "transport": "Thermal scattering",
    "work": "Work statistics",
}
USES = {
    "precision": "Precision",
    "limit": "Analytical limit",
    "estimate": "Estimate",
    "coarse": "Coarse",
    "unresolved": "Unresolved",
}


def groups_for(observables):
    """Include physical quantities that occur under several HDF5 groups."""
    groups = {key.split("/")[0] for key in observables}
    if "spectral/Sigma" in observables or "resolved/Sigma" in observables:
        groups.add("self_energy")
    if "spectral/Y" in observables or "resolved/T_matrix" in observables:
        groups.add("t_matrix")
    if any("chi" in key.lower() for key in observables):
        groups.add("susceptibility")
    return sorted(groups)


def markdown(path, math_option):
    source = path.read_text(encoding="utf-8")
    # Normalize GitHub's protected math delimiters for Pandoc and the formula count below.
    source = re.sub(r"\$`([^`\n]+)`\$", r"$\1$", source)
    source = re.sub(r"^```math\n(.*?)\n```$", r"$$\n\1\n$$", source, flags=re.MULTILINE | re.DOTALL)
    # Pandoc's MathML writer needs the argument form of the TeX font switch.
    source = re.sub(r"\\rm ([a-zA-Z]+)", r"\\mathrm{\1}", source)
    result = subprocess.run(
        ["pandoc", "-f", "gfm+tex_math_dollars", "-t", "html5", math_option, "--wrap=none"],
        text=True,
        input=source,
        capture_output=True,
        check=True,
    )
    markup = result.stdout
    prose = re.sub(r"```.*?```|`[^`]*`", "", source, flags=re.DOTALL)
    count = (prose.count("$") - prose.count("$$")) // 2
    if result.stderr or markup.count("<math ") != count:
        raise ValueError(f"{path}: incomplete math rendering. {result.stderr}")
    markup = markup.replace("<table>", '<div class="scroll"><table>').replace(
        "</table>", "</table></div>"
    )
    markup = re.sub(
        r'(<math display="block".*?</math>)', r'<span class="formula">\1</span>', markup, flags=re.DOTALL
    )
    markup = re.sub(r'href="([^":]*?)/(?=[#"])', r'href="\1/index.html', markup)
    markup = re.sub(r'href="([^":]*?)\.md(?=[#"])', r'href="\1.html', markup)
    return markup


def write_page(root, path, title, content):
    dest = root / path
    dest.parent.mkdir(parents=True, exist_ok=True)
    up = "../" * len(dest.relative_to(root).parts[:-1])
    dest.write_text(
        f"""<!doctype html>
<html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{escape(title)} · packe</title>
<link rel="stylesheet" href="{up}site.css">
<script defer src="{up}site.js"></script></head>
<body><header><nav><a class="brand" href="{up}index.html">
<svg viewBox="0 0 52 24" width="52" height="24" aria-hidden="true">
<path stroke="currentColor" d="M8 12H49"/><g fill="currentColor">
<circle cx="8" cy="12" r="8"/><circle cx="26" cy="12" r="5"/>
<circle cx="39" cy="12" r="3"/><circle cx="48" cy="12" r="2"/></g></svg>packe</a>
<a href="{up}index.html">Catalogue</a><a href="{up}problems/EVALUATION.html">Precision</a>
<a href="{up}README.html#reproduce-the-reference">Reproduce</a>
<a href="{up}problems/REVIEW.html">Review</a></nav></header>
<main>{content}</main><footer>packe · Quantum impurity reference data
<a href="{up}catalogue.json">Catalogue JSON</a></footer></body></html>
""",
        encoding="utf-8",
    )


def fmt(value):
    if isinstance(value, list):
        a, b = value
        return f"{a:.9g}{b:+.9g}i"
    return "—" if value is None else f"{value:.9g}"


def assessment(record):
    rows = []
    for key, obs in record["observables"].items():
        shape = " × ".join(map(str, obs["shape"])) or "scalar"
        unit = escape(obs["unit"])
        blocks = []
        for section in obs["ranges"]:
            use, u = section["use"], section["max_u"]
            status = f'<span class="tag {use}">{use}</span>'
            tests = ", ".join(section["checks"])
            error = "" if u is None else f" · max u = {u:.4g}"
            block = (
                f"<p>{status} <strong>{escape(section['domain'])}</strong>{error}"
                f" · review: {section['review']}<br>{escape(section['note'])} {escape(tests)}</p>"
            )
            if "points" in section:
                body = "".join(
                    f"<tr><td>{fmt(p['x'])}</td><td>{fmt(p['value'])}</td><td>{fmt(p['u'])}</td></tr>"
                    for p in section["points"]
                )
                block += (
                    '<div class="scroll"><table class="numbers"><thead><tr>'
                    f"<th>Coordinate</th><th>Value [{unit}]</th><th>u [{unit}]</th></tr></thead>"
                    f"<tbody>{body}</tbody></table></div>"
                )
            blocks.append(block)
        anchor = key.replace("/", "-")
        rows.append(
            f'<details id="obs-{anchor}"><summary><code>{escape(key)}</code>'
            f"<span>{shape} · {unit}</span></summary>{''.join(blocks)}</details>"
        )
    return f"""<section id="assessment"><h2>Observable assessment</h2>
<p>Open a dataset for its domain, limitations and numerical checks.
<a href="../EVALUATION.html">Reading the uncertainties</a> ·
<a href="evaluation.json">Full evaluation (JSON)</a></p>{"".join(rows)}</section>"""


def options(labels):
    return "".join(f'<option value="{k}">{escape(v)}</option>' for k, v in sorted(labels.items()))


def index(records):
    rows = []
    for record in records:
        name, obs = record["id"], record["observables"]
        groups = groups_for(obs)
        labels = " · ".join(GROUPS[key] for key in groups)
        # Match both filters on the same dataset, not just the same model.
        datasets = {
            key: {
                "groups": groups_for([key]),
                "uses": sorted({r["use"] for r in data["ranges"]}),
            }
            for key, data in obs.items()
        }
        method = "NRG Ljubljana" if record["method"].startswith("NRG") else "Exact / analytic"
        params = record["parameters"]
        terms = " ".join(
            [record["model"], record["method"], *obs, *(f"{k}={v}" for k, v in params.items())]
            + [s["note"] + " " + " ".join(s["checks"]) for s in review.sections(record)]
        )
        link = f"problems/{name}/index.html"
        rows.append(
            f"""<li data-datasets="{escape(json.dumps(datasets))}" data-terms="{escape(terms)}">
<a class="entry" href="{link}"><span class="name">{name}<small>r{record["revision"]}</small></span>
<span><strong>{escape(record["title"])}</strong><small>{escape(labels)}</small></span>
<span class="method">{method}</span></a>
<a class="count" href="{link}#assessment" aria-label="{name}: {len(obs)} observables">{len(obs)} ↗</a>
</li>"""
        )
    total = sum(len(r["observables"]) for r in records)
    return f"""<div class="catalogue"><div class="intro">
<p class="eyebrow">Community reference library &nbsp; / &nbsp; Candidate edition</p>
<h1>Quantum impurity problems</h1>
<p>{len(records)} models and parameter sets · {total} observable datasets ·
<a href="README.html">Methods and verification</a> ·
<a href="README.html#contribute-results">Contribute results</a></p></div>
<form role="search" id="search">
<label>Search<input type="search" id="query" placeholder="Model, observable, U=0.1, CT-HYB…"></label>
<label>Observable<select id="group"><option value="">All observables</option>{options(GROUPS)}</select></label>
<label>Assessment<select id="use"><option value="">All ranges</option>{options(USES)}</select></label>
<button type="reset">Reset</button></form>
<div class="head"><span id="matches" aria-live="polite">{len(rows)} entries</span>
<span>Physical problem</span><span>Method</span><span>Data</span></div>
<ul id="results">{"".join(rows)}</ul>
<p hidden id="empty">No entries match. Try a shorter query or reset the filters.</p></div>"""


class Links(HTMLParser):
    def __init__(self, path):
        super().__init__()
        self.ids = set()
        self.urls = []
        self.feed(path.read_text(encoding="utf-8"))
        self.close()

    def handle_starttag(self, tag, attrs):
        for k, v in attrs:
            if k == "id":
                self.ids.add(v)
            if k in ("href", "src"):
                self.urls.append(v)


def check_links(root):
    pages = {path.resolve(): Links(path) for path in root.rglob("*.html")}
    for path, links in pages.items():
        for url in links.urls:
            parts = urlsplit(url)
            if parts.scheme in ("https", "http"):
                continue
            target = (path.parent / unquote(parts.path)).resolve() if parts.path else path
            if target.is_relative_to(root.resolve()) and target.suffix == ".py":
                source = target.relative_to(root.resolve())
                if source.parent in (Path("packe"), Path("tests")) and not target.exists():
                    target.parent.mkdir(exist_ok=True)
                    shutil.copyfile(ROOT / source, target)
            if not target.is_relative_to(root.resolve()) or not target.is_file():
                raise ValueError(f"{path}: missing link {url}")
            if parts.fragment and unquote(parts.fragment) not in pages[target].ids:
                raise ValueError(f"{path}: missing anchor {url}")


def build(destination):
    if destination.exists():
        raise FileExistsError(f"{destination} already exists")
    help_text = subprocess.check_output(["pandoc", "--help"], text=True)
    math = "--math-method=mathml" if "--math-method" in help_text else "--mathml"
    destination.parent.mkdir(exist_ok=True, parents=True)
    with tempfile.TemporaryDirectory(dir=destination.parent) as tmp:
        root = Path(tmp) / "site"
        records = []
        for md in [ROOT / "README.md", *sorted(PROBLEMS.glob("*.md"))]:
            write_page(root, md.relative_to(ROOT).with_suffix(".html"), md.stem, markdown(md, math))
        for path in sorted(PROBLEMS.glob("*/problem.yaml")):
            folder = path.parent
            record = review.assess(load_problem(folder))
            records.append(record)
            page = folder.relative_to(ROOT) / "index.html"
            body = markdown(folder / "README.md", math)
            lead, end, rest = body.partition("</p>")
            nav = '<a href="#assessment">Observable assessment ↓</a>'
            content = f"{lead} · {nav}{end}{rest}{assessment(record)}"
            write_page(root, page, record["id"], content)
            out = root / page.parent
            for name in ("problem.yaml", "reference.h5", "validation.json", "cthyb.json"):
                if (folder / name).is_file():
                    shutil.copyfile(folder / name, out / name)
            (out / "evaluation.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
        for asset in ("site.js", "site.css"):
            shutil.copyfile(Path(__file__).with_name(asset), root / asset)
        (root / "catalogue.json").write_text(json.dumps(records, indent=2, allow_nan=False) + "\n")
        write_page(root, "index.html", "Catalogue", index(records))
        check_links(root)
        root.rename(destination)
