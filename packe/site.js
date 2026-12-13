function reveal() {
  const section = document.getElementById(location.hash.slice(1));
  if (section?.tagName === "DETAILS") section.open = true;
}

reveal();
window.addEventListener("hashchange", reveal);

const form = document.getElementById("search");
if (form) {
  const query = document.getElementById("query");
  const group = document.getElementById("group");
  const use = document.getElementById("use");
  const matches = document.getElementById("matches");
  const normalize = s => s.toLowerCase().replaceAll("γ", "gamma").replaceAll("ω", "omega")
    .replaceAll("χ", "chi").replaceAll("σ", "sigma").replaceAll("δ", "delta")
    .replace(/[‐‑–—_]/g, "-");
  const rows = [...document.querySelectorAll("#results li")].map(row => ({
    row,
    datasets: Object.entries(JSON.parse(row.dataset.datasets)),
    link: row.querySelector(".count"),
    terms: normalize(row.textContent + " " + row.dataset.terms)
  }));
  function filter() {
    const words = normalize(query.value).trim().split(/\s+/);
    let count = 0;
    for (const {row, datasets, link, terms} of rows) {
      const selected = datasets.filter(([, d]) =>
        (!group.value || d.groups.includes(group.value)) &&
        (!use.value || d.uses.includes(use.value)));
      row.hidden = !selected.length || !words.every(w => terms.includes(w));
      if (row.hidden) continue;
      count++;
      const n = selected.length;
      link.textContent = `${n} ↗`;
      link.hash = n === 1 ? "obs-" + selected[0][0].replaceAll("/", "-") : "assessment";
      link.title = selected.map(([key]) => key).join(", ");
      link.setAttribute("aria-label", `${n} matching datasets: ${link.title}`);
    }
    matches.textContent = `${count} ${count === 1 ? "entry" : "entries"}`;
    document.getElementById("empty").hidden = count !== 0;
  }
  function update() {
    const params = new URLSearchParams();
    if (query.value) params.set("q", query.value);
    if (group.value) params.set("group", group.value);
    if (use.value) params.set("use", use.value);
    history.replaceState(null, "", "#" + params);
    filter();
  }
  const params = new URLSearchParams(location.hash.slice(1));
  query.value = params.get("q") || "";
  group.value = params.get("group") || "";
  use.value = params.get("use") || "";
  form.addEventListener("input", update);
  form.addEventListener("submit", event => event.preventDefault());
  form.addEventListener("reset", event => {
    event.preventDefault();
    query.value = group.value = use.value = "";
    update();
  });
  filter();
}
