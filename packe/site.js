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
  const matches = document.getElementById("matches");
  const normalize = s => s.toLowerCase().replaceAll("γ", "gamma").replaceAll("ω", "omega")
    .replaceAll("χ", "chi").replaceAll("σ", "sigma").replaceAll("δ", "delta")
    .replace(/[‐‑–—_]/g, "-");
  const rows = [...document.querySelectorAll("#results li")].map(row => ({
    row,
    groups: row.dataset.groups.split(" "),
    terms: normalize(row.textContent + " " + row.dataset.terms)
  }));
  function filter() {
    const words = normalize(query.value).trim().split(/\s+/);
    let count = 0;
    for (const {row, groups, terms} of rows) {
      row.hidden = (group.value && !groups.includes(group.value)) ||
        !words.every(w => terms.includes(w));
      if (!row.hidden) count++;
    }
    matches.textContent = `${count} ${count === 1 ? "entry" : "entries"}`;
    document.getElementById("empty").hidden = count !== 0;
  }
  function update() {
    const params = new URLSearchParams();
    if (query.value) params.set("q", query.value);
    if (group.value) params.set("group", group.value);
    history.replaceState(null, "", "#" + params);
    filter();
  }
  const params = new URLSearchParams(location.hash.slice(1));
  query.value = params.get("q") || "";
  group.value = params.get("group") || "";
  form.addEventListener("input", update);
  form.addEventListener("submit", event => event.preventDefault());
  form.addEventListener("reset", () => queueMicrotask(update));
  filter();
}
