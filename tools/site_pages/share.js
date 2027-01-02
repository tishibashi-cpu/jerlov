// Only settings in the supplied domain can enter the calculation.
const settings = new URLSearchParams(window.location.search);
function restore(target, choices, prefix = "") {
  for (const [key, domain] of Object.entries(choices)) {
    const raw = settings.get(prefix + key);
    if (raw === null || !raw.trim()) continue;
    if (Array.isArray(domain)) {
      const match = domain.find((v) => String(v) === raw);
      if (match !== undefined) target[key] = match;
    } else if (Number.isFinite(+raw) && domain(+raw)) {
      target[key] = +raw;
    }
  }
}
function linkSettings(values) {
  const address = new URL(window.location.href);
  address.search = new URLSearchParams(values).toString();
  document.getElementById("settings-link").href = address.href;
}
