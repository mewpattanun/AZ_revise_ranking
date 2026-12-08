/**
 * External links for cell lines and GEO studies (AZ feedback, Dec 2026).
 * Each returns null when there is no ID, so callers can skip the link.
 */

// Cellosaurus page of a cell line, e.g. CVCL_2037 (F-36P)
export function cellosaurusUrl(cvclId) {
  return cvclId ? `https://www.cellosaurus.org/${encodeURIComponent(cvclId)}` : null;
}

// NCBI GEO page of a study, e.g. GSE57083
export function geoUrl(gseId) {
  return gseId ? `https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=${encodeURIComponent(gseId)}` : null;
}
