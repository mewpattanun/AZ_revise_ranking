import { useState, useCallback, useMemo, useEffect } from "react";
import SearchBar from "./components/SearchBar/SearchBar.jsx";
import FilterPanel from "./components/FilterPanel/FilterPanel.jsx";
import ResultsTable from "./components/ResultsTable/ResultsTable.jsx";
import DetailPanel from "./components/DetailPanel/DetailPanel.jsx";
import CompareView from "./components/CompareView/CompareView.jsx";
import DocsModal from "./components/DocsModal/DocsModal.jsx";
import { methodLabel as rnaMethodLabel } from "./compareMethods";
import SensitivityModal from "./components/SensitivityModal/SensitivityModal.jsx";
import { rankCellLines, getSensitivity } from "./api";
import { MAX_GENES } from "./limits";
import { exportResultsCsv } from "./exportCsv";
import { VERSION_LABEL, GIT_COMMIT, BUILD_DATE } from "./version";
import styles from "./App.module.css";

const DEFAULT_FILTERS = {
  w_rna: 0.7,
  w_protein: 0.3,
  mutation_mode: "ignore",
  driver_only: false,
  fusion_mode: "ignore",
  disease_filter: null,
  lineage_filter: null,
  subtype_filter: null,
  filter_mode: "filter",  // "filter" = hard exclude, "boost" = Q6 soft boost
  require_protein: false,
  top_n: 20,
  sources: ["depmap", "hpa"],
  // What "low" means for LOW genes (AZ priority 5): "off" | "measurable"
  low_expression_mode: "off",
  // Hard filter (AZ request): cell lines below 1 TPM for a HIGH gene are left
  // out, since a line that does not express a gene you want HIGH is not a
  // candidate. Always on; there is no tick box any more.
  exclude_below_1_high: true,
  // RNA scale: robust z only (AZ feedback, Dec 2026). The API still accepts
  // standard_z and log2_tpm, but the website no longer offers them.
  rna_method: "robust_z",
};

export default function App() {
  /* Search state */
  const [genes, setGenes] = useState([]);
  const [filters, setFilters] = useState(DEFAULT_FILTERS);

  /* Results state */
  const [results, setResults] = useState(null);
  const [loading, setLoading] = useState(false);
  const [error, setError] = useState(null);
  const [sensitivity, setSensitivity] = useState(null);
  const [sensitivityLoading, setSensitivityLoading] = useState(false);
  // Snapshot of filters at the time of the last successful search — used to
  // detect when the current filters differ, so we can prompt the user to
  // refresh the results.
  const [lastSearchedFilters, setLastSearchedFilters] = useState(null);
  // Genes at the time of the last successful search — same purpose.
  const [lastSearchedGenes, setLastSearchedGenes] = useState(null);
  // Backend scoring version from the last /api/rank response (shown in the
  // version badge tooltip; older backends do not send it).
  const [scoringVersion, setScoringVersion] = useState(null);
  // Plain-language notes from the backend about the last result, e.g. a LOW
  // gene that does not separate the cell lines shown.
  const [notes, setNotes] = useState([]);

  /* Selection & panels */
  const [selected, setSelected] = useState([]);
  const [detailId, setDetailId] = useState(null);
  const [showCompare, setShowCompare] = useState(false);
  const [docsTab, setDocsTab] = useState(null); // null = closed, "docs" | "sources" | "methods"
  const [showSensitivity, setShowSensitivity] = useState(false);
  const [sensitivityNotice, setSensitivityNotice] = useState(null);

  /* Gene management */
  const addGene = useCallback((gene) => {
    setGenes((prev) => (prev.length >= MAX_GENES ? prev : [...prev, gene]));
  }, []);

  // Mutation/fusion filters are for single-gene searches only: the panel hides
  // them when there are 2+ genes. Reset them too, so a hidden filter never
  // changes the results.
  const multiGene = genes.length > 1;
  useEffect(() => {
    if (!multiGene) return;
    setFilters((f) =>
      f.mutation_mode === "ignore" && f.fusion_mode === "ignore" && !f.driver_only
        ? f
        : { ...f, mutation_mode: "ignore", fusion_mode: "ignore", driver_only: false }
    );
  }, [multiGene]);

  const removeGene = useCallback((hugo) => {
    setGenes((prev) => prev.filter((g) => g.hugo !== hugo));
  }, []);

  const handleFilterChange = useCallback((newFilters) => {
    setFilters(newFilters);
  }, []);

  /* Request body for /api/rank from the current genes and filters */
  function buildApiParams() {
    // Protein is always included in scoring (only the 3 RNA sources are
    // user-toggleable), so ensure "protein" is always in sources.
    const sourcesWithProtein = filters.sources.includes("protein")
      ? filters.sources
      : [...filters.sources, "protein"];

    // Route disease/lineage/subtype to filter or boost params based on mode
    const isBoost = filters.filter_mode === "boost";
    const apiParams = {
      genes: genes.map((g) => ({ hugo: g.hugo, direction: g.direction })),
      ...filters,
      sources: sourcesWithProtein,
      // In boost mode: clear hard filters, set Q6 targets
      disease_filter: isBoost ? null : filters.disease_filter,
      lineage_filter: isBoost ? null : filters.lineage_filter,
      subtype_filter: isBoost ? null : filters.subtype_filter,
      target_disease: isBoost ? filters.disease_filter : null,
      target_lineage: isBoost ? filters.lineage_filter : null,
      target_subtype: isBoost ? filters.subtype_filter : null,
      q6_boost_enabled: isBoost,
      // Mutation/fusion filters only apply to single-gene searches
      mutation_mode: multiGene ? "ignore" : filters.mutation_mode,
      fusion_mode: multiGene ? "ignore" : filters.fusion_mode,
    };
    // frontend-only fields, don't send them
    delete apiParams.filter_mode;
    delete apiParams.driver_only;
    return apiParams;
  }

  /* Sensitivity needs a finished search. Before that, the button explains why. */
  const sensitivityReady = !!sensitivity || sensitivityLoading;

  function handleSensitivityClick() {
    if (sensitivityReady) {
      setSensitivityNotice(null);
      setShowSensitivity(true);
    } else if (genes.length === 0) {
      setSensitivityNotice("Add a gene first, then click Find Cell Lines. Sensitivity opens after a search.");
    } else if (!results) {
      setSensitivityNotice("Click Find Cell Lines first. Sensitivity opens after a search.");
    } else {
      setSensitivityNotice("Sensitivity is not available for this search. Try searching again.");
    }
  }

  // The notice goes away by itself, and when Sensitivity becomes available.
  useEffect(() => {
    if (!sensitivityNotice) return;
    const t = setTimeout(() => setSensitivityNotice(null), 5000);
    return () => clearTimeout(t);
  }, [sensitivityNotice]);
  useEffect(() => {
    if (sensitivityReady) setSensitivityNotice(null);
  }, [sensitivityReady]);

  /* Run ranking */
  async function handleSearch() {
    if (genes.length === 0) return;
    setLoading(true);
    setError(null);
    setResults(null);
    setNotes([]);
    setSelected([]);

    const apiParams = buildApiParams();
    try {
      const res = await rankCellLines(apiParams);
      setResults(res.results);
      setScoringVersion(res.query?.scoring_version ?? null);
      setNotes(res.notes ?? []);
      setLastSearchedFilters(filters);
      setLastSearchedGenes(genes);

      // P7: fetch weight sensitivity in the background — doesn't block
      // the main results. Shows which top candidates are weight-sensitive.
      setSensitivity(null);
      setSensitivityLoading(true);
      getSensitivity(apiParams)
        .then((s) => setSensitivity(s))
        .catch(() => setSensitivity(null))   // sensitivity is optional UX
        .finally(() => setSensitivityLoading(false));
    } catch (err) {
      setError(err.message);
    } finally {
      setLoading(false);
    }
  }

  /* Selection handlers */
  function handleToggleSelect(id) {
    if (id === "COMPARE") {
      setShowCompare(true);
      return;
    }
    if (id === "CLEAR") {
      setSelected([]);
      return;
    }
    setSelected((prev) =>
      prev.includes(id) ? prev.filter((x) => x !== id) : [...prev, id]
    );
  }

  function handleSelectAll(selectAll) {
    if (!displayedResults) return;
    setSelected(selectAll ? displayedResults.map((r) => r.ach_id) : []);
  }

  // Apply the "Driver only" filter on the client after ranking. Only active
  // when Mutation Filter = Include and Driver only is checked. Ranks are
  // recomputed so the displayed list is contiguous (1, 2, 3, ...).
  const displayedResults = useMemo(() => {
    if (!results) return null;
    const shouldFilter =
      lastSearchedFilters?.mutation_mode === "include" && filters.driver_only;
    if (!shouldFilter) return results;
    const filtered = results.filter(
      (r) => Array.isArray(r.mutations) && r.mutations.some((m) => m.is_driver)
    );
    return filtered.map((r, i) => ({ ...r, rank: i + 1 }));
  }, [results, lastSearchedFilters, filters.driver_only]);

  /* Highest score in the current results — used so the detail panel can colour
     its score with the same ratio-based thresholds as the results table. */
  const maxScore =
    displayedResults && displayedResults.length > 0
      ? Math.max(...displayedResults.map((r) => r.score))
      : 0;

  /* Detect pending changes: filters (or gene list) differ from the last search.
     driver_only is excluded because it filters live on the frontend and doesn't
     need a re-search. */
  // What the shown results were ranked with: the last search, not the sidebar as
  // edited since (driver_only is live, so it comes from the sidebar).
  const shownGenes = lastSearchedGenes || genes;
  const shownFilters = lastSearchedFilters
    ? { ...lastSearchedFilters, driver_only: filters.driver_only }
    : filters;

  const hasPendingChanges = useMemo(() => {
    if (!results || !lastSearchedFilters) return false;
    const stripDriverOnly = (f) => {
      const { driver_only, ...rest } = f;
      return rest;
    };
    const filtersChanged =
      JSON.stringify(stripDriverOnly(filters)) !==
      JSON.stringify(stripDriverOnly(lastSearchedFilters));
    const genesChanged =
      JSON.stringify(genes) !== JSON.stringify(lastSearchedGenes);
    return filtersChanged || genesChanged;
  }, [filters, lastSearchedFilters, genes, lastSearchedGenes, results]);

  return (
    <div className={styles.app}>
      {/* ── Header ── */}
      <header className={styles.header}>
        <div className={styles.headerLeft}>
          <div className={styles.logo}>
            Cell<span className={styles.logoAccent}>Line</span>Finder
          </div>
          <span
            className={styles.headerTag}
            title={
              `Website ${VERSION_LABEL}\nCommit ${GIT_COMMIT}\nBuilt ${BUILD_DATE}` +
              (scoringVersion ? `\nScoring ${scoringVersion}` : "\nScoring version: run a search to see it")
            }
          >
            {/* Commit hash and build date are in the tooltip (hover) */}
            {VERSION_LABEL}
          </span>
        </div>
        <div className={styles.headerRight}>
          <button className={styles.headerLink} onClick={() => setDocsTab("docs")}>Documentation</button>
          <button className={styles.headerLink} onClick={() => setDocsTab("sources")}>Data Sources</button>
          <button className={styles.headerLink} onClick={() => setDocsTab("methods")}>Methods</button>
          <span className={styles.sensWrap}>
            <button
              className={`${styles.headerLink} ${sensitivityReady ? "" : styles.headerLinkOff}`}
              onClick={handleSensitivityClick}
              aria-disabled={!sensitivityReady}
              title="Weight sensitivity analysis"
            >
              Sensitivity
            </button>
            {sensitivityNotice && (
              <div className={styles.sensNotice} role="status">
                {sensitivityNotice}
              </div>
            )}
          </span>
        </div>
      </header>

      <div className={styles.main}>
        {/* ── Left sidebar: Search Query ── */}
        <aside className={styles.sidebar}>
          <div className={styles.sidebarSection}>
            <h2 className={styles.sidebarTitle}>Search Query</h2>
            <SearchBar genes={genes} onAddGene={addGene} onRemoveGene={removeGene} />
          </div>

          <div className={styles.sidebarSection}>
            <FilterPanel
              filters={filters}
              onChange={handleFilterChange}
              hasLowGene={genes.some((g) => g.direction === "low")}
              multiGene={multiGene}
            />
          </div>

          <div className={styles.sidebarSection}>
            <button
              className={styles.searchBtn}
              onClick={handleSearch}
              disabled={genes.length === 0 || loading}
            >
              {loading ? "Searching..." : "Find Cell Lines"}
            </button>
            {error && <div className={styles.error}>{error}</div>}
          </div>
        </aside>

        {/* ── Right content: Results ── */}
        <main className={styles.content}>
          {displayedResults && displayedResults.length > 0 && (
            <div className={styles.resultsHeader}>
              <h2 className={styles.resultsTitle}>Results</h2>
              <div style={{ display: "flex", alignItems: "center", gap: "12px", marginLeft: "auto" }}>
                {hasPendingChanges && (
                  <span style={{ fontSize: "13px", color: "#f0b429", fontWeight: 500 }}>
                    Filters changed — refresh to update
                  </span>
                )}
                <button
                  onClick={handleSearch}
                  disabled={loading || genes.length === 0}
                  style={{
                    padding: "6px 14px",
                    fontSize: "13px",
                    borderRadius: "6px",
                    border: hasPendingChanges ? "1px solid #f0b429" : "1px solid #ccc",
                    background: hasPendingChanges ? "#fff8e6" : "#fff",
                    color: hasPendingChanges ? "#b8860b" : "#555",
                    cursor: loading ? "wait" : "pointer",
                    fontWeight: hasPendingChanges ? 600 : 400,
                  }}
                >
                  {loading ? "Refreshing..." : "↻ Refresh"}
                </button>
                <button
                  onClick={() => exportResultsCsv({ results: displayedResults, genes: shownGenes, filters: shownFilters })}
                  style={{
                    padding: "6px 14px",
                    fontSize: "13px",
                    borderRadius: "6px",
                    border: "1px solid #ccc",
                    background: "#fff",
                    color: "#555",
                    cursor: "pointer",
                  }}
                  title="Download results as CSV"
                >
                  Export CSV
                </button>
                <span className={styles.resultsMeta}>
                  Showing <b>{displayedResults.length}</b> cell lines · Ranked by{" "}
                  <b>
                    {/* Backend defaults: scoring_method=robust_z, multi_gene_method=geometric */}
                    {rnaMethodLabel(lastSearchedFilters?.rna_method || "robust_z")}
                    {lastSearchedGenes?.length > 1 && " + Geometric Mean"}
                  </b>
                </span>
              </div>
            </div>
          )}

          {/* Notes about the result, e.g. a gene no cell line expresses or a LOW
              gene below 1 TPM in every line shown. Also shown when there are no results, so
              the user sees WHY the list is empty (AZ request). */}
          {!loading && results && notes.length > 0 && (
            <div className={styles.resultNotes} role="note">
              {notes.map((n) => (
                <p key={n} className={styles.resultNote}>
                  <span className={styles.resultNoteIcon} aria-hidden="true">ℹ</span>
                  {n}
                </p>
              ))}
            </div>
          )}

          {/* Empty-state: a search was run but no cell lines matched. */}
          {results && (!displayedResults || displayedResults.length === 0) && !loading && (
            <div className={styles.emptyState}>
              <div className={styles.emptyIcon}>🔍</div>
              <div className={styles.emptyTitle}>
                {notes.length > 0 ? "No cell lines to show" : "No cell lines match your search criteria"}
              </div>
              {hasPendingChanges && (
                <button
                  onClick={handleSearch}
                  disabled={loading || genes.length === 0}
                  style={{
                    marginTop: "12px",
                    padding: "8px 16px",
                    fontSize: "13px",
                    borderRadius: "6px",
                    border: "1px solid #f0b429",
                    background: "#fff8e6",
                    color: "#b8860b",
                    fontWeight: 600,
                    cursor: "pointer",
                  }}
                >
                  ↻ Refresh with current filters
                </button>
              )}
            </div>
          )}

          {!results && !loading && (
            <div className={styles.emptyState}>
              <div className={styles.emptyIcon}>🔬</div>
              <div className={styles.emptyTitle}>Add genes to begin</div>
              <p className={styles.emptyText}>
                Search for target genes on the left, set your filters, then click
                "Find Cell Lines" to rank cell lines by multi-omics expression.
              </p>
            </div>
          )}

          <ResultsTable
            results={displayedResults}
            loading={loading}
            sensitivity={sensitivity}
            sensitivityLoading={sensitivityLoading}
            selected={selected}
            onToggleSelect={handleToggleSelect}
            onSelectAll={handleSelectAll}
            onRowClick={setDetailId}
            mutationMode={shownFilters.mutation_mode}
            fusionMode={shownFilters.fusion_mode}
            boostMode={shownFilters.filter_mode === "boost"}
          />
        </main>
      </div>

      {/* Detail slide-in */}
      {detailId && (
        <DetailPanel
          achId={detailId}
          genes={shownGenes}
          resultRow={displayedResults?.find((r) => r.ach_id === detailId)}
          maxScore={maxScore}
          rnaMethod={lastSearchedFilters?.rna_method || "robust_z"}
          wRna={shownFilters.w_rna}
          wProtein={shownFilters.w_protein}
          mutationMode={shownFilters.mutation_mode}
          fusionMode={shownFilters.fusion_mode}
          onClose={() => setDetailId(null)}
          sensitivity={sensitivity}
        />
      )}

      {/* Compare modal */}
      {showCompare && (
        <CompareView
          achIds={selected}
          genes={genes}
          onClose={() => setShowCompare(false)}
        />
      )}

      {/* Docs modal */}
      {docsTab && (
        <DocsModal initialTab={docsTab} onClose={() => setDocsTab(null)} />
      )}
      {showSensitivity && (
        <SensitivityModal
          data={sensitivity}
          loading={sensitivityLoading}
          onClose={() => setShowSensitivity(false)}
        />
      )}

    </div>
  );
}
