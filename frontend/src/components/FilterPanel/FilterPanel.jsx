import { useState, useEffect, useMemo } from "react";
import { getDiseases, getLineages, getDiseaseLineageMapping, getSubtypes, getDiseaseLineageSubtypeMapping } from "../../api";
import styles from "./FilterPanel.module.css";
import { LOW_EXPRESSION_MODES } from "../../expression";

const MODE_OPTIONS = ["ignore", "include", "exclude"];

// Tooltip for each Ignore / Include / Exclude button.
const MODE_HELP = {
  mutation: {
    ignore: "Do not use mutation status.",
    include: "Keep only cell lines with a mutation in the searched gene.",
    exclude: "Remove cell lines with a mutation in the searched gene.",
  },
  fusion: {
    ignore: "Do not use fusion status.",
    include: "Keep only cell lines with a fusion involving the searched gene.",
    exclude: "Remove cell lines with a fusion involving the searched gene.",
  },
};

const DATA_SOURCES = [
  { key: "depmap", label: "DepMap" },
  { key: "hpa", label: "HPA" },
];

export default function FilterPanel({ filters, onChange, hasLowGene = false, multiGene = false }) {
  const [allDiseases, setAllDiseases] = useState([]);
  const [allLineages, setAllLineages] = useState([]);
  const [allSubtypes, setAllSubtypes] = useState([]);
  const [mapping, setMapping] = useState([]);
  const [tripleMapping, setTripleMapping] = useState([]);

  useEffect(() => {
    getDiseases()
      .then((d) => setAllDiseases(d.values || []))
      .catch((err) => console.error("Failed to load diseases:", err));
    getLineages()
      .then((d) => setAllLineages(d.values || []))
      .catch((err) => console.error("Failed to load lineages:", err));
    getSubtypes()
      .then((d) => setAllSubtypes(d.values || []))
      .catch((err) => console.error("Failed to load subtypes:", err));
    getDiseaseLineageMapping()
      .then((d) => setMapping(d.pairs || []))
      .catch((err) => console.error("Failed to load mapping:", err));
    getDiseaseLineageSubtypeMapping()
      .then((d) => setTripleMapping(d.triples || []))
      .catch((err) => console.error("Failed to load triple mapping:", err));
  }, []);

  const diseases = allDiseases;

  const lineages = useMemo(() => {
    if (!filters.disease_filter) return allLineages;
    const valid = new Set(
      mapping.filter((p) => p.disease === filters.disease_filter).map((p) => p.lineage)
    );
    return allLineages.filter((l) => valid.has(l));
  }, [allLineages, mapping, filters.disease_filter]);

  const subtypes = useMemo(() => {
    let filtered = tripleMapping;
    if (filters.disease_filter) {
      filtered = filtered.filter((t) => t.disease === filters.disease_filter);
    }
    if (filters.lineage_filter) {
      filtered = filtered.filter((t) => t.lineage === filters.lineage_filter);
    }
    const valid = new Set(filtered.map((t) => t.subtype));
    return allSubtypes.filter((s) => valid.has(s));
  }, [allSubtypes, tripleMapping, filters.disease_filter, filters.lineage_filter]);

  function set(key, value) {
    const next = { ...filters, [key]: value };

    if (key === "disease_filter") {
      if (value === null) {
        next.lineage_filter = null;
        next.subtype_filter = null;
        // Reset boost mode when all tissue filters are cleared
        next.filter_mode = "filter";
      } else {
        // Reset lineage if no longer valid for new disease
        if (filters.lineage_filter) {
          const validLineages = new Set(
            mapping.filter((p) => p.disease === value).map((p) => p.lineage)
          );
          if (!validLineages.has(filters.lineage_filter)) {
            next.lineage_filter = null;
          }
        }
        // Reset subtype if no longer valid
        if (filters.subtype_filter) {
          const validSubs = new Set(
            tripleMapping
              .filter((t) => t.disease === value && (!next.lineage_filter || t.lineage === next.lineage_filter))
              .map((t) => t.subtype)
          );
          if (!validSubs.has(filters.subtype_filter)) {
            next.subtype_filter = null;
          }
        }
      }
    }

    if (key === "lineage_filter") {
      // Reset subtype if no longer valid for new lineage
      if (filters.subtype_filter) {
        const validSubs = new Set(
          tripleMapping
            .filter((t) => (!next.disease_filter || t.disease === next.disease_filter) && (!value || t.lineage === value))
            .map((t) => t.subtype)
        );
        if (!validSubs.has(filters.subtype_filter)) {
          next.subtype_filter = null;
        }
      }
    }

    // Reset boost mode when all tissue filters are cleared
    if (!next.disease_filter && !next.lineage_filter && !next.subtype_filter) {
      next.filter_mode = "filter";
    }

    onChange(next);
  }

  return (
    <div className={styles.panel}>
      <h3 className={styles.title}>Filters & Options</h3>

      <div className={styles.grid}>
        {/* What "low" means — only when a gene is set to LOW (AZ priority 5) */}
        {hasLowGene && (
          <div className={styles.field}>
            <label className={styles.label}>Low expression means</label>
            <div className={styles.modeToggle}>
              {LOW_EXPRESSION_MODES.map((m) => (
                <button
                  key={m.key}
                  className={`${styles.modeBtn} ${styles.lowModeBtn} ${
                    (filters.low_expression_mode || "off") === m.key ? styles.mode_include : ""
                  }`}
                  onClick={() => set("low_expression_mode", m.key)}
                >
                  {m.label}
                </button>
              ))}
            </div>
            <span className={styles.hint}>
              {LOW_EXPRESSION_MODES.find((m) => m.key === (filters.low_expression_mode || "off"))?.hint}
            </span>
          </div>
        )}

        {/* Disease dropdown */}
        <div className={styles.field}>
          <label className={styles.label}>Disease</label>
          <select
            className={styles.select}
            value={filters.disease_filter || ""}
            onChange={(e) => set("disease_filter", e.target.value || null)}
          >
            <option value="">All diseases</option>
            {diseases.map((d) => (
              <option key={d} value={d}>
                {d}
              </option>
            ))}
          </select>
        </div>

        {/* Lineage dropdown */}
        <div className={styles.field}>
          <label className={styles.label}>Lineage</label>
          <select
            className={styles.select}
            value={filters.lineage_filter || ""}
            onChange={(e) => set("lineage_filter", e.target.value || null)}
          >
            <option value="">All lineages</option>
            {lineages.map((l) => (
              <option key={l} value={l}>
                {l}
              </option>
            ))}
          </select>
        </div>

        {/* Subtype dropdown */}
        <div className={styles.field}>
          <label className={styles.label}>Subtype</label>
          <select
            className={styles.select}
            value={filters.subtype_filter || ""}
            onChange={(e) => set("subtype_filter", e.target.value || null)}
          >
            <option value="">All subtypes</option>
            {subtypes.map((s) => (
              <option key={s} value={s}>
                {s}
              </option>
            ))}
          </select>
        </div>

        {/* Filter / Boost mode toggle */}
        {(filters.disease_filter || filters.lineage_filter || filters.subtype_filter) && (
          <div className={styles.field}>
            <label className={styles.label}>Mode</label>
            <div className={styles.modeToggle}>
              <button
                className={`${styles.modeBtn} ${filters.filter_mode === "filter" ? styles.mode_exclude : ""}`}
                onClick={() => set("filter_mode", "filter")}
              >
                Filter
              </button>
              <button
                className={`${styles.modeBtn} ${filters.filter_mode === "boost" ? styles.mode_include : ""}`}
                onClick={() => set("filter_mode", "boost")}
              >
                Boost
              </button>
            </div>
            <span className={styles.hint}>
              {filters.filter_mode === "filter"
                ? "Only show matching cell lines"
                : "Prefer matching, keep all results"}
            </span>
          </div>
        )}

        {/* Scoring and genomic options: always shown. They were in an
            "Advanced Filters" dropdown when there were many more filters. */}
        <div className={styles.moreFilters}>

            {/* ── GROUP: Scoring ── */}
            <div className={styles.groupHeader}>Scoring</div>

            {/* RNA Sources */}
            <div className={styles.field}>
              <label className={styles.label}>RNA Sources</label>
              <div className={styles.sourceChecks}>
                {DATA_SOURCES.map((src) => {
                  const sources = filters.sources || ["depmap", "hpa"];
                  const checked = sources.includes(src.key);
                  return (
                    <label key={src.key} className={styles.sourceCheck}>
                      <input
                        type="checkbox"
                        checked={checked}
                        onChange={(e) => {
                          const next = e.target.checked
                            ? [...sources, src.key]
                            : sources.filter((s) => s !== src.key);
                          if (next.length === 0) return;
                          onChange({ ...filters, sources: next });
                        }}
                      />
                      {src.label}
                    </label>
                  );
                })}
              </div>
            </div>

            {/* RNA:Protein weight slider */}
            <div className={styles.field}>
              <label className={styles.label}>
                RNA: {Math.round(filters.w_rna * 100)}% — Protein:{" "}
                {Math.round(filters.w_protein * 100)}%
              </label>
              <input
                type="range"
                className={styles.slider}
                min="50"
                max="100"
                step="5"
                value={Math.round(filters.w_rna * 100)}
                onChange={(e) => {
                  const rna = parseInt(e.target.value) / 100;
                  onChange({ ...filters, w_rna: rna, w_protein: +(1 - rna).toFixed(2) });
                }}
              />
            </div>

            {/* Top-N slider */}
            <div className={styles.field}>
              <label className={styles.label}>Show top {filters.top_n} results</label>
              <input
                type="range"
                className={styles.slider}
                min="5"
                max="50"
                step="5"
                value={filters.top_n}
                onChange={(e) => set("top_n", parseInt(e.target.value))}
              />
            </div>

            {/* P6: Require protein evidence */}
            <div className={styles.checkField}>
              <label className={styles.checkLabel}>
                <input
                  type="checkbox"
                  checked={filters.require_protein}
                  onChange={(e) => set("require_protein", e.target.checked)}
                />
                Require protein evidence
              </label>
            </div>

            {/* ── GROUP: Genomic Filters ── */}
            <div className={styles.groupHeader}>Genomic Filters</div>

            {/* Mutation/fusion filters only for a single-gene search: with several
                genes they are hidden (and reset in App.jsx). */}
            {multiGene ? (
              <span className={styles.hint}>
                Mutation and fusion filters are available when you search one gene.
              </span>
            ) : (
            <>

            {/* What the three buttons mean (same for Mutation and Fusion) */}
            <div className={styles.modeHelp}>
              <div><strong>Ignore</strong>: do not use the filter.</div>
              <div><strong>Include</strong>: keep only cell lines that have it.</div>
              <div><strong>Exclude</strong>: remove cell lines that have it.</div>
            </div>

            {/* Mutation mode */}
            <div className={styles.field}>
              <label className={styles.label}>Mutation</label>
              <div className={styles.modeToggle}>
                {MODE_OPTIONS.map((m) => (
                  <button
                    key={m}
                    className={`${styles.modeBtn} ${
                      filters.mutation_mode === m ? styles[`mode_${m}`] : ""
                    }`}
                    title={MODE_HELP.mutation[m]}
                    onClick={() => set("mutation_mode", m)}
                  >
                    {m.charAt(0).toUpperCase() + m.slice(1)}
                  </button>
                ))}
              </div>
              {filters.mutation_mode === "include" && (
                <>
                  <label
                    className={styles.inlineCheck}
                    title="Show only cell lines with a driver mutation in the gene, as flagged by DepMap."
                  >
                    <input
                      type="checkbox"
                      checked={filters.driver_only || false}
                      onChange={(e) => set("driver_only", e.target.checked)}
                    />
                    Driver only
                  </label>
                  <span className={styles.hint}>
                    Driver only: show only cell lines whose mutation in the gene is flagged as a
                    driver by DepMap.
                  </span>
                </>
              )}
            </div>

            {/* Fusion mode */}
            <div className={styles.field}>
              <label className={styles.label}>Fusion</label>
              <div className={styles.modeToggle}>
                {MODE_OPTIONS.map((m) => (
                  <button
                    key={m}
                    className={`${styles.modeBtn} ${
                      filters.fusion_mode === m ? styles[`mode_${m}`] : ""
                    }`}
                    title={MODE_HELP.fusion[m]}
                    onClick={() => set("fusion_mode", m)}
                  >
                    {m.charAt(0).toUpperCase() + m.slice(1)}
                  </button>
                ))}
              </div>
            </div>
            </>
            )}
        </div>
      </div>
    </div>
  );
}
