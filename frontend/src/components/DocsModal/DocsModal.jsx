import { useState } from "react";
import styles from "./DocsModal.module.css";
import { VERSION_LABEL } from "../../version";

const TABS = [
  { key: "docs", label: "Documentation" },
  { key: "sources", label: "Data Sources" },
  { key: "methods", label: "Methods" },
  { key: "about", label: "About" },
];

export default function DocsModal({ initialTab = "docs", onClose }) {
  const [tab, setTab] = useState(initialTab);

  return (
    <div className={styles.overlay} onClick={onClose}>
      <div className={styles.modal} onClick={(e) => e.stopPropagation()}>
        {/* Header */}
        <div className={styles.header}>
          <h2 className={styles.title}>CellLineFinder Documentation</h2>
          <button className={styles.closeBtn} onClick={onClose}>×</button>
        </div>

        {/* Tabs */}
        <div className={styles.tabs}>
          {TABS.map((t) => (
            <button
              key={t.key}
              className={`${styles.tab} ${tab === t.key ? styles.tabActive : ""}`}
              onClick={() => setTab(t.key)}
            >
              {t.label}
            </button>
          ))}
        </div>

        {/* Content */}
        <div className={styles.body}>
          {tab === "docs" && <DocsContent />}
          {tab === "sources" && <SourcesContent />}
          {tab === "methods" && <MethodsContent />}
          {tab === "about" && <AboutContent />}
        </div>
      </div>
    </div>
  );
}

/* ── Tab content components ─────────────────────────────── */

function DocsContent() {
  return (
    <div className={styles.content}>
      <h3>Getting Started</h3>
      <p>
        CellLineFinder helps researchers choose cancer cell lines for an experiment.
        You enter one or more genes and say whether you want each one HIGH or LOW;
        the site ranks the cell lines by RNA expression and protein abundance, and
        shows the evidence behind every rank (per-source TPM, percentile, protein,
        GEO studies, mutations and fusions).
      </p>

      <h4>How to Search</h4>
      <ol>
        <li>
          <strong>Add target genes</strong>: type a HUGO gene symbol (e.g. EGFR, TAL1),
          choose HIGH (rank cell lines with high expression first) or LOW (low expression
          first) and click Add. Add more genes to search a panel.
        </li>
        <li>
          <strong>Set the filters</strong> (all optional, see the table below).
        </li>
        <li>
          <strong>Find Cell Lines</strong>: runs the ranking. Results are sorted by score,
          best match first. If you change a filter afterwards, click <em>Refresh</em> to
          update the results.
        </li>
        <li>
          <strong>Explore details</strong>: click a row to open the detail panel with the
          evidence for each gene (see below).
        </li>
        <li>
          <strong>Compare</strong>: tick 2 or more cell lines and click{" "}
          <em>Compare Selected</em> to see them side by side.
        </li>
        <li>
          <strong>Export CSV</strong>: downloads the results shown, with the TPM per source,
          percentile and level of every gene, so you can keep or share the list.
        </li>
      </ol>

      <h4>Filters and Options</h4>
      <table className={styles.infoTable}>
        <thead>
          <tr><th>Option</th><th>What it does</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>Low expression means</strong></td>
            <td>Shown when a gene is set to LOW. <em>TPM below 1</em> (default) puts the cell
              lines where the gene is off first; <em>TPM greater than 1</em> puts the lines with
              a low but measurable 1–3 TPM first. See Methods, Step 1b.</td>
          </tr>
          <tr>
            <td><strong>Disease / Lineage / Subtype</strong></td>
            <td>With <em>Filter</em> only matching cell lines are shown. With <em>Boost</em> all
              cell lines are kept, and matching ones move up (a Match column is shown).</td>
          </tr>
          <tr>
            <td><strong>RNA Sources</strong></td>
            <td>DepMap and HPA, both on by default. Untick one to rank on the other only.</td>
          </tr>
          <tr>
            <td><strong>RNA : Protein weight</strong></td>
            <td>How much RNA and protein count in the score (default 70% : 30%, RNA from 50% to 100%).</td>
          </tr>
          <tr>
            <td><strong>Show top N results</strong></td>
            <td>Number of cell lines listed (5 to 50).</td>
          </tr>
          <tr>
            <td><strong>Require protein evidence</strong></td>
            <td>Only cell lines with protein data for every searched gene.</td>
          </tr>
          <tr>
            <td><strong>Mutation / Fusion</strong></td>
            <td>One-gene searches only (hidden when you search 2 or more genes).{" "}
              <em>Include</em> keeps only cell lines with a mutation (fusion) in the gene,{" "}
              <em>Exclude</em> removes them, <em>Ignore</em> does nothing. <em>Driver only</em>{" "}
              (with Include) keeps only driver mutations.</td>
          </tr>
        </tbody>
      </table>
      <p>
        Cell lines below 1 TPM in every searched HIGH gene are always left out: a cell line
        that does not express the gene you want HIGH is not a candidate (see Methods, Step 1b).
      </p>

      <h4>Reading the Results</h4>
      <table className={styles.infoTable}>
        <thead>
          <tr><th>Column</th><th>Meaning</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>Score</strong></td>
            <td>0 to 1, higher is better. It is <em>relative</em>: it compares the cell lines
              with each other for this search, so the best line of a one-gene search is close
              to 1. It is not a measure of how high the expression is (use the percentile and
              TPM for that).</td>
          </tr>
          <tr>
            <td><strong>Expression</strong></td>
            <td>TPM for each gene (mean of DepMap and HPA; hover for each source), a{" "}
              <em>&lt; 1 TPM</em> flag when the gene is off, and the percentile among all cell
              lines with RNA data: ▲ over 75th (high), ▼ below 25th (low) or 25th–75th.</td>
          </tr>
          <tr>
            <td><strong>Scenario</strong></td>
            <td>Which data the score uses for each gene: RNA+Protein, RNA only or Protein only.</td>
          </tr>
          <tr>
            <td><strong>Stability</strong></td>
            <td>The ranking is also run at 5 RNA : Protein weight settings (100:0, 90:10,
              70:30, 50:50, 30:70). ✓ means the rank is stable; ⚠ ±N means it moves by N places
              (10 or more) at some setting. The <em>Sensitivity</em> button in the header shows
              the full analysis.</td>
          </tr>
          <tr>
            <td><strong>Match</strong></td>
            <td>Boost mode only: how well the cell line matches the chosen disease, lineage
              or subtype.</td>
          </tr>
          <tr>
            <td><strong>Mutation / Fusion</strong></td>
            <td>Include mode only: the mutations (fusions) of the searched genes in this cell line.</td>
          </tr>
          <tr>
            <td><strong>⚠</strong></td>
            <td>Something to check: the sources disagree (one says off, the other expressed),
              or the robust z-score had to use the standard deviation (MAD = 0).</td>
          </tr>
        </tbody>
      </table>

      <h4>The Detail Panel</h4>
      <ul>
        <li>A link to the cell line's <strong>Cellosaurus</strong> page.</li>
        <li>
          One card per gene: the percentile badge (<em>OVER 75TH ↑</em>,{" "}
          <em>BELOW 25TH ↓</em> or <em>25TH–75TH</em>) with a ✓ or ✗ for whether it matches the
          direction you searched, the TPM and z-score from each source, and their agreement.
        </li>
        <li><strong>Protein detection</strong> for each gene (Gygi proteomics), with its rank among the cell lines with protein data.</li>
        <li><strong>GEO support</strong>: how many independent GEO studies agree, with a link to each study.</li>
        <li><strong>Similar alternatives</strong>: cell lines with the most similar molecular profile, as backups.</li>
      </ul>

      <h4>Multi-Gene Search</h4>
      <p>
        Every cell line gets a 0 to 1 score for each gene (for a LOW gene the score is
        flipped, so higher is always better) and the gene scores are combined with a
        weighted geometric mean, so one gene that fails pulls the overall score down. A cell
        line is only ranked when it has data (RNA or protein) for every searched gene. The
        Expression column shows each gene separately, so you can see which genes a cell line
        is strong or weak in.
      </p>
      <p>
        Because of the geometric mean, multi-gene scores are usually lower than one-gene
        scores. For example, for TAL1 + TAL2 the top cell line (F36P) scores 0.57 and K562,
        over the 75th percentile for both genes, scores 0.31 at rank 3. Judge the expression by the percentile and TPM, and
        use the score to compare cell lines within the same search.
      </p>
    </div>
  );
}

function SourcesContent() {
  return (
    <div className={styles.content}>
      <h3>Data Sources</h3>
      <p>
        CellLineFinder combines data from several public databases in one DuckDB database.
        Every cell line is mapped to its DepMap ID (ACH-…) and, where it has one, its
        Cellosaurus ID (CVCL_…). The numbers below are the cell lines in this database.
      </p>

      <h4>RNA Expression</h4>
      <table className={styles.infoTable}>
        <thead>
          <tr><th>Source</th><th>Description</th><th>Cell lines</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>DepMap</strong></td>
            <td>Cancer Cell Line Encyclopedia (CCLE) RNA-seq, TPM, from the Broad Institute DepMap portal. Used in the score.</td>
            <td>1,479</td>
          </tr>
          <tr>
            <td><strong>HPA</strong></td>
            <td>Human Protein Atlas cell line RNA-seq, TPM. Used in the score.</td>
            <td>1,105</td>
          </tr>
          <tr>
            <td><strong>GEO</strong></td>
            <td>18 Gene Expression Omnibus studies (3,267 samples), reprocessed to TPM. Not used
              in the score (the studies differ too much); shown as GEO support in the detail panel.</td>
            <td>589</td>
          </tr>
        </tbody>
      </table>
      <p>
        1,040 cell lines are in both DepMap and HPA, and 1,545 have RNA data from at least one
        of them. DepMap and HPA come from overlapping sequencing data, so they are averaged into
        one RNA value rather than counted as two independent pieces of evidence (see Methods).
      </p>

      <h4>Protein Abundance</h4>
      <table className={styles.infoTable}>
        <thead>
          <tr><th>Source</th><th>Description</th><th>Cell lines</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>Gygi Proteomics</strong></td>
            <td>Mass spectrometry protein intensities from the Gygi lab (CCLE proteomics, via
              DepMap), about 12,000 proteins.</td>
            <td>375</td>
          </tr>
        </tbody>
      </table>
      <p>
        Most cell lines have no protein data. They are scored on RNA alone and shown as
        "RNA only"; missing protein is not counted as zero.
      </p>

      <h4>Mutations and Fusions</h4>
      <table className={styles.infoTable}>
        <thead>
          <tr><th>Source</th><th>Description</th><th>Cell lines</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>Mutations</strong></td>
            <td>Somatic mutations from DepMap (SNVs, insertions, deletions), with driver,
              hotspot, damaging and loss-of-function annotations and allele frequency.</td>
            <td>365</td>
          </tr>
          <tr>
            <td><strong>Fusions</strong></td>
            <td>Gene fusions from DepMap, with confidence level, reading frame and fusion
              fragments per million (FFPM).</td>
            <td>367</td>
          </tr>
        </tbody>
      </table>
      <p>
        <strong>Note:</strong> mutation and fusion data cover only these cell lines (the same
        cell lines as the proteomics). A cell line without mutation (fusion) data counts as not
        mutated (not fused): <em>Exclude</em> keeps it and <em>Include</em> leaves it out.
      </p>

      <h4>Other Data</h4>
      <table className={styles.infoTable}>
        <thead>
          <tr><th>Data</th><th>Used for</th><th>Cell lines</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>Cell line annotations</strong></td>
            <td>Name, disease, lineage, subtype (DepMap Model table) and Cellosaurus ID: the
              filters, the Boost mode and the Cellosaurus links</td>
            <td>2,220 (1,912 with a Cellosaurus ID)</td>
          </tr>
          <tr>
            <td><strong>Metabolomics</strong></td>
            <td>225 metabolites (CCLE): shown in Similar alternatives</td>
            <td>928</td>
          </tr>
          <tr>
            <td><strong>miRNA</strong></td>
            <td>miRNA expression (CCLE): shown in Similar alternatives</td>
            <td>952</td>
          </tr>
          <tr>
            <td><strong>Genomic signatures</strong></td>
            <td>MSI score and chromosomal instability (DepMap): API filters only</td>
            <td>1,955</td>
          </tr>
          <tr>
            <td><strong>Parent–derivative pairs</strong></td>
            <td>The "Derivative" badge in Similar alternatives</td>
            <td>86 pairs</td>
          </tr>
        </tbody>
      </table>

      <h4>Links</h4>
      <ul>
        <li>DepMap portal: <a href="https://depmap.org/portal/" target="_blank" rel="noopener noreferrer">depmap.org/portal</a></li>
        <li>Human Protein Atlas, cell lines: <a href="https://www.proteinatlas.org/humanproteome/cell+line" target="_blank" rel="noopener noreferrer">proteinatlas.org</a></li>
        <li>NCBI GEO: <a href="https://www.ncbi.nlm.nih.gov/geo/" target="_blank" rel="noopener noreferrer">ncbi.nlm.nih.gov/geo</a></li>
        <li>Cellosaurus: <a href="https://www.cellosaurus.org/" target="_blank" rel="noopener noreferrer">cellosaurus.org</a></li>
      </ul>
    </div>
  );
}

function MethodsContent() {
  return (
    <div className={styles.content}>
      <h3>Ranking Methodology</h3>

      <h4>Step 1: Per-Gene Expression Scoring</h4>
      <p>
        DepMap and HPA derive from the same underlying data, so they are not
        treated as independent evidence. Each source is standardised separately
        (a gene-wise robust z-score of TPM across cell lines, using the
        median and MAD) and the matched robust z-scores are averaged into one RNA
        consensus per cell line. The difference between the two sources is kept
        as a discordance QC value (shown in the detail panel); it does not change
        the score.
      </p>
      <p>
        <strong>Robust z-score.</strong> For one gene in one source, the robust z of a cell
        line is:
      </p>
      <code className={styles.formula}>
        robust z = (x − median) / (1.4826 × MAD)
        <br />
        MAD = median( | x<sub>i</sub> − median | )
      </code>
      <p>
        x is the cell line's TPM, and the median and MAD (median absolute deviation) are
        taken over the cell lines that express the gene (1 TPM or more) in that source.
        The median and MAD are not pulled by a few extreme cell lines, as the mean and
        standard deviation are. The factor 1.4826 puts the MAD on the same scale as a
        standard deviation (for normally distributed data), so z is roughly "how many
        standard deviations above the typical expressed level". The two sources are then
        averaged, and the score is the compressed and scaled consensus:
      </p>
      <code className={styles.formula}>
        RNA z = mean( z<sub>DepMap</sub>, z<sub>HPA</sub> )
        <br />
        RNA score = ( asinh(RNA z) − min ) / ( max − min )
      </code>
      <p>
        min and max are the lowest and highest asinh(RNA z) over the cell lines with data
        for the gene. Example: median 10 TPM and MAD 4 TPM give a scale of 1.4826 × 4 = 5.93.
        A cell line at 40 TPM has z = (40 − 10) / 5.93 = 5.1 and asinh(z) = 2.3; a cell
        line at 400 TPM has z = 65.8 and asinh(z) = 4.9. Ten times the TPM gives about twice
        the value, so the very high line still ranks first but does not squash the others.
      </p>
      <p>
        The expression score comes from the <strong>size</strong> of the consensus robust z,
        not from its rank: z is compressed with asinh (so one extreme cell line does not
        squash all the others) and scaled to 0–1. A cell line far above the rest
        therefore scores clearly higher than one just above the median, and two cell
        lines with almost the same expression get almost the same score. The rank
        shown in the table is simply the sorted score. A cell line present in only one
        source is scored on that source alone, so missing one source is not penalised.
      </p>
      <p>
        The median and MAD of a gene are estimated after removing the cell lines below 1 TPM
        (the same "gene is off" cutoff as the expression categories), so tiny values such as
        0.01 in DepMap and the 0.1 steps in HPA do not set the scale: both sources give
        similar z-scores for the same cell line. The z-score itself still uses the real
        value of every cell line, so the order of cell lines is unchanged and the off lines
        get a z below the expressed ones. If MAD is 0 for a gene in a source (most cell
        lines at or above 1 TPM share the same value), the standard deviation is used
        instead and the cell line is flagged
        with ⚠ in the results table and the detail panel.
      </p>

      <h4>Step 1b: Expression Categories and Low Expression</h4>
      <p>
        Every cell line also gets an expression category from its raw TPM:{" "}
        <strong>Below detection</strong> (&lt; 0.1 TPM in every source),{" "}
        <strong>Negligible</strong> (&lt; 1 TPM in every source),{" "}
        <strong>Low measurable</strong> (1–3 TPM) or <strong>Moderate</strong> (&gt; 3 TPM).
        A cell line is only called off when DepMap and HPA both agree; if one source says
        off and the other says expressed, it is marked with ⚠.
      </p>
      <p>
        The Expression column shows the TPM (mean of DepMap and HPA; hover for each
        source). A <strong>&lt; 1 TPM</strong> flag is shown only when the gene is off,
        i.e. below 1 TPM in both sources; at 1 TPM or more only the number is shown.
        The full category is still used for ranking and is included in the CSV export.
      </p>
      <p>
        <strong>HIGH genes and cell lines below 1 TPM.</strong> A cell line that does not
        express a gene you want HIGH is not a candidate, so cell lines below 1 TPM in
        DepMap and HPA in <strong>all</strong> the searched HIGH genes are always left out (a hard
        filter; with one HIGH gene, that gene). A line below 1 TPM in only one of several
        HIGH genes stays, and its score is lowered by the geometric mean. This is
        the rule, so no note is shown for it. Lines without RNA data for the gene are kept. If <strong>no</strong> cell
        line expresses a HIGH gene (for example the olfactory receptor OR2Z1, below 1 TPM in
        every line but one), a note says it is not expressed; when no line at all reaches
        1 TPM, the gene is left out of the score (or, on its own, there is nothing to rank),
        unless the RNA weight is 0% (API only), when its protein alone ranks the cell lines.
        LOW genes are not affected: for them, the lines below 1 TPM are the ones you want.
      </p>
      <p>
        <strong>HIGH and LOW by percentile.</strong> For each gene, a cell line's percentile
        among all cell lines with RNA data for that gene is shown in the results table and in the
        detail panel. The badge in the detail panel says <em>over 75th</em> (high, over the 75th
        percentile), <em>below 25th</em> (low, below the 25th percentile) or <em>25th–75th</em>
        (in between), and a tick or cross says whether this matches the direction you searched.
        This is shown as evidence and does not change the score, so a cell line can have a low
        score and still be high by percentile (for example K562 for TAL1 and TAL2).
      </p>
      <p>
        For a LOW gene the category is applied first, then the score: the lowest number is
        not automatically the best low-expression candidate, because values below 1 TPM are
        mostly noise. With <strong>TPM below 1</strong> (default) the off cell lines come
        first and tie on RNA, so protein (where measured) orders them. With{" "}
        <strong>TPM greater than 1</strong> the 1–3 TPM cell lines come first (those where
        DepMap and HPA agree before those where one source says off) and off cell lines go
        last. The 1 TPM cutoff was checked against known negative cell lines and
        DepMap–HPA agreement (see the threshold benchmark in the repository).
      </p>
      <p>
        The same order applies in multi-gene searches: with <strong>TPM below 1</strong>,
        every cell line where all LOW genes are off comes before any line that expresses
        one of them, and the geometric mean (Step 4) only orders lines within each group.
        For example, in ERBB2 HIGH + ESR1 LOW, HCC1954 (very high ERBB2 but ESR1 3 TPM)
        comes after every ESR1-off line.
      </p>

      <h4>Step 2: Protein Scoring</h4>
      <p>
        Protein is scored the same way as RNA: the robust z-score above, with x = the
        protein intensity and the median and MAD over all cell lines with protein data for
        the gene, then asinh and scaled to 0–1, so a cell line with much higher protein than
        the rest scores clearly higher. If MAD is 0 the standard deviation is used and the
        cell line is flagged with ⚠.
      </p>

      <h4>Step 3: RNA + Protein Combination</h4>
      <p>
        RNA and protein scores are min-max normalised to [0, 1], then combined
        with user-configurable weights (default: 70% RNA, 30% Protein):
      </p>
      <code className={styles.formula}>
        combined_score = (w_rna × RNA_norm + w_protein × Protein_norm) / (w_rna + w_protein)
      </code>
      <p>
        Cell lines with only RNA or only protein data are scored on whichever
        layer is available, so missing data is not counted as zero. A layer with
        weight 0 is not used: with RNA at 100%, protein is ignored (and with protein at
        100%, through the API, cell lines without protein data are left out). The detail
        panel shows the coverage: how much of the weight a cell line has data for
        (1.00 = RNA and protein).
      </p>

      <h4>Step 4: Multi-Gene Combination</h4>
      <p>
        For multi-gene searches, the combined score of each gene (Step 3, between 0 and 1,
        flipped for LOW genes) is called D. The genes are combined with a
        <strong> weighted geometric mean</strong>:
      </p>
      <code className={styles.formula}>
        score = exp( Σ w_g × log(D_g + ε) / Σ w_g )
      </code>
      <p>
        w_g is the weight of each gene (equal by default) and ε is a tiny number (0.000001)
        that only avoids log(0). A single poor gene lowers the score a lot. Example with
        three genes: a cell line with 1.00, 0.98 and 0.05 has an arithmetic mean of 0.677 but
        a geometric mean of 0.366, while a balanced cell line with 0.82, 0.80 and 0.78 scores
        0.800 either way, so the balanced one moves above.
      </p>
      <p>
        With several genes, a cell line is only ranked when it has data (RNA or protein)
        for <strong>every</strong> searched gene: a cell line with data for one gene only
        (for example just one protein value) would be scored on that gene alone, so it is
        left out. A gene that has no data for any cell line is skipped for all of them and
        marked with ⚠.
      </p>

      <h4>Step 5: Hard Filters</h4>
      <p>
        Mutation and fusion filters (include/exclude/ignore) are for one-gene searches: in
        the website they are hidden when you search 2 or more genes. Include keeps only the
        cell lines with a mutation (fusion) in the gene, exclude removes them, and{" "}
        <em>Driver only</em> (with Include) keeps cell lines with a driver mutation. (The API
        still accepts them for a gene panel: a cell line then counts as mutated or fused when
        any searched gene is.) Mutation and fusion data cover
        about 365 cell lines; a cell line without this data counts as not mutated (not fused).
      </p>
      <p>
        The other hard filters are: below 1 TPM in all HIGH genes (Step 1b), disease /
        lineage / subtype in Filter mode, and <em>Require protein evidence</em> (protein
        data for every searched gene).
      </p>

      <h4>Step 6: Tissue-Match Soft Boost (Q6)</h4>
      <p>
        In Boost mode, with a target disease, lineage or subtype, a Q6 score (0–1) says
        how well each cell line matches the target tissue. The score is multiplied by
        (0.7 + 0.3 × q6_score): a full match keeps its score and a cell line with no match
        loses up to 30%, so the tissue moves matching lines up without overriding the
        expression ranking.
      </p>

      <h4>Step 7: GEO Support</h4>
      <p>
        GEO is not used in the score or the rank. It is only shown in the detail panel
        as extra evidence. GEO samples come from different studies, so each study is
        checked on its own: the cell line is compared with the other cell lines in the
        same study (robust z-score). When you search for HIGH, a study supports the cell
        line if its z is +1 or more, and contradicts it if z is -1 or less. For LOW it
        is the other way round.
      </p>
      <ul>
        <li><strong>Supportive</strong>: more studies support than contradict, and at least half support (e.g. 3/4)</li>
        <li><strong>Contradictory</strong>: more studies contradict than support, and at least half contradict</li>
        <li><strong>Mixed</strong>: anything else</li>
        <li><strong>Unavailable</strong>: no usable GEO study for this cell line</li>
      </ul>
      <p>
        x/y means x studies support out of y studies that include the cell line. The
        z-score of each study is listed in the detail panel; click a study ID (e.g.
        GSE57083) to open it in NCBI GEO. The detail panel and the results table also
        link each cell line to its Cellosaurus page.
      </p>

      <h4>Weight Sensitivity (Stability)</h4>
      <p>
        After each search the ranking is run again at five RNA : Protein weight settings
        (100:0, 90:10, 70:30, 50:50 and 30:70). The Stability column shows ⚠ ±N when a
        cell line moves by 10 or more places at some setting (N = the largest move) and ✓
        otherwise. The Sensitivity
        button shows the top-10 overlap with the default ranking and the rank correlation
        for each setting. It does not change the score.
      </p>

      <h4>Similarity Scoring (Similar Alternatives)</h4>
      <p>
        The detail panel offers a "Similar Alternatives" section that finds cell lines
        with the most similar molecular profile to the selected one. This helps researchers
        identify backup options or related models.
      </p>
      <p>
        The similarity pipeline works across multiple omics layers:
      </p>
      <ul>
        <li>
          <strong>Expression similarity</strong> — Built from the top 1,000 most variable
          genes (by variance across cell lines) in DepMap RNA-seq. Each cell line becomes a
          1,000-dimensional vector of z-scored log₂(TPM+1) values. Cosine similarity measures
          how closely two cell lines' expression profiles match.
        </li>
        <li>
          <strong>Protein similarity</strong> — Z-scored protein intensity vectors from Gygi
          proteomics, compared via cosine similarity. Combined with expression at a 70:30 weighting.
        </li>
        <li>
          <strong>Metabolomics &amp; miRNA</strong> — Reported as separate similarity figures
          alongside each result but not blended into the headline score, because testing showed
          they separate lineages far more weakly than expression.
        </li>
      </ul>
      <p>
        Cell lines sharing a lineage of derivation (parent–derivative relationships) are
        flagged with a "Derivative" badge so researchers can distinguish genuinely independent
        alternatives from related models.
      </p>

    </div>
  );
}

function AboutContent() {
  return (
    <div className={styles.content}>
      <h3>About CellLineFinder</h3>
      <p>
        CellLineFinder {VERSION_LABEL} is a multi-omics cell line recommendation platform
        developed as a collaborative project between the University of Bristol
        and AstraZeneca. The platform helps cancer researchers identify the most
        appropriate cell lines for their experimental needs by integrating and
        ranking data across multiple omics layers.
      </p>
      <p>
        Version 3 was revised with feedback from AstraZeneca: the score now uses the size
        of the expression (robust z) instead of ranks, LOW genes are classified by TPM before
        ranking, multi-gene searches use a geometric mean and need data for every gene,
        cell lines below 1 TPM in the HIGH genes are left out, and the evidence (percentile,
        protein per gene, GEO studies, Cellosaurus links) is shown for every cell line.
      </p>

      <h4>Team — Group 34</h4>
      <table className={styles.infoTable}>
        <thead>
          <tr><th>Member</th><th>Contributions</th></tr>
        </thead>
        <tbody>
          <tr>
            <td><strong>Prab Wongsekleo</strong></td>
            <td>Full-stack development, deployment (EC2/Nginx/CI)</td>
          </tr>
          <tr>
            <td><strong>Nattawas Prakinkij</strong></td>
            <td>Biology questions drafting, data harmonisation</td>
          </tr>
          <tr>
            <td><strong>Victor Oluwabiyi</strong></td>
            <td>Data cleaning, similarity scoring, supervisor communication</td>
          </tr>
          <tr>
            <td><strong>Mew Yongvibulsiri</strong></td>
            <td>Base ranking algorithm, project leadership, project management</td>
          </tr>
        </tbody>
      </table>

      <h4>Supervisor</h4>
      <p>Daniel D'Andrea</p>

      <h4>Technology Stack</h4>
      <ul>
        <li><strong>Backend:</strong> Python, FastAPI, DuckDB, Parquet, pandas</li>
        <li><strong>Frontend:</strong> React, Vite</li>
        <li><strong>Deployment:</strong> AWS EC2, Nginx, systemd, Certbot (HTTPS), GitHub Actions CI/CD</li>
      </ul>

      <h4>Academic Context</h4>
      <p>
        MSc dissertation project (SEMTM0044, Team 34), University of Bristol, 2025–2026.
        Developed in collaboration with AstraZeneca to address the challenge
        of selecting appropriate cancer cell lines from thousands of candidates
        across multiple data modalities.
      </p>

      <h4>Data and Licences</h4>
      <p>
        The data come from DepMap, the Human Protein Atlas, NCBI GEO and Cellosaurus (see
        Data Sources); please cite the original sources when you use them. CellLineFinder is a
        research tool: check the evidence before choosing a cell line for an experiment.
      </p>
    </div>
  );
}
