/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.security.MessageDigest;
import java.util.*;
import java.util.regex.Pattern;
import java.util.stream.Stream;
import org.apache.commons.csv.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Offline search of the paper, observation, implementation and supplementary version indexes. */
final class OmicsCatalogCli {
    private static final String ADC = "For P130 within ADC use study-stats adc-duplicates --source con or --source psam. "
            + "Never pass script-01b.txt to PLINK. See docs/literature/adc-duplicates.md. ";

    private OmicsCatalogCli() {}
    private static final List<String> SNAPSHOTS = List.of("20261226-r2","20261226","20261225-r16","20261225-r15","20261225-r14","20261225-r13","20261225-r12","20261225-r11","20261225-r10","20261225-r9","20261225-r8","20261225-r7","20261225-r6","20261225-r5","20261225-r4","20261225-r3","20261225-r2","20261225","20261224-r2","20261224","20261223","20261221","20261220","20261215");
    private static final String DEFAULT_SNAPSHOT = SNAPSHOTS.get(0);
    private static final String HELP = """
            omics-catalog search --out NEW [--paper ID] [--tool NAME] [--id TOOL_ID]
                [--family TOOL_ID] [--method NAME] [--search TEXT] [--status STATUS] [--edition VERSION | --release VERSION]
                [--snapshot ID | --catalog DIRECTORY]
              With no filters, export the whole bundled index. Combine filters to narrow results.
              --paper accepts a paper ID, DOI, PMID or PMCID. --tool matches a display name.
              --id selects an exact tool ID, including when display names are ambiguous.
              --family accepts a shared implementation ID or an alias. It includes the primary
                label and its related labels. See families.tsv for commands and scope limits.
                Combine with --id for an exact label. See docs/literature/catalog-families.md.
              --method selects an exact reviewed method or alias such as OncodriveFML or susie.
                Bundled snapshots %s share the reviewed method index.
                See methods.tsv for paper evidence, supported commands and limits. The review is partial.
                All other filters (including version) apply to the parent observation.
              --search finds a phrase in a title, author, tool name, ID, use description or
                reviewed method name or alias. A matching observation is counted once.
              --status matches a project status such as missing or native-subset-validated.
              --edition matches the whole primary or supplementary software version field.
              --release matches one complete release in either field, ignoring case.
                Supply a digit-led token with optional literal v or v. prefix. Use ASCII
                letters and digits, with . _ + or - between parts. Keep the prefix if present.
                Items may be separated by commas, semicolons or the word and. Notes in
                parentheses are ignored. For other wording use --edition with the full field.
              --snapshot selects a bundled catalog by date and optional revision. Choose from %s.
                The default is %s.
              --catalog reads the four published TSV files from a local directory instead.
              Check skipped.tsv first for affected papers, reasons and actions.
              See tools.tsv for next steps and observations.tsv for separate version evidence.
              No software installation, runtime detection or study analysis is performed.
              SKIP3 missing catalog file. FAIL2 invalid catalog or option. See WARNINGS.md.
            """.formatted(String.join(", ",OmicsCatalogMethods.SNAPSHOTS),String.join(", ",SNAPSHOTS),DEFAULT_SNAPSHOT);
    private static final String PAPER = "paper_id first_publication_date journal title authors doi pmid pmcid article_url";
    private static final String TOOL = "tool_id tool project_status papers observations source_publication public_source_url";
    private static final String USE = "paper_id tool_id tool version use_summary evidence_kind evidence_section source_url";
    private static final String VERSION = "paper_id tool_id tool observation_row version evidence_type source_url";
    private static final Set<String> OPTIONS = Set.of("paper","tool","id","family","method","search","status","edition","release",
            "snapshot","catalog","out");
    private static final Pattern RELEASE = Pattern.compile("(?:[vV]\\.?)?[0-9][A-Za-z0-9]*+(?:[._+-][A-Za-z0-9]++)*+");
    private static final Pattern SEPARATOR = Pattern.compile("[,;]|(?<=\\s)and(?=\\s)", Pattern.CASE_INSENSITIVE);

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            require(args[0].equals("search"),"Choose search");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length),OPTIONS);
            opts.keySet().forEach(k -> FollowupSupport.required(opts,k));
            if (opts.containsKey("release")) {
                require(!opts.containsKey("edition"),"Choose either --release or --edition");
                require(RELEASE.matcher(opts.get("release")).matches(),
                        "Use --release with one digit-led release such as 3.58.1, or --edition for the whole field");
            }
            if (opts.containsKey("snapshot")) {
                require(!opts.containsKey("catalog"),"Choose either --snapshot or --catalog");
                require(SNAPSHOTS.contains(opts.get("snapshot")),
                        "Choose --snapshot from " + String.join(", ",SNAPSHOTS));
            }
            if (opts.containsKey("method"))
                require(OmicsCatalogMethods.available(opts.get("catalog"), opts.getOrDefault("snapshot",DEFAULT_SNAPSHOT)),
                        "--method requires a bundled method index. Omit --catalog and select --snapshot "
                                + String.join(" or ",OmicsCatalogMethods.SNAPSHOTS));
            return VariantScoreAnalysis.execute("omics-catalog","search",opts,out,err,
                    (dir,m,w) -> search(opts,dir,m,w,out));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See omics-catalog --help.");
            return 2;
        }
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    static List<CSVRecord> read(Path source, String snapshot, String file, String fields, Map<String,Object> m)
            throws Exception {
        byte[] bytes;
        if (source == null) {
            try (var in = OmicsCatalogCli.class.getResourceAsStream("/org/jlinalg/catalog-" + snapshot + "/" + file)) {
                if (in == null) throw new VariantScoreAnalysis.Unavailable(
                        "Missing packaged " + file + " for snapshot " + snapshot + ". Use --catalog with the complete public index");
                bytes = in.readAllBytes();
            }
        } else bytes = Files.readAllBytes(source.resolve(file));
        m.put(file.replace('.','_') + "_sha256",HexFormat.of().formatHex(
                MessageDigest.getInstance("SHA-256").digest(bytes)));
        var format = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).setIgnoreEmptyLines(false)
                .setHeader().setSkipHeaderRecord(true).get();
        var decoder = StandardCharsets.UTF_8.newDecoder();
        try (var csv = format.parse(new InputStreamReader(new ByteArrayInputStream(bytes),decoder))) {
            require(csv.getHeaderNames().equals(List.of(fields.split(" "))),"Unexpected header in " + file);
            var rows = csv.getRecords();
            require(!rows.isEmpty(),"Empty table in " + file);
            for (var r : rows) {
                require(r.isConsistent(),"Wrong field count in " + file + " row " + r.getRecordNumber());
                for (String k : List.of("paper_id","tool_id","tool"))
                    if (r.isMapped(k)) require(!r.get(k).isBlank(),"Blank " + k + " in " + file);
            }
            return rows;
        }
    }

    private static Map<String,CSVRecord> index(List<CSVRecord> rows, String key) {
        var map = new LinkedHashMap<String,CSVRecord>();
        var seen = new HashSet<String>();
        for (var r : rows) {
            String id = r.get(key);
            require(seen.add(id.toLowerCase(Locale.ROOT)),"Duplicate " + key + " in catalog");
            map.put(id,r);
        }
        return map;
    }

    private static final class Counts {
        final Set<String> papers = new HashSet<>();
        int uses;
        void add(CSVRecord r) {
            papers.add(r.get("paper_id"));
            uses++;
        }
    }

    private static Map<Integer,CSVRecord> validate(Map<String,CSVRecord> papers, Map<String,CSVRecord> tools,
                                                   List<CSVRecord> uses, List<CSVRecord> versions) {
        var counts = new HashMap<String,Counts>();
        var reviews = new HashMap<String,String>();
        for (var u : uses) {
            String id = u.get("tool_id");
            require(papers.containsKey(u.get("paper_id")) && tools.containsKey(id)
                    && tools.get(id).get("tool").equals(u.get("tool")),
                    "Mismatched paper or tool in tool-uses.tsv row " + u.getRecordNumber());
            counts.computeIfAbsent(id,k -> new Counts()).add(u);
        }
        for (var t : tools.values()) {
            var count = counts.get(t.get("tool_id"));
            require(count != null && count.uses == Integer.parseInt(t.get("observations"))
                    && count.papers.size() == Integer.parseInt(t.get("papers")),
                    "Check implementation counts for " + t.get("tool_id"));
        }
        var extra = new HashMap<Integer,CSVRecord>();
        for (var v : versions) {
            int i = Integer.parseInt(v.get("observation_row"));
            require(i > 0 && i <= uses.size() && extra.put(i,v) == null,
                    "Invalid or repeated observation_row in version-evidence.tsv");
            for (String key : List.of("paper_id","tool_id","tool"))
                require(v.get(key).equals(uses.get(i-1).get(key)),
                        "Mismatched version evidence at observation_row " + i);
            require(!v.get("version").isBlank() && !v.get("source_url").isBlank(),
                    "Incomplete version evidence at observation_row " + i);
        }
        return extra;
    }

    private static String skipReason(CSVRecord t) {
        if ("pending publication".equals(t.get("source_publication"))) return "Pending publication";
        return switch (t.get("project_status")) {
            case "missing" -> "No validated implementation";
            case "needs-project-review" -> "Reported use needs review";
            case "excluded-by-user" -> "Excluded by user";
            default -> "";
        };
    }

    private static String apexFrequencies() {
        return "For P212 use apex-qtl frequencies --results signals.tsv --metal primary.tsv --build GRCh38 "
                + "--scope variant --out NEW for shared frequencies. Choose --scope gene for gene-specific markers. "
                + "Check forward alleles and METAL weights. See docs/literature/apex/FREQUENCIES.md.";
    }

    // The evidence in docs/literature/pending-source-review.json applies only to these observations.
    private record SkipReview(String status, String study, String pmcid, String version, String advice) {
        boolean matches(CSVRecord tool, CSVRecord paper, CSVRecord use) {
            return status.equals(tool.get("project_status")) && tool.get("source_publication").isBlank()
                    && study.equals(use.get("paper_id")) && pmcid.equals(paper.get("pmcid"))
                    && version.equals(use.get("version"));
        }
    }

    private static final Map<String,SkipReview> REVIEWED_SKIPS = Map.of(
            "ice-analysis", new SkipReview("missing","P011","PMC13645644","3",
                    "Skip P011 execution. The study cites EditCo ICE CRISPR Analysis v3.0. Check a matching "
                    + "study report and the reported software version before comparing results."),
            "review-longread-umi", new SkipReview("needs-project-review","P054","PMC12823411","0.3.2",
                    "Skip P054 execution. The paper reports study-modified longread_umi v0.3.2. Establish the "
                    + "exact study revision and its provenance. A public base release alone cannot verify the "
                    + "changes."),
            "review-medaka", new SkipReview("needs-project-review","P054","PMC12823411","",
                    "Skip P054 execution. The medaka software version is unspecified in the cited passage. "
                    + "Verify the software build from the authors’ environment record. A model identifier does "
                    + "not identify the software release."),
            "deepstarr", new SkipReview("missing","P138","PMC13553301","",
                    "Skip P138 execution. The paper reports a study-specific adaptation of the DeepSTARR "
                    + "architecture. Require independent evidence for the study’s adapted model before treating "
                    + "a public implementation as equivalent."),
            "review-alphafold-3", new SkipReview("needs-project-review","R042","PMC13391353","3",
                    "Skip R042 execution. The study used AlphaFold 3 via AlphaFold Server. Require authorized "
                    + "study-specific evaluation. A database lookup cannot validate the server results."));

    private static String action(CSVRecord t) {
        if ("pending publication".equals(t.get("source_publication")))
            return "Skip in the public build. The implementation is pending publication.";
        String special = switch (t.get("tool_id")) {
            case "review-gnomad", "review-1000-genomes-project", "review-topmed-reference-panel" ->
                    "For local population frequency lookup use study-stats population-frequency --profile annotate. "
                    + "Use --profile r048 for pre-imputation QC or --profile r037 for the Table.S5 workbook. "
                    + "Check the build, population and release. Skip missing panels. Ancestry projection, LD and imputation "
                    + "require separate workflows. See docs/literature/population-frequency.md.";
            case "rtracklayer" -> "Use rtracklayer --method gtf --gtf annotations.gtf.gz --results results.tsv "
                    + "--out NEW for P032 gene names. For genomic intervals use --method gtf-ranges. "
                    + "See docs/literature/gtf-import.md and docs/rtracklayer.md for the separate BigWig and liftOver workflows.";
            case "deseq2" -> "Use deseq2-tools wald --input fitted.tsv --out NEW for unshrunken Wald coefficients. "
                    + "See docs/literature/deseq2-wald.md. For count models see deseq2-tools fit --help and "
                    + "docs/literature/deseq2-fit.md. Count replacement is opt-in with --min-replicates-for-replace 7. "
                    + "Use deseq2-normalize vst --counts counts.tsv --fit parametric --engine native --out NEW "
                    + "for variance stabilization. See docs/literature/deseq2-trend.md. "
                    + "Use deseq2-normalize rlog --counts counts.tsv --dispersions dispersions.tsv --out NEW "
                    + "for exploratory regularized log expression. See docs/literature/deseq2-rlog.md. "
                    + "Use deseq2-normalize pca --matrix transformed.tsv --metadata samples.tsv --out NEW "
                    + "for sample PCA. See docs/literature/deseq2-pca.md and "
                    + "docs/literature/DESEQ2_TOOLS.md for the original inference workflow.";
            case "limma" -> "Use limma-tools remove-batch --matrix log.tsv --batch batch.tsv --design design.tsv --out NEW "
                    + "for exploratory adjustment. For P182 see limma-tools fit --block subjects.tsv "
                    + "--test treat --lfc NUMBER and docs/literature/limma-block.md. "
                    + "See docs/literature/limma-batch.md and docs/literature/LIMMA_WORKFLOWS.md.";
            case "edger" -> "Use edger-normalize filter --counts counts.tsv --rule filterByExpr --out NEW. "
                    + "Choose published count or CPM thresholds explicitly. Use sum-tech-reps for mapped replicates. "
                    + "See docs/literature/edger-filter.md and docs/literature/EDGER_MODELS.md.";
            case "saige" -> "For autosomal PLINK panels use saige-tools --engine native --recipe GRM.json "
                    + "--out NEW. The default random screen may miss relatives. Use --pair-screen all for exhaustive "
                    + "thresholding. See docs/literature/saige-sparse-grm.md. Model fits and associations require the "
                    + "original admitted runtime. Skip those steps if unavailable.";
            case "metal" -> "For P107 use metal-native --contrast p107 --estimates pairs.tsv --out NEW. "
                    + "Pair e43+e44 and e33 within each cohort. Verify independent strata and allele alignment. "
                    + "See docs/literature/metal-contrast.md. For standard pooling see docs/literature/metal-native.md. " + apexFrequencies();
            case "apex" -> apexFrequencies();
            case "enrichplot" -> "Use enrichment-tools gseaplot --ranking FILE --memberships FILE --term ID "
                    + "--reported-es VALUE --out NEW. For P032 supply the original full rankings and gene sets. "
                    + "S18 alone cannot reconstruct the plot. See docs/literature/gseaplot.md.";
            case "stringr" -> "Use enrichment-tools str-extract --input FILE --column NAME --pattern '[^-]+' "
                    + "--out NEW for P032 labels. Supports one repeated character class or --fixed LITERAL. "
                    + "See docs/literature/gseaplot.md.";
            case "pathfindr" -> "Use enrichment-tools pathfindr --input FILE --pin FILE --gmt FILE --networks FILE "
                    + "--out NEW. To run the search, replace --networks FILE with --search-jar FILE. "
                    + "For P032 check the 5 and 10 gene minima in script 06. Table S12 covers KEGG only. "
                    + "Do not infer a Reactome or GO-BP replay. See docs/literature/pathfindr.md.";
            case "snftool" -> "For P195 use cell-embed --method snf --views views.tsv --out fused. "
                    + "Use the same samples in every view. Defaults are K = 20, sigma = 0.3 and 16 iterations. "
                    + "Check the distances before UMAP. See docs/literature/snf.md.";
            case "umap" -> "For P195 use cell-embed --engine java --method umap --metric precomputed "
                    + "--matrix fused/distances.tsv --out map. Check sample order and docs/literature/snf.md. "
                    + "See docs/literature/umap-native.md for numeric matrices and weighted graphs. "
                    + "The default Python adapter requires a separate runtime. Skip it if unavailable.";
            case "scanpy" -> "For R021 use scanpy-tools score-genes --matrix EXPR --cells CELLS.tsv "
                    + "--sets SETS.tsv --cell-cycle true --out NEW. Supply S and G2M gene sets and use continuous scores. "
                    + "The paper does not specify the scoring helper. See docs/literature/scanpy-score.md. "
                    + "For R046 use scanpy-tools wilcoxon --filter-markers cutoffs --min-fold-change 0.25 "
                    + "--max-p 0.05 and specify --p-column adjusted or raw. Confirm the P column before use. "
                    + "See docs/literature/scanpy-marker-filter.md. "
                    + "For P048 use scanpy-tools embedding-density --h5ad CELLS.h5ad --basis umap --out NEW. "
                    + "Confirm coordinates, population and --groupby before interpreting. See docs/literature/scanpy-density.md. "
                    + "For the upstream workflow see scanpy-tools --help. Skip unavailable external steps.";
            case "leiden" -> "Use cell-embed --method leiden --engine java --nodes NODES --graph GRAPH "
                    + "--resolution VALUE --out NEW with each undirected edge once. R043 used lineage-specific values. "
                    + "R045 leaves resolution unspecified. For upstream optimization replace --engine java with "
                    + "--python PYTHON. Memberships can differ. Skip unavailable runtimes. See docs/community-clustering.md.";
            case "louvain" -> "Use cell-embed --method louvain --python PYTHON --nodes NODES --graph GRAPH --out NEW "
                    + "or igraph louvain --edges E.tsv --seed INTEGER --out NEW. Skip unavailable runtimes. "
                    + "P250 does not identify the graph. Do not infer edges from the projection. See docs/community-clustering.md.";
            case "tsne" -> "For R006 use cell-embed --method tsne --metric spearman --perplexity 10 "
                    + "--iterations 1000 with corrected expression. Confirm the 400-gene panel and distance convention. "
                    + "See tsne-spearman.md. For P003 use sklearn tsne on the six supplied features. "
                    + "For P250 use cell-embed --method tsne --matrix FEATURES.tsv --perplexity VALUE --out NEW "
                    + "with one ICD-10 code per obs_id and MILTON feature scores. The caption gives no perplexity.";
            case "svimmer" -> "Use svimmer --input files.txt --chromosomes chr20 --out NEW for v0.1 site merging. "
                    + "Supply one VCF per line from the same assembly. Check type aliases and tied coordinates. "
                    + "Joint genotyping is separate. See docs/literature/catalog-20261220/README.md.";
            case "samtools", "picard" -> "Check the adapter and required runtime. Install only where permitted. "
                    + "Skip external execution when unavailable. For R047 deCODE reports use seven-bridges-qc decode "
                    + "--reports reports.tsv --out NEW. Check sample identifiers and units in cohort-qc.md.";
            case "verifybamid" -> "Check the validated Java subset. For R047 deCODE review use the selfSM "
                    + "FREEMIX fraction with seven-bridges-qc decode. See cohort-qc.md.";
            case "bamqc" -> "Use bamqc counts for 13 lane counters or bamqc assess for the paper's Table S24 rules. "
                    + "For full metrics use bamqc run with private BamQC v1.0.0, reference FASTA and Python with SciPy. "
                    + "Review flagged or incomplete lanes before merging. "
                    + "For deCODE Table S23 use seven-bridges-qc decode --help. See cohort-qc.md.";
            case "read-haps" -> "Use read-haps --input sample.bam --markers sites.txt --vcf sample.vcf.gz --out NEW "
                    + "for paired-read contamination QC (763b74e). Supply a matching BAI and high-confidence SNP panel. "
                    + "Inspect excluded tail pairs and undefined results. "
                    + "For deCODE Table S23 use seven-bridges-qc decode --help. See cohort-qc.md.";
            case "flye" -> "Use flye inspect --info assembly_info.txt --out NEW for existing assembly reports. "
                    + "For long reads see flye assemble-original and docs/literature/flye/ORIGINAL.md.";
            case "pilon" -> "Use pilon changes --changes pilon.changes --out NEW to review edits. "
                    + "For a new polishing round see pilon polish-original and docs/literature/pilon/ORIGINAL.md.";
            case "centrimo" -> "Use centrimo enrich-sites with fixed-score sites or counts. "
                    + "For FASTA and MEME motifs see centrimo analyze-original and docs/literature/centrimo/ORIGINAL.md.";
            case "gtdb-tk" -> "Use gtdbtk summarize --summary FILE --out NEW to review classifications. "
                    + "For classification or tree construction see docs/literature/gtdbtk/ORIGINAL.md.";
            case "winnowmap" -> "Use winnowmap support with a PAF manifest and boundary table. "
                    + "For mapping see winnowmap align-original and docs/literature/winnowmap/ORIGINAL.md.";
            case "sequenza" -> "Run sequenza fit with matching 3.0.0 or 2.1.2 segment data. Extract requires "
                    + "indexed hg19 seqz and R Sequenza 3.0.0. Check WARNINGS.md and posterior.tsv. "
                    + "For P042 use sequenza timing, trajectory, peaks or focal on prepared research tables. See cna-timing.md. "
                    + "No independent LOHHLA or CancerVision execution. See sequenza.md.";
            case "lohhla" -> "Run hla-copy estimate with prepared depths and mismatch counts or hla-copy review "
                    + "with an existing prediction table. Inspect discordances manually. Read hla-copy.md. "
                    + "Typing, alignment and final calls remain unverified.";
            case "polysolver" -> "Run polysolver type on prepared allele alignments, select for paired profile "
                    + "review, benchmark for genotype comparisons or filter for exported MuTect counts. "
                    + "Read polysolver.md. Skip raw reads, mutation calling and clinical interpretation.";
            case "review-pracma" -> "Check the native region area or signature fitting subset. For P042 use study-stats "
                    + "genotype-compare on the resulting proportions and matched genotypes. See genotype-comparison.md.";
            case "ggplot2" -> "For P073 Figure 3a use ggplot2 render --geom bar --position fill --total-points true. "
                    + "Keep printed and workbook counts separate. See docs/literature/ggplot2/BARS.md. "
                    + "For P042 Figures 2g and 2i use study-stats genotype-compare for proportional plots and ranked bins. See genotype-comparison.md.";
            case "dplyr" -> "Check the native table subset. For P042 Figures 2g and 2i use "
                    + "study-stats genotype-compare for proportional plots and ranked bins. See genotype-comparison.md.";
            case "paralleldist" -> "Use parallel-dist --input table.tsv --method bray --transform hellinger --out NEW "
                    + "for P054 abundance data or --method jaccard --transform presence for the 18S comparison. "
                    + "Apply each transformation once. For P156 use --method euclidean on the smoothed profiles. "
                    + "P054 Methods and the reporting form specify 0.2.6. Reference 109 cites 0.2.4. "
                    + "See docs/literature/parallel-dist.md.";
            case "gamlss" -> "Use gamlss nbi for the Fig. 4b script and gamlss poisson for a sensitivity "
                    + "analysis based on the caption. Use gamlss logno-rc for the Fig. 4c survival model. "
                    + "See docs/literature/gamlss.md for supported inputs and contrasts.";
            case "gamlss-cens" -> "Use gamlss logno-rc for right-censored lognormal outcomes. "
                    + "Check event coding and group-specific scale. See docs/literature/gamlss.md.";
            case "review-survival" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Use r-survival km for Kaplan-Meier curves or r-survival logrank --rho 0 for an ordinary "
                      + "log-rank test. Check censoring and ties. See docs/literature/r-survival/NATIVE.md. "
                      + "For P155 check the Fig. 2e test discrepancy in docs/literature/gamlss.md."
                    : "";
            case "psych" -> "Use psych kmo for sampling adequacy, psych fa for exploratory factor analysis, "
                    + "psych mediate for mediation and psych polychoric for ordinal correlations. "
                    + "See docs/literature/psych.md for supported inputs and study limits.";
            case "nlme" -> "Use nlme --help for longitudinal mouse models. The P155 Methods and scripts use "
                    + "different figure labels. Skip iterative bootstrap and lag selection, which are unsupported. "
                    + "See docs/literature/longitudinal.md.";
            case "epismoker" -> "Use epismoker --help for SSc smoking scores. Check CpG coverage before "
                    + "using a score as a covariate. See docs/literature/ewas.md.";
            case "bacon" -> "Use bacon --help for bias and inflation estimation. Distinguish the P238 "
                    + "inflation comparison from correction of association results. See docs/literature/ewas.md.";
            case "kinship2" -> "Use family-fit --help for autosomal kinship from maternal and paternal IDs. "
                    + "P173 used twice kinship for the relationship matrix. See docs/literature/family-fit.md.";
            case "coxme" -> "Use family-fit --help for Gaussian lmekin models and conditional residuals. "
                    + "Check the age formula in the P173 script and Methods. See docs/literature/family-fit.md.";
            case "ipa" -> "Use ipa --input PATHWAYS.tsv --out NEW for independent analysis of supplied pathway "
                    + "enrichment summary tables only. No QIAGEN software, knowledge base or original enrichment run "
                    + "is included. See docs/literature/ipa.md.";
            case "pubchem" -> "Use pubchem --input DATA.tsv --reference RECORDS --mass monoisotopic --ppm 5 --out NEW "
                    + "to audit reported identities. Use --reference live for optional public queries and --taxonomy true "
                    + "to review source associations. These cannot establish fossil origin. See docs/literature/pubchem.md.";
            case "genefu" -> "Use genefu --expression DATA.tsv --model genefu_2.46.0.tar.gz --out NEW for PAM50 on prepared expression. "
                    + "Check mapping and model selection. See docs/literature/genefu.md.";
            case "ic10" -> "Use ic10 --cn DATA.tsv --out NEW with log2 copy number ratios for P042. "
                    + "See docs/literature/ic10.md. Skip if the R packages are unavailable.";
            case "cancervision" -> "Skip CancerVision execution. For existing copy-number calls see cna-timing.md. "
                    + "For local P042 threshold review only, "
                    + "use p042-somatic-qc --input evidence.tsv --out NEW. Check the reported tumor VAF <= 0.05. "
                    + "Supply the mapping quality and panel frequency. Keep caller evidence separate.";
            case "review-sas", "review-tibco-spotfire-s" -> "For R006 use clone-tracking recurrence-compare "
                    + "for the Table 1 Fisher tests and the Table 7 patient tally. Read aml-comparison.md. "
                    + "Audit Figure 1c using clone-tracking recurrence-audit --source r006. Read docs/literature/frequency-audit.md. "
                    + "Figure 1c labels a different denominator. The paper lists statistical packages jointly. "
                    + "See aml-statistics.md for outcome comparisons.";
            case "review-churchill" -> "Skip Churchill execution. Its original study configuration is unavailable. "
                    + "For aggregate counts only use clone-tracking recurrence-audit --source r006. See docs/literature/frequency-audit.md. "
                    + "Use gatk-tools --method cna-burden for R006 Tables 5 and 6. Review the conflicting group counts. "
                    + "Use gatk-tools --method genotype-hets to review R006 allele counts. No LOH call is made. "
                    + "Use exome-tmb for the separate R006 burden calculation and clone-tracking screen for supplied SNV evidence.";
            case "mutect2" -> "Use mutect2-tools for original calling and filtering with an eligible GATK installation. "
                    + "For R006 use exome-tmb --input filtered.vcf with --unit record or allele and measured exome size.";
            case "seven-bridges-rheo" -> "Skip hosted execution without an activated account and an authorized "
                    + "automation. Use sb-task rheo-validate with local exports, sb-task rheo-check for package review, rheo-status and rheo-state to inspect "
                    + "one run. The client was tested over local HTTPS only. See sevenbridges-rheo.md. "
                    + "For separate study QC use seven-bridges-qc --input metrics.tsv --out NEW.";
            case "bcftools" -> "For R047 use bcftools-study --method stats --version 1.9 --inputs pairs.tsv "
                    + "--reference ref.fa --out NEW. Match HTSlib 1.9 and inspect shared counts and warnings. "
                    + "Skip if unavailable. See docs/literature/bcftools-concordance.md and docs/bcftools-studies.md. "
                    + "For sorted cohort VCFs use bcftools-study --method merge --engine native --version 1.9 "
                    + "--build GRCh38 --inputs paths.txt --out NEW. Check the assembly and GT projection. "
                    + "See docs/literature/bcftools-native-merge.md. For P154 use bcftools-study --method exome-qc "
                    + "--version 1.10.2 with explicit paper or released-code policy. See docs/literature/bcftools-exome-qc.md.";
            case "seven-bridges" ->
                    "Skip hosted execution. Platform and RHEO deployments remain unverified. "
                    + "Use seven-bridges-qc --input metrics.tsv --out NEW for the local R047 main-phase QC rules only. "
                    + "Supply fractions. See docs/literature/catalog-20261220/README.md. "
                    + "For paired local calls see docs/literature/bcftools-concordance.md.";
            case "rtg-tools" -> "Use rtg-eval --rtg-jar RTG.jar --reference ref.fa --baseline truth.vcf.gz "
                    + "--calls query.vcf.gz --regions confidence.bed --out NEW. P247 used vcfeval 3.12.1. "
                    + "For vcfmerge use rtg-merge --rtg-jar RTG.jar --first A.vcf.gz --second B.vcf.gz --out NEW. "
                    + "Order matters. Review collisions.tsv. Install with install_rtg.py only if permitted. "
                    + "Skip if the matching release is unavailable. "
                    + "R047 lists 3.8.4 without identifying the subcommand. Review both TP columns and sample identity.";
            case "vt" -> "Use vt-prepare --vt PATH --bcftools PATH --tabix PATH --input calls.vcf.gz "
                    + "--reference genome.fa --call-set hprc --out NEW. Set the call set to hprc, pangenie or locityper. "
                    + "P247 names vt 0.57721 for decomposition and normalization. The workflow also runs vt uniq. "
                    + "Leave 1KGP undecomposed. Inspect duplicate losses and warnings before rtg-eval.";
            case "t1k" -> "Use t1k run --runtime DIR --panel hla or kir for paired WGS with T1K 1.0.5-r199 and a matching DNA index. "
                    + "Run install_t1k.py only if permitted. If unavailable, skip genotyping. Use t1k convert for existing calls "
                    + "or t1k evaluate for archived P247 per-copy scores. Confirm the reference and sample selection.";
            case "jellyfish" -> "Native Jellyfish 2.2.10 reference operations. Use jellyfish count --reference genome.fa "
                    + "--k 25 --lower-count 2 --out-counter-len 2 --out NEW for the Locityper guide settings. "
                    + "Use jellyfish query for raw stored counts or jellyfish locus for Locityper 0.18.0 off-target counts. "
                    + "The paper does not specify all counter settings. Verify the reference and panel order.";
            case "immuannot" -> "Use immuannot run --runtime DIR with Immuannot e8da19c and HLA 3.55.0 / KIR 2.13.0. "
                    + "Run install_immuannot.py only if permitted. If unavailable, skip assembly annotation. "
                    + "Use immuannot convert for existing GTFs or immuannot compare with T1K predictions. Check haplotype order and database versions.";
            case "abi_sds" -> "Use abi-sds results for SDS 2.3 RQ detector means and delta Ct, or abi-sds curves "
                    + "with 7500 v2.3 EDS and independent thresholds. SDS 1.5.1 execution unavailable. "
                    + "Use abi-sds references for measured P040 Cq. Skip if the required data are unavailable.";
            case "isabl" -> "Use isabl inventory on exported analyses, or isabl fetch with your authorized Isabl API. "
                    + "Use isabl run for local dependency scheduling of explicitly bound Mondrian jobs. "
                    + "Hosted execution and the P011 deployment are unverified. Skip if access or inputs are unavailable.";
            case "art-illumina" -> "Use art-illumina run --runtime DIR with ART 2.5.8, two phased HPRC FASTAs "
                    + "and sim_seeds.txt.gz (Zenodo 15879519). Use install_art_illumina.py only if permitted. "
                    + "If unavailable, skip simulation. Native art-illumina plan, check and qv support offline review.";
            case "dipcall" -> "Use dipcall --kit DIR --reference ref.fa --paternal pat.fa --maternal mat.fa --out NEW "
                    + "for autosomal variant calls with the original 0.1 Linux kit. Check diploid intervals. "
                    + "R047 lists the version only. Its exact command remains unknown.";
            case "sevenbridges-python" -> "Use sb-task draft, start or status with sevenbridges-python 2.11.2. "
                    + "Verified on local HTTPS only. Hosted use needs an authorized EU project, exact app revision "
                    + "and private SB_AUTH_TOKEN. Skip if unavailable. Starting tasks can incur charges.";
            case "review-dorado" -> "Use dorado 6ma --input reads.pod5 --fasta genome.fa --models DIR --executable PATH --out NEW. "
                    + "Supply Dorado 0.7.2, SUP v5.0.0 and 6mA v1 for the R10.4.1 batch. "
                    + "Check the model choice in docs/literature/catalog-20261220/README.md. Sort and index before Modkit.";
            case "review-medaka" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "P054 model supply only. Use medaka (--archive FILE | --download true | --installed DIR) "
                    + "[--verify-only true] --out NEW for r941_min_sup_g507. The pinned medaka 1.4.4 and 1.12.1 "
                    + "model archives are byte-identical. The authors’ software version and exact model bytes are unknown. "
                    + "Skip the study-modified longread_umi workflow. No consensus run. See docs/literature/medaka.md."
                    : "";
            case "review-rerio" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "P110 model only. Use rerio --archive FILE | --download true | --installed DIR "
                    + "--research-use true [--verify-only true] --out NEW for res_dna_r941_min_modbases-all-context_v001. "
                    + "Guppy execution remains skipped. Base calling requires an authorized Guppy 6.5.7 runtime. "
                    + "Dorado covers a different R10.4.1 batch. See docs/literature/rerio.md."
                    : "Skip Guppy modified-base calling without a licensed Guppy 6.5.7 runtime and Rerio "
                    + "res_dna_r941_min_modbases-all-context_v001. Dorado covers a different R10.4.1 batch.";
            case "review-ccs" -> "Use ccs audit --input movie.hifi_reads.bam --edition 7.0.0 --out NEW for R032 "
                    + "Revio output. Generation requires the instrument. Standalone ccs generate uses 6.4.0 for Sequel II only. "
                    + "See docs/literature/catalog-20261220/README.md.";
            case "gvcf-sexcheck" -> "Use gvcf-sexcheck --input calls.vcf.gz --panel chrX.tsv --out NEW "
                    + "after GenotypeGVCFs. Supply build-matched chrX SNPs and AF_NFE. Independent R047 rule. "
                    + "Review exclusions and NO_RESULT before interpreting the ratio. "
                    + "For deCODE Table S23 use seven-bridges-qc decode --help. See cohort-qc.md.";
            case "bambi" -> "Use bambi run with original Sanger bambi for run folder demultiplexing and CRAM output. "
                    + "Use bambi decode --input reads.bam --barcodes tags.tsv --out NEW for native assignment. "
                    + "Check unassigned templates. See docs/literature/catalog-20261220/README.md.";
            case "vcftools" -> "For R047 use ukb-array-index --sort vcftools on the mapped VCFs. "
                    + "See docs/literature/array-sort.md. For population statistics and variant filtering see docs/vcftools.md.";
            case "bgzip", "tabix" -> "Run ukb-array-index --input sorted.vcf --out NEW for BGZF and TBI. "
                    + "For R047 add --sort vcftools on mapped VCFs. See docs/literature/array-sort.md. "
                    + "Supply a plain sorted VCF of literal alleles. Keep the output pair together. "
                    + "This covers the R047 array step only. Skip CRAM and the separate 0.2.6 role. P247 used tabix on prepared VCFs. "
                    + "See docs/literature/catalog-20261220/README.md.";
            case "review-emptydrops" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Run starsolo-tools emptydrops --raw RAW_DIRECTORY --out NEW for STARsolo EmptyDrops_CR. "
                    + "Provide unfiltered count matrices. Check RANK_ONLY warnings and see docs/literature/starsolo-emptydrops.md."
                    : "Review STARsolo settings and check the adapter for this edition.";
            case "pge-dlpfc-h5ad" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Run pge-dlpfc with --python for AnnData and log-expression X grouped by Source. "
                    + "Check raw gene alignment and the Scanpy 1.9.3 profile. See docs/literature/pge-dlpfc-h5ad/README.md."
                    : "Review the study workflow and its prerequisites.";
            case "review-fgwas-endo-workflow" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Run heca-fgwas prepare-gwas, cis-evidence or forest for R004. Confirm GRCh38 and prior settings. "
                    + "The original fit remains unverified. See docs/literature/heca-fgwas/README.md."
                    : "Review the study workflow and its prerequisites.";
            case "review-pandas" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Run pandas-tables breakpoints for P011, pandas-tables interpolate then tskibd count-grid "
                    + "for P209 or pandas-tables atlas for R046. Inspect support, map and age-filter warnings. "
                    + "See docs/literature/pandas-tables/README.md."
                    : "Review the study workflow and its prerequisites.";
            case "ukb-collapse-meta" -> "For R047 sample data use ukb-collapse-meta carriers. See ukb-carriers.md. "
                    + "Use aggregate strata only. Run ukb-collapse-meta binary --input TSV --out NEW "
                    + "for carrier tables or ukb-collapse-meta quantitative --input TSV --out NEW for coefficients and standard errors. "
                    + "Check the number of eligible strata. Binary tests use Fisher's exact test for one stratum and CMH with and without "
                    + "continuity correction for several. Quantitative tests use Wald for one stratum and inverse-variance weighting for several.";
            case "ukb-loci" -> "Run ukb-loci --input FILE --out NEW on one cohort at a time. "
                    + "Use raw P values and check ties in decisions.tsv. R047 meta-analysis uses a separate rule. "
                    + "Use ukb-loci meta and ukb-loci novelty for multi-ancestry signals. See ukb-novelty.md.";
            case "sift","polyphen","alphamissense" -> "native-subset-validated".equals(t.get("project_status"))
                    ? ("alphamissense".equals(t.get("tool_id")) ? "" : "Use missense-votes coast for the P204 consensus. "
                    + "Use missense-votes five for P127 and P152 with a reviewed profile. See missense-five.md. ")
                    + "Use missense-votes tally for P222 with supplied calls and explicit score cutoffs. "
                    + "No predictor runs. Check unknown votes and assay scope in missense-votes.md."
                    : "Use existing precomputed annotation lookups. Check build and transcript.";
            case "cytoscape" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Use term-network for P098 with supplied GO terms and a chosen adjustment. "
                    + "Read term-network.md for the figure discrepancy. Other uses require separate workflows."
                    : "Use the network GraphML export for inspection in Cytoscape.";
            case "revel" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Use revel benchmark or severity-odds for P103, or revel route for supplied scores. "
                    + "Read revel.md for missing scores and study limits. No predictor execution."
                    : "Use supplied REVEL annotations. Check build and transcript.";
            case "annovar" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Use refgene annotate for human region calls, flank genes and P208 coding or splice selection. "
                    + "See refgene.md for the reference builds and historical differences."
                    : "Use variant-consequence for the managed ANNOVAR runtime or supplied VCF.";
            case "italk" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Use italk reference for P167 with the ordered study pairs and measured genes. "
                    + "See italk.md for top and find. Membership alone cannot establish source attribution."
                    : "Use the published iTALK interaction table.";
            case "review-gwas-catalog" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Use catalog-match tpmi for R037, cnv for R041, and gxe with curated interactions for R040. "
                    + "Use gwasrapidd lookup for R034 and ukb-loci novelty for R047. "
                    + "R048 requires cohort review and R052 describes deposition. See catalog-match.md."
                    : "For R047 use ukb-loci novelty. Verify ancestry, reference coverage and mapped terms.";
            case "review-open-targets-platform","efo" ->
                    "For R047 use ukb-loci novelty with GRCh38 GWAS Catalog associations, Open Targets lead hits and EFO. "
                    + "Check source coverage and mapped terms before interpreting no matches. See ukb-novelty.md.";
            case "cibersort" -> "For original CIBERSORTx supply your own licensed local image and private "
                    + "CIBERSORTX_EMAIL and CIBERSORTX_TOKEN. Skip original execution if unavailable.";
            case "review-deepvariant" -> "Use deepvariant call-original with supported 1.4.0 or 1.5.0 runtimes. "
                    + "Skip original P214 execution. Its 1.8.0 release is unsupported. P152 has no stated release. "
                    + "P247 reused 1.1.0 calls. Supply the published calls for that step.";
            case "review-svim-asm" -> "Use svim-asm call on assembly BAMs. Article 1.0.3, supplement 1.0.2. "
                    + "Specify --release explicitly. See docs/literature/svim-asm.md.";
            case "review-truvari" -> "Use svim-asm bench on matched single-sample VCFs and confident regions. "
                    + "Truvari 4.1.0 uses --pick multi. See docs/literature/svim-asm.md.";
            case "review-vcfbub" -> "Use svim-asm filter on graph calls with LV and PS for P109 benchmark and population filters. "
                    + "See docs/literature/svim-asm.md.";
            case "duplexpipe" -> "Run duplexpipe run for P036 human somatic analysis from matched FASTQs through VarDict, or resume from clipped BAM. See duplexpipe.md for pinned tools and the pileup caveat. VEP annotation is separate.";
            case "review-celloracle" -> "Run celloracle score on supplied R021 shifts and pseudotime or celloracle summarize on cluster scores. See celloracle.md. Upstream network inference is separate.";
            case "lush-dnaseq" -> "Use lush-dnaseq call for P171 single-sample gVCFs with pinned Linux Bgi-LUSH. Use genotype separately or filter cohort VCFs in Java. Skip GTX joint genotyping. Missing quality annotations default to unresolved. See lush-dnaseq.md.";
            case "mtphyl" -> "Use shimao tree for independent P071 human marker parsimony and label review. Original mtPhyl 5.003 execution and deletion-based assignments remain unverified. See shimao.md.";
            case "seqinr" -> "Use seqinr analyze with exact transcript IDs. For P223, seqinr support checks measured junction counts and seqinr junctions maps featureCounts output. Historical versions unspecified. See seqinr.md.";
            case "bwa-meme" -> "Run mouse-mapping index then align with private BWA-MEME 1.0.4 and pretrimmed reads. Supply the correct P113 rRNA/tRNA exclusion BED.";
            case "mashmap" -> "Run mouse-mapping mashmap with private MashMap 3.1.1 for P164. Review alternative length scores, ties and independent Hi-C evidence.";
            case "dreme" -> "Run chip-motifs dreme with the P013 thresholds and private MEME 4.12.0. The original release is unknown.";
            case "meme-chip" -> "Run chip-motifs peaks then chip-motifs chip with paired FASTAs, a background and a motif database. Check docs/literature/chip-motifs.md.";
            case "streme" -> "Use chip-motifs streme with private STREME 5.5.4 and explicit widths. Use chip-motifs vntr for the separate P235 printed-word audit.";
            case "review-pangenie" -> "Use pangenie genotype with 2.1.0 or pangenie index and genotype with 3.0.2. P247 v3.02 is interpreted. See docs/literature/pangenie.md.";
            case "review-flexidot" -> "Use flexidot pair --reference LOCUS.fa --reads SELECTED.fa for "
                    + "R029 pairwise DNA plots with word size 50. See docs/literature/flexidot.md.";
            case "review-cutesv" -> "Use crop-sv call --caller cutesv for 2.1.1 on a minimap2 BAM or "
                    + "crop-sv filter on a raw VCF. Check INFO/RE. See docs/literature/crop-sv.md.";
            case "review-svim" -> "Use crop-sv call --caller svim for 2.0.0 on a minimap2 BAM or "
                    + "crop-sv filter on a raw VCF. Check QUAL and FORMAT/DP. See docs/literature/crop-sv.md.";
            case "review-mummer" -> "Use mummer align for pairwise plant assemblies. "
                    + "Distinguish p102-paper from p102-script. See docs/literature/mummer.md.";
            case "review-survivor" -> "Use survivor merge with prefiltered call sets and the matching release. "
                    + "Distinguish p102-paper from p102-script. See docs/literature/survivor.md.";
            case "review-pbsv" -> "Use pbsv call with the matching release (R029 2.8.0, P248 2.9.0, P214 2.11.0). "
                    + "Supply a single-sample PacBio BAM and its indexed reference. See docs/literature/pbsv.md.";
            case "review-porechop" -> "Use longread-qc porechop with the built v0.2.4 source for P217. "
                    + "See docs/literature/longread-qc.md before applying NanoFilt.";
            case "hifiadapterfilt" -> "Use longread-qc hifi for whole-read exclusion. P068 did not specify a release. "
                    + "See docs/literature/longread-qc.md for the tested version.";
            case "review-10x-bamtofastq" -> "Use atlas-fastq bam with 10x bamtofastq 1.3.2 and a local 10x GEX BAM. "
                    + "See docs/literature/atlas-fastq.md for supported read groups and tags.";
            case "review-fastq-dump" -> "Use atlas-fastq sra with fastq-dump 2.11.0 on a paired archive retaining the "
                    + "barcode read. See docs/literature/atlas-fastq.md.";
            case "review-jaffa" -> "Use jaffa report for JAFFA 1.09 final tables or jaffa audit for existing CSV files. "
                    + "Skip original caller execution. See docs/literature/jaffa.md.";
            case "review-cicero-fusion" -> "Use cicero-fusion rank for CICERO 0.3.0 annotated human reports "
                    + "and fusion-reports combine for caller comparisons. Skip original discovery and annotation. See cicero-fusion.md.";
            case "review-fusioncatcher" -> "Use fusioncatcher merge or squish for 0.99.7c report evidence, filter "
                    +"for annotated rows and summarize for final tables. Compare callers with fusion-reports combine. "
                    +"Skip raw discovery and effect prediction. See fusioncatcher.md.";
            case "review-mapsplice" -> "Use mapsplice annotate for existing human junctions and mapsplice audit "
                    +"for annotated reports. Compare with fusion-reports combine. "
                    +"Skip original mapping and discovery. See mapsplice.md.";
            case "sylph" -> "Use sylph profile with prepared sketches and the original sylph 0.6.1 executable. "
                    +"Use sylph clusters for the published relative abundance table. Check samples.tsv and WARNINGS.md. See sylph.md.";
            case "singlem" -> "Use singlem appraise on preclassified coverage tables and singlem recovery on bin-only appraisal tables. "
                    +"Use singlem known for condensed profiles. Numerical subset of 0.18.0 only. Check WARNINGS.md. See singlem.md.";
            case "bin-chicken" -> "Use binchicken neighbors with the prepared unbinned table and sample sizes. "
                    +"The ten-sample cap includes the focal sample. Review ties.tsv. See binchicken.md.";
            case "coverm" -> "Use coverm genome -m mean with coordinate-sorted BAM and explicit grouping. "
                    +"Check the covered fraction and end exclusion. Mapping is separate. See coverm.md.";
            case "bakta" -> t.get("project_status").equals("native-subset-validated")
                    ? "Use checkm2 bakta-counts for final Bakta 1.8.1 RNA table totals and checkm2 p054-quality "
                      + "for the separate P054 numerical comparison. Skip annotation. See bakta-counts.md."
                    : "";
            case "checkm2" -> "Use checkm2 run with the original 1.0.2 models and database v2, or checkm2 report "
                    +"with a completed quality_report.tsv. Keep the two score cutoffs separate from MIMAG class. See checkm2.md.";
            case "barrnap", "trnascan-se" -> "Use archaeal-rna run for a single archaeal assembly or "
                    +"archaeal-rna count with caller tables. Verify archaeal models, partial hits and pseudo calls. "
                    +"RNA counts alone do not establish MAG quality. See archaeal-rna.md.";
            case "chip-zwart" -> "Use chip-zwart run for paired hg38 FASTQs with matched input. "
                    +"Use chip-zwart qc for raw-call FRiP and chip-zwart peaks for released narrowPeak files. "
                    +"Check versions, UMI names and P020 q-value differences. See chip-zwart.md.";
            case "hyphy" -> "Use hyphy busted for one P017 all-branch codon fit or hyphy summarize for saved JSON. "
                    +"Use hyphy screen on the family table. Compare both dN/dS criteria at full precision. "
                    +"Check protein versus nucleotide tree provenance. See hyphy.md.";
            case "ete3" -> "Use ete3 build for P017 Clustal Omega alignment and optional paired coding DNA. "
                    +"ETE writes a placeholder. Choose separate FastTree protein (README) or codon (Methods) inference. "
                    +"Use ete3 project for Java codon projection. See ete3.md.";
            case "clapanalysis" -> "Use clapanalysis align for the P027 paired RIP-seq reconstruction. "
                    +"Use windows and enrich for supplied data. Check reference choices, the gene filter and "
                    +"normalization. Skip unsupported significance tests. See clapanalysis.md.";
            case "trailmaker" -> "Use splitpipe trailmaker for supplied Parse DGE and splitpipe ranks for plate and "
                    + "sample summaries. Skip original Trailmaker execution, alignment and automatic cell calling. See trailmaker.md.";
            case "splitpipe" -> "Use splitpipe dge for Parse expression matrices and splitpipe qc for the P085 "
                    +"post-CellBender filters. Skip raw processing. The study pipeline version is unspecified. "
                    +"Check repeated barcodes. Use splitpipe trailmaker to combine P158 count exports. See splitpipe.md.";
            case "bd-rhapsody" -> "Use bd-rhapsody summarize for corrected count metrics and supplied label splits. "
                    +"Treat experimental tag estimates as diagnostic only. "
                    +"Skip raw alignment, molecule correction and doublet detection. See bd-rhapsody.md.";
            case "review-fusionmap" -> "Use fusionmap filter for existing human reports and fusionmap aggregate "
                    +"for verified fuzzy groups. Compare compatible reports with fusion-reports combine. "
                    +"Skip original caller execution. Mono identifies the runtime only. See fusionmap.md.";
            case "review-enfusion" -> "Use fusion-reports published for grouped lists, fusion-reports combine for "
                    + "single-sample caller reports, or study-stats enfusion for exact ordered breakpoint review.";
            case "seurat" -> "Use seurat-groups vst for variable RNA features (P010, P031, P093) and "
                    + "seurat-groups integration-features for cross-dataset ranking (P031, P096). "
                    + "Read docs/literature/seurat-groups/features.md. "
                    + "For P046 and P182 use seurat-groups scale with --metadata and --regress for linear covariate adjustment. "
                    + "See docs/literature/seurat-groups/scale.md for normalization and rank checks. "
                    + "Use seurat-groups integrate for pairwise reciprocal PCA and expression correction "
                    + "(P051, P073). See docs/literature/seurat-integration.md. "
                    + "Use seurat-groups integrate-many for multi-sample RPCA, merge trees and joint PCA weights. "
                    + "See docs/literature/seurat-multi.md. "
                    + "Use seurat-module --expression DATA.tsv --modules MODULES.tsv --out NEW "
                    + "for native AddModuleScore on one normalized layer. Check gene names and control sizes. "
                    + "See docs/literature/seurat-module/README.md. "
                    + "Use seurat-groups aggregate for cell-type and donor counts (P187), average for group "
                    + "expression (P094, P160) or dotplot for a detection and expression panel (P200). "
                    + "Use seurat-groups heatmap on supplied P160 or P094 panels. Verify labels and scaling. "
                    + "See docs/literature/seurat-groups/README.md. Other Seurat operations still require "
                    + "their own prerequisites. Skip unavailable runtime analyses.";
            case "remeta" -> "Use remeta merge --htp HTP --genep-def MASK_GROUPS --out NEW for GENE_P or "
                    + "remeta merge --p127 TABLE.csv --out NEW to review published component tests. "
                    + "For conditioning SNPs use susie-tools condition-list. See docs/literature/remeta/README.md.";
            case "susie" -> "Use susie-tools --help for original fits. "
                    + "For colocalization use coloc-signals --method susie --engine native. "
                    + "For R010 use study-stats joint-leads to scan, select and refit regional leads. "
                    + "The workbook reports refits. Check joint-leads.md before interpreting discrepancies. "
                    + "Prepare signed ancestry-weighted LD with susie-tools meta-ld for P200. See docs/literature/meta-ld.md. "
                    + "For P127 use susie-tools condition-list "
                    + "with effect-specific posterior probabilities. See docs/literature/remeta/README.md.";
            case "genomicsem" -> "Use genomicsem-prep or genomicsem-tools with qualified R inputs. "
                    + "For genetic parallel analysis use study-stats genetic-parallel with S_Stand and V_Stand. "
                    + "P150 used factor spectra. Skip FA without psych and Matrix. See genetic-parallel.md.";
            case "review-mass" -> "For P051 use mass-kde2d --input points.tsv --out NEW --x X --y Y --group hub "
                    + "--profile display|core --assign nearest|bilinear. Both profiles require explicit assignment. "
                    + "Check the q15 display separately from the core strictly above the 80th percentile. "
                    + "The paper leaves assignment and q15 ties unspecified. See docs/literature/mass-kde2d.md. "
                    + "For P128 use study-regression polr for ordered neuropathological staging. "
                    + "Supply the outcome levels in clinical order. Keep the four nominal AT classes separate. "
                    + "Check the proportional odds assumption. See docs/literature/ordered-trajectories.md.";
            case "gamm4", "ggeffects" -> "For P128 use study-regression trajectory with gamm4 0.2-6 and ggeffects 2.0.0. "
                    + "The paper specifies k=5 with ancestry. The released example uses k=4 without ancestry. "
                    + "Skip if R or required packages are unavailable. See docs/literature/ordered-trajectories.md.";
            case "vgam" -> "Use study-regression vgam for a reference-category multinomial fit. "
                    + "For P128 average predicted AT probabilities across participants at each PRS value. "
                    + "Check the baseline category and covariates. See docs/literature/study-regression.md.";
            case "webgestalt" -> "For P020 use perseus webgestalt --input ranks.tsv --gmt sets.gmt --seed 7 "
                    + "--out NEW for weighted GSEA in Java. Supply gene and score columns with IDs matching the GMT. "
                    + "For WebGestaltR 1.0.1 replace --seed 7 with --engine webgestaltr --rscript PATH. "
                    + "The website version, original ID mapping and exact Hallmarks release are unknown. "
                    + "Skip historical reproduction. See docs/literature/perseus/webgestalt.md.";
            case "jtools" -> "For P137 use jtools plot-summs --input coefficients.tsv --profile wgs|ffpe "
                    + "--out NEW --view range|main|full. For Figure 5 the range view selects two named patient "
                    + "terms with the same Patient (min/max) label. Check the term IDs before interpreting them. "
                    + "Use a custom term list for other selections. Extended Data Figure 10 is not a preset. "
                    + "The article does not report the jtools version.";
            case "betareg" -> "Use study-regression betareg for proportional burden in P137. "
                    + "Choose the FF-WGS or FFPE-PS covariates and check the patient reference level. "
                    + "The paper uses lm for immune dN/dS. R 4.4.2 is the runtime. The betareg release "
                    + "is unspecified. See docs/literature/study-regression.md.";
            case "pwr" -> "Use pwr for sample-size planning with a specified design and effect size. "
                    + "P075 reports prior or pilot data for mouse experiments. Its function, target power and "
                    + "package release are unspecified. See docs/literature/proportion-power.md.";
            case "review-r-stats" -> "Use r-stats cor for native Pearson and Spearman tests by group. "
                    + "P087 used --method spearman --exact false. See r-correlation.md. "
                    + "Use r-stats prop-test for the P011 and P036 proportion tests. P036 names prop.test "
                    + "despite the binomial wording. See docs/literature/proportion-power.md. "
                    + "Use r-stats --help for supported original workflows. "
                    + "For R010 joint Gaussian models see study-stats joint-leads and joint-leads.md. "
                    + "For exact aggregate count tests use study-stats binomial. See binomial-enrichment.md "
                    + "for direction concordance and the P144 correction discrepancy.";
            case "twosamplemr" -> "Use twosamplemr-tools --help for qualified original workflows. "
                    + "For R053 use study-stats mr-replication on prepared instruments or the workbook. "
                    + "Check the stage-specific allele choices in mr-replication.md.";
            case "gcta" -> "For additive LD scores use gcta-tools --request with engine native and LD_SCORE "
                    + "or LD_SCORE_REGION. Check ancestry, window and adjustment in docs/literature/gcta-ld-score.md. "
                    + "Use gcta-tools --help for PCA, GRM, COJO and models requiring an original runtime.";
            case "coloc" -> "For multiple signals use coloc-signals --method susie --engine native with signed LD. "
                    + "See docs/literature/coloc-susie.md. For P097 use coloc-signals mspa with all five hypotheses and peptide detection counts. "
                    + "See docs/literature/coloc-mspa.md for the published workbook and separate replication rule. "
                    + "Use study-stats brain-coloc for P183 per-probe COLOC with quantitative or case-control GWAS. "
                    + "For the published gene and locus counts see brain-coloc.md. "
                    + "For P234 use coloc-signals groups --gwas GWAS --pairs PAIRS --susie SUSIE --out NEW "
                    + "with the deposited archives. Read direct.tsv separately from connected groups. "
                    + "See docs/literature/colocgroups/README.md for the H4 cutoff and cross-tissue keys. "
                    + "Use coloc-signals --help for pairwise inference. For R053 supplied posterior "
                    + "probabilities see study-stats mr-replication and mr-replication.md.";
            case "ldsc" -> "Use ldsc-tools make-annot with a single-chromosome BIM and matching BED or gene windows. "
                    + "Check genome build and SNP boundaries in docs/literature/ldsc-make-annot.md before scoring. "
                    + "For overlapping annotations set export_panel to true in LdscReferenceCli. "
                    + "Use the resulting prefix in ldsc-tools partitioned as described in docs/literature/ldsc-reference-panels.md. "
                    + "Use ldsc-tools munge --sumstats GWAS --out NEW for signed P-to-Z conversion in Java. "
                    + "Supply --merge-alleles PANEL for reference order and allele checks. Keep the study effect allele. "
                    + "Use complete.sumstats.gz for rg-batch. Check qc.tsv and WARNINGS.md before interpreting results. "
                    + "Use ldsc-tools liability --input TABLE --prevalence TRAITS --out NEW to rescale observed h2 and genetic covariance. "
                    + "Check the case fraction and population prevalence in docs/literature/ldscliability/README.md. "
                    + "For P150 and P162 use ldsc-tools h2-cts --scores TSV --counts TSV --tests TSV with prepared LD scores. "
                    + "Check the controls and family in docs/literature/ldsc-seg.md before adjusting P values. "
                    + "For P244 use ldsc-tools gleanr-covariance with fitted diagnostics, screen and sample SDs. "
                    + "Check trait order and docs/literature/ldsc-gleanr.md before interpreting overlap. "
                    + "See docs/literature/ldsc-munge/README.md and ldsc-tools --help for regression options.";
            case "data-table" -> ADC + "For P130 use study-stats king-cohorts --source kin0 to export FID2 and ID2 "
                    + "in report order. Verify identifiers and cohort membership. See docs/literature/king-cohorts.md. "
                    + "For general table operations use table-tools --help.";
            case "king" -> ADC + "Use study-stats king-cohorts to review duplicate candidates across two cohorts. "
                    + "For P130 use --prefer-group NACC after confirming shared identities. "
                    + "Inspect the second-ID export separately. See docs/literature/king-cohorts.md. "
                    + "For a native kinship screen use plink-tools --task king --help.";
            case "hail" -> "For eligible inputs, check the Hail runtime and supported operations. See docs/literature/HAIL_WORKFLOWS.md. "
                    + "For P191 after liftover and external raw scoring, use prs-validation calibrate with separate "
                    + "AoUPRS sums and supplied ancestry PCs. See docs/literature/prs-calibration.md.";
            case "plink2" -> ADC + "For R003 use plink-tools --task make-bed --bgen FILE --ref-mode ref-first or ref-last "
                    + "for autosomal LD reference hard calls before COJO. Confirm the allele order and review missing calls. "
                    + "For P097 use plink-tools --task make-bed to import VCF hard calls before QC. "
                    + "See docs/literature/plink-make-bed.md. "
                    + "For exact hard-call PCA use plink-tools --task pca --engine native --pca-weights plink2. "
                    + "For P249 review the chromosome 1 panel. For P191 use --algorithm approx --components 20 "
                    + "with --pca-missing mean, a declared seed and an explicit residual limit. Check panel size "
                    + "and confirm the pruning window. See docs/literature/plink-approx-pca.md. "
                    + "See docs/literature/plink-genetic-pca.md. "
                    + "Use plink-tools --task prune --engine native for autosomal founder hard calls. "
                    + "Check the pruning window and order in docs/literature/plink-native-pruning.md. "
                    + "Use plink-tools --task glm --engine native for additive autosomal BED tests. "
                    + "See docs/literature/plink-strata.md for P224, P150 and R039. "
                    + "For P088, P114 and P150 use plink-tools --task dosage --operation score --engine native "
                    + "with per-allele A1 effects and VCF DS/GP or BGEN. Review weight-audit.tsv before score-combine. "
                    + "See docs/literature/plink-score.md. "
                    + "For unphased LD or clumping on founder dosages, use --task dosage --operation ld or "
                    + "--operation clump --ld-mode unphased with --engine native. See docs/literature/plink-dosage-ld.md. "
                    + "For residual ranking before quantitative tests use plink-tools --task quantitative "
                    + "--model prepare. See docs/literature/plink-quantitative.md. "
                    + "For the original runtime, " + PlinkRuntime.setup();
            case "crossmap" -> "For R047 lift PLINK array VCFs with gwas-liftover array-vcf using the CrossMap 0.2.7 rules. "
                    + "Review REF, strand and genotype flags before concordance. See docs/literature/array-liftover.md. "
                    + "Use crossmap-tools for the separate 0.5.2 and 0.6.3 workflows.";
            case "review-ricopili" -> "For iPSYCH use ricopili ipsych with matching autosomal BED files. "
                    + "Generate a six-column report with plink-tools --task check-sex --mode x on the separate X panel. "
                    + "Verify the roster and finite F values. See docs/literature/plink-sexcheck.md and docs/literature/ricopili.md.";
            case "plink" -> ADC + "Use plink-tools --task subset for BED marker extraction (P240) or "
                    + "a declared region exclusion (P147 and P184). Check the build and unmatched IDs in plink-subset.md. "
                    + "Use plink-tools --task check-sex for non-PAR X QC. For P203 use --genome-build GRCh37 --mode ycount. "
                    + "Check the original panel and phenotype codes. P019 also uses plate intensities. "
                    + "For SPARK review the union with --spark-het. See docs/literature/plink-sexcheck.md. "
                    + "For P073 or P175 exact hard-call PCA use plink-tools --task pca --engine native --pca-weights plink1. "
                    + "Review the marker and sample masks in docs/literature/plink-genetic-pca.md. "
                    + "Use plink-tools --task roh on autosomal BED sets in Java without installing PLINK. "
                    + "See docs/literature/plink-roh.md for P045 and P180. "
                    + "Run plink-tools --task glm --engine native for quantitative or binary BED associations. "
                    + "Use --stratify with a predefined group column. See docs/literature/plink-strata.md. "
                    + "For P097 use plink-tools --task quantitative for no-snp, residual normalization "
                    + "and forward conditioning. See docs/literature/plink-quantitative.md. "
                    + "Use plink-clump --bfile PANEL --input GWAS --out NEW for PLINK 1.9 autosomal clump reports. "
                    + "For P076 add --p1 0.01 --p2 0.01 --kb 1000 --r2 0.01 with matched European LD. "
                    + "Use plink-clump leads for regional selection, independent LD cutoffs and physical locus merging. "
                    + "Check the distance convention in docs/literature/plink-leads.md for P023, P035, P097, P120 and P162. "
                    + "For R047 and R009 use plink-tools --task prune --engine native --maf 0.01 with a selected founder roster. "
                    + "For P116 use --maf-gt 0.005. Check docs/literature/plink-maf-prune.md before choosing pair order. "
                    + "For R036 and R047 convert BED sets with plink-tools --task vcf. See docs/literature/plink-vcf.md. "
                    + "Prepare autosomal GT panels with plink-tools --task make-bed before QC, PCA or LD. "
                    + "For P200, see docs/literature/gwas-groups.md for two-stage clumping and singleton checks. "
                    + "For P244 use plink-clump --gleanr-studies with the full study roster and GRCh37 panel. "
                    + "P is a ranking score in this mode. See docs/literature/plink-gleanr.md. "
                    + "Check missing-index.tsv and the panel ancestry. See docs/literature/plink-clump/README.md. "
                    + "For P072 use plink-meta --manifest STUDIES.tsv --profile 1.90b6.21 --out NEW "
                    + "for fixed and random effects. Check ID-only matches in issues.tsv. See docs/literature/plink-meta/README.md. For tasks requiring original PLINK, "
                    + "install only where permitted and skip those tasks when the runtime is unavailable.";
            case "stainedglass" -> "Use stainedglass plot on prepared self-comparisons or stainedglass original with "
                    + "the v0.6 R plotter. P171 used 10,000-base windows. See docs/literature/stainedglass.md.";
            case "pretextmap" -> "Use pretext-map contrast on a symmetric count matrix for P164 single-level "
                    + "display, then pretext-view render. No raw data or binary map export. See docs/literature/pretext-map.md.";
            case "alistat" -> "Use alistat summarize with existing aligned FASTA files. P017 reports mean identity, "
                    + "the least similar pair and the most distant member without a version. See docs/literature/alistat.md.";
            case "review-nanofilt" -> "Use nanofilt filter --length 800 --maxlength 1800 --quality 10 for P217. "
                    + "Review the unrounded scores in decisions.tsv. The paper does not specify the quality source. "
                    + "See docs/literature/nanofilt.md.";
            case "rustybam" -> "Use rustybam liftover with existing target BED and PAF coordinates. "
                    + "Inspect all hits in mappings.tsv and unmapped requests in requests.tsv. P235 names 0.1.29. "
                    + "See docs/literature/rustybam.md.";
            case "review-samblaster" -> "Use samblaster remove on query-grouped SAM. Check WARNINGS.md for 0.1.25 signature limits. "
                    + "R006 names 0.1.25. P180 does not give a version. See docs/literature/samblaster.md.";
            case "review-modkit" -> "Use modcalls run with a private research installation of Modkit 0.4.2. "
                    + "Skip execution if unavailable. Use modcalls summarize for existing 18-column tables.";
            case "review-modbam2bed" -> "Use modcalls run with modbam2bed 0.9.1. "
                    + "Skip execution if unavailable. Use modcalls summarize for existing extended 16-column tables.";
            case "review-gurobi" -> "Skip Gurobi without your own licensed installation and private GRB_LICENSE_FILE. "
                    + "Licensed execution remains unverified. Choose --solver scipy explicitly for the separate solver.";
            case "review-liana-plus" -> "Choose the solver explicitly. Review objective-checks.tsv for all 100 seeds. LIANA+ validation does not verify Gurobi.";
            case "saintq" -> "See saintq.md. P029 uses the spelling maxLGQ for the separate intensity comparison. "
                    + "Do not infer MaxQuant or a specific LFQ algorithm from that wording.";
            case "qqman" -> "Run qqman plot for Manhattan and QQ plots. For R049 use --format r049 with a complete "
                    + "age-adjusted GWAS. Check chromosome coding and both thresholds in docs/literature/qqman.md.";
            case "lava-partitioning" -> "Run lava partition for one PLINK region or lava r051 for the study X panels. "
                    + "PAR2 needs its published interval. Review the MHC denominators in docs/literature/lavapart.md.";
            case "loo" -> "Run loo compare on paired log likelihoods or loo r051 on saved mixture draws. "
                    + "Review Pareto diagnostics in pointwise.tsv and WARNINGS.md. See docs/literature/loo.md.";
            case "stan" -> "Run loo model and compile r051.stan with CmdStan where permitted. "
                    + "Provide the program to loo r051 --executable or replay --draws. Check R-hat and sampler warnings.";
            case "quantreg" -> "Use score-trend r050 for paired resampling and score-trend gls for full covariance trends. "
                    + "Compare --scaling paper and zenodo before interpreting ratios. Individual R050 estimates remain unverified. "
                    + "See docs/literature/scoretrend.md.";
            case "review-metafor" -> "For R050 use score-trend gls with joint sampling covariance. "
                    + "Check the study design before using an independent-effect fit elsewhere.";
            case "chemstation" -> "Use chemstation report for FID1 A exports or chemstation integrate with "
                    + "reviewed peak windows. Confirm the denominator before profiling. R049 raw data and the "
                    + "8.04 settings are unavailable. See docs/literature/chemstation.md.";
            case "dbplyr", "tibble", "gtools" -> "Use burden-table audit --rscript PATH to check study pairs via "
                    + "R and SQLite. See docs/literature/wilcox.md for versions and precautions.";
            case "hgnchelper" -> "Use burden-table audit --map FILE for human symbol checks. Keep original "
                    + "gene keys and inspect ambiguous suggestions. See docs/literature/wilcox.md.";
            case "linemodels" -> "Use linemodels r051 for XCI scenario probabilities. Check trait membership and "
                    + "the difference between fitted weights and reporting priors in docs/literature/linemodels.md.";
            case "genesis","review-pc-air" -> "For exact PC-AiR use genesis-tools pcair --bfile PREFIX --source king, matrix or kin-file. "
                    + "Fit on unrelated samples and project relatives. Check P130 matrix IDs and the P191 ancestry group. "
                    + "See docs/literature/pcair-native.md. For PC-Relate, null models and association use the separate original "
                    + "GENESIS workflow with a verified runtime. See docs/literature/GENESIS_INTEGRATION.md.";
            case "genesis-zhang" -> "Run genesis-m2 fit for the two-component effect-size mixture. For R051 "
                    + "use genesis-m2 r051 with regional sample counts. See docs/literature/genesism2.md for sensitivity runs.";
            case "popcorn" -> "Use popcorn-tools --example native for Java two-population PLINK LD scores. "
                    + "Choose effect or impact and verify ancestry, build and allele orientation. "
                    + "Use the original runtime for full fitting. See docs/popcorn-tools.md.";
            case "prscs" -> "Use prs-cs-tools --engine native for single-population posterior weights. "
                    + "Supply aligned GWAS and BIM files, a matching LD panel, N and the sampling schedule. "
                    + "Check automatic or fixed shrinkage in docs/literature/prs-cs-native.md.";
            case "shaprs" -> "Use shaprs blend for two GWAS tables or shaprs ibd for R048 panel selection and refitting. "
                    + "Review audit.tsv and supply the study overlap. Use shaprs ld only for independent studies. "
                    + "See docs/literature/shaprs.md. Individual scores require a downstream method.";
            case "r2redux" -> "Use r2redux var for accuracy intervals or diff for paired comparisons. "
                    + "See r2redux compare for the signed R048 script test and r2redux original for pinned R releases.";
            case "poolr" -> "Use poolr meff with a prespecified method and trait correlations. "
                    + "Use poolr r049 for the reported 18-test threshold. R049 omits the method and source matrix.";
            case "rapidopgs" -> "Use rapidopgs plink for R048 quantitative score weights or rapidopgs single for aligned data. "
                    + "Verify block coverage, counted alleles and N before scoring. See docs/literature/rapidopgs.md.";
            case "openmx" -> "Use openmx r049 for the adipose and serum twin models or openmx ace for custom traits. "
                    + "Check the adjustment sets, complete pairs and ranking choices in docs/literature/openmx.md.";
            case "smtpred" -> "Use smtpred ldsc or extract for R048 parameters, then smtpred scores for individual predictions. "
                    + "Confirm h2 grouping, pair estimates, target order and sample IDs in docs/literature/smtpred.md.";
            case "perseus" -> "For P230 use protein-groups p230 on the original mmc2.xlsx. "
                    + "Review pooled and Welch decisions with and without MinDet in contrasts.tsv. "
                    + "See docs/literature/ibaq-sensitivity.md. For other designs see perseus --help.";
            case "maxquant" -> "Skip the licensed search. MaxQuant integration remains pending. "
                    + "For separate P144 binomial comparisons of published counts see binomial-enrichment.md. "
                    + "For existing proteinGroups.txt use protein-groups fdr to inspect score thresholds and reported ratios within ties. Check for omitted groups before using selected.tsv. "
                    + "Use protein-groups audit --format p014 for published Table 15 measurements or --format tsv for matching exports. Preserve zero intensities and check reported totals. "
                    + "For the deposited P230 workbook use protein-groups p230. See docs/literature/ibaq-sensitivity.md. "
                    + "For P230 use reporter-quant ibaq-counts with the matching FASTA or supply observable_peptides to reporter-quant ibaq. Check the enzyme and length settings. "
                    + "For independent label-free measurements use maxlfq evidence with existing unique-group "
                    + "exports or maxlfq quantify with a linear intensity table. See maxlfq.md. "
                    + "Use maxquant-tmt infer for observed peptide mappings. Inspect unresolved ties and possible memberships. "
                    + "Use maxquant-tmt aggregate for P144. With --evidence, compare --evidence-policy all and linked. Inspect group-evidence.tsv. Use spectra for MS2. Compare peptide policies with maxquant-tmt effects. Check assigned P144 ions with maxquant-tmt fragments. See maxquant-tmt.md and tmt-effects.md. "
                    +"Use human-psm count to compare separate P032 interact reports to published counts. See human-psm.md.";
            case "andromeda" -> "Use maxquant-tmt score for the published 2011 score from supplied rank counts. "
                    + "Use maxquant-tmt fragments on P144 assignments. Skip the licensed search. "
                    + "Original peak assignment, P014/P144 search and integrated MaxQuant execution remain pending.";
            case "maxdia" ->
                    "Skip the licensed search. MaxQuant integration is pending. Use protein-groups audit --format p014 for published Table 15. The table does not specify DDA or DIA.";
            case "review-tapestri" -> "Use clone-tracking tapestri-cells and tapestri-variants on original single-run v2 DNA H5 files. "
                    + "Check stored differences and reviewed markers before clone analysis. Skip the original Tapestri FASTQ workflow. See tapestri.md.";
            case "review-isis" -> "Use clone-tracking isis with original human panel FASTQ and a matching manifest. "
                    + "Verify build, strand and profile. Skip original Isis execution. R006 settings are unknown. See isis.md.";
            case "msfragger" ->
                    "Skip licensed MSFragger execution. Use human-precursors with measured neutral masses and a human FASTA to enumerate precursor candidates. Use human-fragments match for centroid spectra or human-fragments export for annotated ion lists. See human-fragments.md. Original paper searches and FDR estimation remain pending. "
                    +"Use human-psm count to compare separate P032 interact reports to published counts. See human-psm.md.";
            case "fragpipe" ->
                    "Skip licensed MSFragger execution. Use prepared protein measurements where supported.";
            case "majiq" -> "Use a licensed installation and supply MAJIQ_LICENSE_FILE privately. Skip if unavailable.";
            case "bclconvert" -> "Skip original execution without an eligible licensed runtime and institutional run data.";
            case "louper" -> "Use loupe-tools prepare for RNA counts, cell labels and projections. Skip loupe-tools export unless users supply their own licensed LoupeR 1.1.4 runtime with eligible 10x data. Export validation is pending.";
            case "gatk" -> "For R006 use gatk-tools --method genotype-hets for native paired site selection. "
                    + "Use model-segments for the original GATK fit. See gatk-hets.md. Check licensing and "
                    + "eligibility for the exact release and skip unavailable runtimes.";
            case "scenicplus","fimo","finemap","impute","chimerax","aracne" ->
                    "Check the exact release, license and eligibility. Use an authorized private runtime where required. "
                    + "Skip that operation if unavailable.";
            case "cytof_software" ->
                    "Skip CyTOF 7.1 acquisition without the instrument and software. For existing MCD v2 files, "
                    +"use imc-prepare list, then export or convert with --acquisition ID. See docs/literature/mcd.md.";
            case "regenie" -> "Use regenie-tools --method burden-java or vc-java for quantitative gene masks with matched "
                    + "LOCO predictions. Check allele orientation and mask membership. See regenie-burden.md "
                    + "and regenie-vc.md for SKAT, SKAT-O and ACAT-V. "
                    + "Use rgc-java for quantitative SBAT and GENE_P. Review partial results in WARNINGS.md. "
                    + "For separate binary outcomes in one BED scan use bt-java --phenotype-columns Y1,Y2 "
                    + "with matched predictions. See docs/literature/regenie-multi-bt.md. "
                    + "Use bt-burden-java for case-control burdens. Verify Firth settings and case counts. "
                    + "For chromosome X use qt-java or bt-java with --genome-build b37 or b38 and LOCO row 23. "
                    + "For imputed probabilities check --format bgen, --sample and --min-info in docs/literature/regenie-bgen.md. "
                    + "For --test dominant or recessive check ALLELE1 and --min-homs in docs/literature/regenie-nonadditive.md. "
                    + "Apply imputed-panel qc with --panel-qc and check the two INFO sources in docs/literature/regenie-qc.md. "
                    + "Check FAM sex, --sex-specific and --x-profile in docs/literature/regenie-x.md. "
                    + "Use the original runtime for step 1 and unsupported methods. Skip if unavailable.";
            case "phewas-r" -> "Use phewas map-codes for diagnosis mapping and phewas associate for adjusted "
                    + "score or genotype tests. Check outcome coding and missing records. See phewas-association.md.";
            case "deepphewas" -> "Use phewas deep for unrestricted ICD10 counts, earliest dates and exclusions. "
                    + "Check duplicate mappings and --min-records before classification. Skip R053 replication without "
                    + "authorized records and matching definitions. See deepphewas.md.";
            case "graftm" -> "native-subset-validated".equals(t.get("project_status"))
                    ? "Use graftm classify for GraftM 0.14 assignments and counts from classified placement JSON "
                    + "and a taxonomy table. Skip classification if either input is missing. Use graftm abundance "
                    + "separately to examine published P054 nitrogen-cycle counts. Neither command searches raw reads, "
                    + "aligns sequences, builds marker packages or runs the placement engine. P054 reproduction "
                    + "remains pending. See docs/literature/graftm.md."
                    : "";
            case "autodock" -> "upstream-adapter-validated".equals(t.get("project_status"))
                    ? "Use vina p006 --inputs DIR --executable PATH --out NEW for the independent Vina 1.1.2 "
                    + "software check with human TULP3 (O75386, v6) and lithocholic acid (CID 9903) only. "
                    + "The original preparation files and poses were unavailable. Skip if the runtime or inputs "
                    + "are missing. See docs/literature/vina.md."
                    : "";
            case "maxentscan" -> "Use study-stats maxentscan with the original model files for donor and acceptor "
                    + "scores. Check strand and allele orientation. P175 and P206 used VEP. The scores alone cannot "
                    + "classify a variant. See docs/literature/maxentscan.md.";
            case "siri" -> "Use study-stats siri --input samples.tsv --gtf annotations.gtf --length N --anchor N "
                    + "--read P|S --lib unstrand|first|second --out NEW with local STAR BAMs. Check library orientation, "
                    + "read length, raw counts, splice support and the audit. Review intron.PI.txt and the U-only table. "
                    + "Apply study filters and exclusions separately. See docs/literature/siri.md.";
            case "aouprs" -> "Use prs-validation aouprs for single-shot scoring on prepared GRCh38 calls and weights. "
                    + "Check the MT or VDS missing genotype policy, multiallelic calls and coverage before "
                    + "prs-validation calibrate. See docs/literature/aouprs.md.";
            case "zen" -> "Skip ZEN acquisition and processing. R053 used ZEISS ZEN 3.3 with an LSM 980. "
                    + "Users need compatible equipment and their own licensed software.";
            case "review-nis-elements-basic-research" ->
                    "Skip acquisition without the required instrument and software. Offline analysis cannot verify acquisition.";
            default -> "";
        };
        if (!special.isEmpty()) return special;
        return switch (t.get("project_status")) {
            case "missing" -> "Skip this analysis. No validated implementation is recorded.";
            case "needs-project-review" -> "Skip until the reported operation and release have been checked.";
            case "excluded-by-user" -> "Skip this excluded software.";
            case "native-subset-validated" -> "Check the documented Java operation and its supported inputs.";
            case "upstream-adapter-validated" -> "Check the adapter and required runtime. Install only where permitted. "
                    + "Skip this analysis if the runtime is unavailable.";
            case "validated-family-alias" -> OmicsCatalogFamilies.advice(t);
            case "external-annotation" -> "Check access and the reference edition before interpreting an annotation.";
            case "general-runtime" -> "Check the environment required by the analysis.";
            case "study-specific-workflow" -> "Review the study workflow and its prerequisites.";
            case "existing-lookup","existing-export","existing-adapter" ->
                    "Check the existing operation and confirm it covers this use.";
            default -> throw new IllegalArgumentException("Unknown project status for " + t.get("tool_id"));
        };
    }

    /** Match a validated release against whole list items. Scope notes can contain their own lists. */
    static boolean hasRelease(String field, String release) {
        if (field.isBlank()) return false;
        var visible = new StringBuilder();
        int depth = 0;
        for (int i = 0; i < field.length(); i++) {
            char c = field.charAt(i);
            if (c == '(') {
                if (depth++ == 0) visible.append(' '); // Never join tokens across a note.
            } else if (c == ')') {
                if (--depth < 0) return false;
            } else if (depth == 0) visible.append(c);
        }
        if (depth != 0) return false;
        for (String item : SEPARATOR.split(visible))
            if (release.equalsIgnoreCase(item.strip())) return true;
        return false;
    }

    private static boolean select(Map<String,String> opts, CSVRecord p, CSVRecord u, CSVRecord t, CSVRecord v, List<CSVRecord> methods) {
        String paper = opts.get("paper");
        if (paper != null && Stream.of("paper_id","doi","pmid","pmcid").map(p::get)
                .noneMatch(paper::equalsIgnoreCase)) return false;
        if (!opts.getOrDefault("id",t.get("tool_id")).equalsIgnoreCase(t.get("tool_id"))
                || !opts.getOrDefault("tool",t.get("tool")).equalsIgnoreCase(t.get("tool"))
                || !opts.getOrDefault("status",t.get("project_status")).equalsIgnoreCase(t.get("project_status")))
            return false;
        if (opts.containsKey("family") && !OmicsCatalogFamilies.matches(opts.get("family"), t)) return false;
        String edition = opts.get("edition");
        if (edition != null && !edition.equalsIgnoreCase(u.get("version"))
                && (v == null || !edition.equalsIgnoreCase(v.get("version")))) return false;
        String release = opts.get("release");
        if (release != null && !hasRelease(u.get("version"),release)
                && (v == null || !hasRelease(v.get("version"),release))) return false;
        String text = opts.get("search");
        return text == null || OmicsCatalogMethods.contains(methods,text) || Stream.of(p.get("title"),p.get("authors"),p.get("paper_id"),u.get("tool"),
                u.get("tool_id"),u.get("use_summary")).anyMatch(s -> s.toLowerCase(Locale.ROOT).contains(text));
    }

    private static String count(int n, String noun) {
        return n + " " + noun + (n == 1 ? "" : "s");
    }

    private static String evidence(CSVRecord v, String field) {
        return v == null ? "" : v.get(field);
    }

    private static void search(Map<String,String> options, Path dir, Map<String,Object> m, List<String> warnings,
                               PrintStream out) throws Exception {
        Path source = options.containsKey("catalog") ? Path.of(options.get("catalog")) : null;
        String snapshot = options.getOrDefault("snapshot",DEFAULT_SNAPSHOT);
        m.put("catalog",source == null ? "bundled-" + snapshot : "local");
        var opts = new TreeMap<String,String>();
        for (var e : options.entrySet()) {
            if (Set.of("snapshot","catalog","out").contains(e.getKey())) continue;
            String s = e.getValue().strip();
            if (e.getKey().equals("paper")) {
                s = s.replaceFirst("(?i)^(?:https?://(?:dx\\.)?doi\\.org/|doi:\\s*|pmid:\\s*)","");
                require(!s.isBlank(),"Supply a paper identifier");
            }
            if (e.getKey().equals("search")) s = s.toLowerCase(Locale.ROOT);
            opts.put(e.getKey(),s);
        }
        m.put("filters",opts);
        var papers = index(read(source,snapshot,"papers.tsv",PAPER,m),"paper_id");
        var tools = index(read(source,snapshot,"implementation-status.tsv",TOOL,m),"tool_id");
        var uses = read(source,snapshot,"tool-uses.tsv",USE,m);
        var versions = validate(papers,tools,uses,read(source,snapshot,"version-evidence.tsv",VERSION,m));
        var counts = new HashMap<String,Counts>();
        var reviews = new HashMap<String,String>();
        var methods = OmicsCatalogMethods.load(options.get("catalog"),snapshot,papers,uses,m);
        var found = new HashSet<String>();
        int selected = 0, cited = 0, differences = 0;
        String columns = "observation_row " + USE + " supplementary_version supplementary_type supplementary_url"
                + " version_evidence project_status source_publication";
        int routed = 0, methodRows = 0;
        try (var f = output(dir,"observations.tsv",columns.split(" "));
             var details = methods.isEmpty() ? null : output(dir,"methods.tsv",OmicsCatalogMethods.COLUMNS.split(" "));
             var families = output(dir,"families.tsv",OmicsCatalogFamilies.COLUMNS.split(" "))) {
            for (int i = 1; i <= uses.size(); i++) {
                var u = uses.get(i-1);
                String tool = u.get("tool_id"), paper = u.get("paper_id");
                var t = tools.get(tool);
                var v = versions.get(i);
                var matches = OmicsCatalogMethods.select(methods.getOrDefault(i,List.of()), opts.get("method"));
                if (opts.containsKey("method") && matches.isEmpty()) continue;
                if (!select(opts,papers.get(paper),u,t,v,matches)) continue;
                for (var match : matches) {
                    details.printRecord((Object[])match.values());
                    if (match.get("kind").equals("unresolved"))
                        warnings.add("SKIP " + paper + " " + match.get("method") + ". " + match.get("limits"));
                    methodRows++;
                }
                found.add(paper);
                counts.computeIfAbsent(tool,k -> new Counts()).add(u);
                var review = REVIEWED_SKIPS.get(tool);
                if (review != null && review.matches(t,papers.get(paper),u)) reviews.put(tool,review.advice());
                selected++;
                var route = OmicsCatalogFamilies.find(t);
                if (route != null && skipReason(t).isEmpty()) {
                    families.printRecord(i,paper,tool,route.family(),route.command(),route.limits(),
                            route.guide(),route.source());
                    routed++;
                }
                String comparison = "no-supplement";
                if (v != null) {
                    cited++;
                    if (u.get("version").isBlank()) comparison = "supplement-only";
                    else if (u.get("version").equals(v.get("version"))) comparison = "same";
                    else {
                        comparison = "different";
                        differences++;
                    }
                }
                f.printRecord(i,paper,tool,u.get("tool"),u.get("version"),u.get("use_summary"),
                        u.get("evidence_kind"),u.get("evidence_section"),u.get("source_url"),
                        evidence(v,"version"),evidence(v,"evidence_type"),evidence(v,"source_url"),
                        comparison,t.get("project_status"),t.get("source_publication"));
            }
        }
        try (var f = output(dir,"papers.tsv",PAPER.split(" "))) {
            for (String id : papers.keySet()) if (found.contains(id))
                f.printRecord((Object[])papers.get(id).values());
        }
        int pairs = 0;
        var held = new ArrayList<String>();
        var steps = new HashMap<String,String>();
        var identifiers = new TreeSet<String>();
        try (var f = output(dir,"tools.tsv","tool_id","tool","project_status","matching_papers","matching_uses",
                "source_publication","public_source_url","next_step")) {
            for (var t : tools.values()) {
                String id = t.get("tool_id");
                var n = counts.get(id);
                if (n == null) continue;
                String state = t.get("project_status"), publication = t.get("source_publication");
                String advice = n.uses == 1 && reviews.containsKey(id) ? reviews.get(id) : action(t);
                if (!skipReason(t).isEmpty()) {
                    held.add(id);
                    steps.put(id,advice);
                }
                pairs += n.papers.size();
                identifiers.add(id);
                f.printRecord(id,t.get("tool"),state,n.papers.size(),n.uses,publication,
                        t.get("public_source_url"),advice);
                if (counts.size() <= 10)
                    out.println(t.get("tool") + " [" + id + "]  " + state + "  " + advice);
            }
        }
        int hold = held.size();
        held.sort(Comparator.<String>comparingInt(id -> counts.get(id).papers.size())
                .reversed().thenComparing(Comparator.naturalOrder()));
        try (var f = output(dir,"skipped.tsv","tool_id","tool","project_status","skip_reason","matching_papers",
                "matching_uses","paper_ids","next_step")) {
            for (String id : held) {
                var t = tools.get(id);
                var n = counts.get(id);
                f.printRecord(id,t.get("tool"),t.get("project_status"),skipReason(t),n.papers.size(),n.uses,
                        String.join(",",new TreeSet<>(n.papers)),steps.get(id));
            }
        }
        if (selected == 0) warnings.add("No matches. Remove a filter or use --search for a partial name.");
        if (opts.containsKey("tool") && identifiers.size() > 1)
            warnings.add("Multiple IDs share this name. Narrow the search with --id. Matches include "
                    + String.join(", ",identifiers) + ".");
        if (differences > 0) warnings.add(differences + (differences == 1 ? " observation has" : " observations have")
                + " different version strings. "
                + "Check both sources in observations.tsv before choosing a version.");
        if (hold > 0) warnings.add("Skip analyses for " + hold + " unavailable, excluded or unverified "
                + (hold == 1 ? "label" : "labels") + " in the public build. Read skipped.tsv for affected papers, "
                + "reasons and next steps. If installation is unavailable or prohibited, skip that analysis.");
        // Keep the complete next steps in skipped.tsv for broad queries.
        if (hold <= 5) {
            for (String id : held) {
                var t = tools.get(id);
                warnings.add(t.get("tool") + " [" + id + "] " + skipReason(t) + ". " + steps.get(id));
            }
        }
        var totals = new LinkedHashMap<String,Integer>();
        totals.put("papers",found.size());
        totals.put("labels",counts.size());
        totals.put("paper_tool_pairs",pairs);
        totals.put("observations",selected);
        totals.put("supplementary_citations",cited);
        totals.put("different_versions",differences);
        totals.put("skip_labels",hold);
        if (!methods.isEmpty()) {
            m.put("reviewed_method_rows",methodRows);
            if (opts.containsKey("method"))
                warnings.add("Method coverage is partial. See methods.tsv for evidence and limits. "
                        + "Tool versions and implementation status refer to the parent observation. "
                        + "Confirm method-specific versions, inputs and runtime before use.");
        }
        m.put("family_observations",routed);
        m.put("matched",totals);
        try (var f = output(dir,"summary.tsv","metric","value")) {
            for (var e : totals.entrySet()) f.printRecord(e.getKey(),e.getValue());
        }
        out.println(String.join(", ",count(found.size(),"paper"),count(counts.size(),"label"),
                count(pairs,"paper-tool pair"),count(selected,"observation")) + ".");
        if (methodRows > 0)
            out.println("Check methods.tsv for " + count(methodRows,"reviewed method record")
                    + " with study-specific guidance. No method counts as an additional tool label.");
        if (routed > 0)
            out.println("Check families.tsv for shared implementations, commands and limits for "
                    + count(routed,"observation") + ". Verify the study method and required runtime first.");
        out.println("Catalog search only. Check prerequisites in tools.tsv. No study analyses ran.");
    }
}
