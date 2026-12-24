/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.util.Locale;
import java.util.Map;
import org.apache.commons.csv.CSVRecord;

import static java.util.Map.entry;

/** Related paper labels share a command entry point, but retain their own identity and evidence. */
final class OmicsCatalogFamilies {
    private OmicsCatalogFamilies() {}
    static final String COLUMNS = "observation_row paper_id tool_id family_id command_hint scope_limits guide public_source_url";

    record Route(String family, Class<?> implementation, String command, String limits, String guide) {
        String source() {
            return "https://github.com/robbyjo/OmicsMatic/blob/main/src/main/java/"
                    + implementation.getName().replace('.', '/') + ".java";
        }
    }

    private static final Map<String,Route> ROUTES = Map.ofEntries(
            entry("cojo", new Route("gcta", GctaWorkflowCli.class,
                    "gcta-tools cojo --mode select|condition|joint|reciprocal",
                    "Match reference ancestry, alleles and locus. Distinguish stepwise selection from "
                            + "conditioning on specified signals.",
                    "docs/literature/gcta-cojo.md")),
            entry("fastgwa", new Route("gcta", GctaWorkflowCli.class,
                    "gcta-tools --request JSON",
                    "Choose FASTGWA_MLM with sparse GRM or FASTGWA_LINEAR for quantitative traits. Binary traits "
                            + "need FASTGWA_BINARY. Verify P140's stated release before matching the GLMM.",
                    "docs/literature/fastgwa-quantitative.md")),
            entry("review-fastgwa-glmm", new Route("gcta", GctaWorkflowCli.class,
                    "gcta-tools --request JSON",
                    "Use FASTGWA_BINARY with sparse GRM and 0/1 coding. R039 case-control strata differ from the "
                            + "quantitative age analysis.",
                    "docs/vignettes/gcta-tools.md")),
            entry("review-gcta-greml", new Route("gcta", GctaWorkflowCli.class,
                    "gcta-tools --request JSON",
                    "Choose REML. Align the prepared GRM, phenotype and covariates to the intended unrelated "
                            + "roster for R039.",
                    "docs/vignettes/gcta-tools.md")),
            entry("skato", new Route("skat", SkatWorkflowCli.class,
                    "skat-tools --request JSON",
                    "For R SKAT 2.2.5 check SKATO versus optimal.adj, rho, weights and prepared matrices. Verify "
                            + "P246 settings. SAIGE, REMETA and REGENIE aggregation can differ. P090 discusses a "
                            + "comparator.",
                    "docs/literature/ACAT_SKAT_CATALOG_INTEGRATION.md")),
            entry("review-ld-score-regression-method", new Route("ldsc", LdscToolsCli.class,
                    "ldsc-tools calibrate",
                    "Use h2 for heritability and rg for genetic correlation. Verify the original estimator. For "
                            + "R001 check the below-one intercept policy and avoid double correction.",
                    "docs/literature/ldsc-calibration.md")),
            entry("review-ldscore", new Route("ldstore", LdstoreToolsCli.class,
                    "ldstore-tools from-bgen --bgen PANEL.bgen --z REGION.z",
                    "R010 reports LDscore 2.0. The released code computes signed genotype correlations with "
                            + "LDstore 2.0. Align variants.tsv and allele order. BCOR generation remains pending. No LD "
                            + "score regression.",
                    "docs/qctool.md")),
            entry("review-ldpred2-auto", new Route("ldpred", LdPred2WorkflowCli.class,
                    "ldpred2-tools --request request.properties",
                    "Use the original bigsnpr auto model with harmonized LD on supported Linux. The native inf "
                            + "and grid estimators answer different questions.",
                    "docs/literature/LDPRED2_AUTO_SCALE.md")),
            entry("predixcan", new Route("metaxcan", MetaxcanToolsCli.class,
                    "metaxcan-tools --example summary",
                    "For S-PrediXcan supply harmonized GWAS, PredictDB and covariance via --request FILE. R015 "
                            + "and R024 require separate model training or individual prediction steps.",
                    "docs/literature/METAXCAN_WORKFLOWS.md")),
            entry("multixcan", new Route("metaxcan", MetaxcanToolsCli.class,
                    "metaxcan-tools --example summary-joint",
                    "For summary-level joint tests verify tissue-specific inputs, cross-tissue covariance and "
                            + "the P090 cutoff. Check whether the study used individual genotypes.",
                    "docs/literature/METAXCAN_WORKFLOWS.md")),
            entry("review-pc-air", new Route("genesis", GenesisWorkflowToolsCli.class,
                    "genesis-tools pcair --bfile PREFIX --source king",
                    "For R037 and R039 fit unrelated people and project relatives. Check the marker set and "
                            + "sample order. Use a separate original GENESIS request for PC-Relate.",
                    "docs/literature/pcair-native.md")),
            entry("review-pc-relate", new Route("genesis", GenesisWorkflowToolsCli.class,
                    "genesis-tools --request pcrelate.json",
                    "Use the original R GENESIS runtime. Explicitly supply the intended PCs and check sample IDs "
                            + "before estimating PC-adjusted kinship.",
                    "docs/literature/GENESIS_INTEGRATION.md")),
            entry("review-minimac3", new Route("minimac", MinimacToolsCli.class,
                    "minimac-tools --recipe examples/minimac-workflow/impute-min3.json --home HOME",
                    "Use the original Minimac3 executable for imputation. Native minimac-tools result-qc checks "
                            + "existing results for R039 and R040.",
                    "docs/literature/minimac3/README.md")),
            entry("review-storey-method", new Route("review-qvalue", QvalueCli.class,
                    "qvalue estimate",
                    "Use qvalue pi0 for null and alternative fractions or qvalue lfdr for local FDR. Keep "
                            + "complete testing families. P213 gene-interactions uses local FDR < 0.25.",
                    "docs/literature/qvalue-grouped.md")),
            entry("review-genomestudio-plink-input-report", new Route("review-genomestudio", GenomeStudioCli.class,
                    "genomestudio plink-report --report FinalReport.txt",
                    "Convert already called genotypes to PED/MAP. Verify strand and coordinate build. Raw "
                            + "intensity calling and original plug-in 2.1.4 execution remain separate.",
                    "docs/literature/panel-models/GENOMESTUDIO.md")),
            entry("voom", new Route("limma", LimmaWorkflowCli.class,
                    "limma-tools voom --counts TSV",
                    "For independent samples read logcpm.tsv and weights.tsv. P182 blocking and TREAT require "
                            + "separate steps. For P203 check the E matrix before normalization.",
                    "docs/literature/voom-native.md")),
            entry("popscle", new Route("demuxlet", PopscleCli.class,
                    "popscle --method freemuxlet|demuxlet",
                    "P073 uses freemuxlet with --n-donors. P187 and P192 use demuxlet with --genotypes. The "
                            + "singlets operation only filters existing calls.",
                    "docs/popscle.md")),
            entry("subread-suite", new Route("featurecounts", FeatureCountsCli.class,
                    "feature-counts --method count --edition VERSION",
                    "Choose the study edition, counting unit and strand. Use merge for prior tables. P182 RSEM "
                            + "estimates remain separate.",
                    "docs/subread-counts.md")),
            entry("review-harmonypy", new Route("harmony", CellEmbeddingCli.class,
                    "cell-embed --method harmony --engine java",
                    "Use an uncorrected embedding with --metadata and --batch. Java targets harmonypy 0.0.10. "
                            + "The Python engine uses 2.1.0. Verify R008 representation and release.",
                    "docs/literature/harmony-fit.md")),
            entry("review-scanvi", new Route("scvi", ScviToolsCli.class,
                    "scvi-tools --recipe FILE.json",
                    "Use scvi-tools 1.3.0 on supported Linux CPU with SCANVI labels and raw counts. Use TRANSFER "
                            + "for reference and query or QUERY with a trusted saved model.",
                    "docs/literature/SCVI_DEVELOPMENT.md")),
            entry("review-arboreto", new Route("review-grnboost2", GrnBoost2Cli.class,
                    "grnboost2 infer --expression MATRIX --tf-names FILE",
                    "Python Arboreto calculates TF to gene importance. R021 region to gene links require "
                            + "separate accessibility data and SCENIC+ steps.",
                    "docs/grnboost2.md")),
            entry("review-cytotrace", new Route("review-cellrank", CellrankCli.class,
                    "cellrank cytotrace --input CELLS.h5ad",
                    "Check X, raw and Ms layers. R046 uses cytotrace-original for soft transitions with nu=0.5. "
                            + "Scoring, transitions and averaging three pseudotimes are separate operations.",
                    "docs/cytotrace.md")),
            entry("hmmratac", new Route("macs", Macs3Cli.class,
                    "macs3 hmmratac --input FILE",
                    "Use MACS3 3.0.3 with paired fragments. Verify P023 software before choosing between MACS3 "
                            + "and standalone HMMRATAC. Native hmmratac-decode requires a fitted model.",
                    "docs/literature/macs3-hmmratac/ORIGINAL.md"))
    );

    static Route find(CSVRecord tool) {
        if (!"validated-family-alias".equals(tool.get("project_status"))) return null;
        return ROUTES.get(tool.get("tool_id"));
    }

    static boolean matches(String filter, CSVRecord tool) {
        String id = filter.toLowerCase(Locale.ROOT);
        if (id.equalsIgnoreCase(tool.get("tool_id"))) return true;
        Route target = ROUTES.get(id);
        Route actual = find(tool);
        String family = target == null ? id : target.family();
        return family.equalsIgnoreCase(actual == null ? tool.get("tool_id") : actual.family());
    }

    static String advice(CSVRecord tool) {
        Route route = find(tool);
        if (route == null) return "Check the shared implementation and its scope before use.";
        return "See " + route.command() + ". " + route.limits() + " Read " + route.guide()
                + ". Skip if the required runtime or inputs are unavailable.";
    }
}
