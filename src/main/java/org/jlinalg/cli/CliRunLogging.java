/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import java.util.function.ToIntFunction;

/** Run lifecycle for subcommands that do not have a command-specific log. */
final class CliRunLogging {
    private CliRunLogging() { }
    private static final Set<String> COMMANDS = Set.of("flye", "pilon", "centrimo", "gtdbtk", "winnowmap", "maxlfq", "polysolver", "hla-copy", "sequenza", "p042-somatic-qc", "exome-tmb", "abi-sds", "isabl", "art-illumina", "immuannot", "t1k", "jellyfish", "vt-prepare", "rtg-merge", "rtg-eval", "dipcall", "sb-task", "seven-bridges-qc", "dorado", "ccs", "gvcf-sexcheck", "bambi", "read-haps", "bamqc", "svimmer", "ukb-array-index", "ukb-loci", "pandas-tables", "pge-dlpfc", "heca-fgwas", "plink-meta", "plink-clump", "seurat-module", "seurat-groups", "ukb-collapse-meta", "singlem", "sylph", "binchicken", "coverm", "checkm2", "archaeal-rna", "chip-zwart", "hyphy", "ete3", "boruta", "boost-model", "forest-model", "mixed-counts", "factorial", "pca-project", "table-tools", "flow-plots", "study-plot", "model-compare", "perseus", "seqpattern", "fusion-reports", "ls-gkm", "kipoi-veff2", "enformer", "wg-blimp", "omics-catalog", "ampliconsuite", "mutect", "flagger", "mitohpc", "replow", "varscan", "lofreq", "pisces", "srapath", "saffire", "pretext-view", "direct-net", "stare", "good-peaks", "nrsa", "cohort-burden", "clone-tracking", "blood-ensemble", "array-genotyping", "protein-inference", "tumor-origin", "splice-evidence", "heritability-partition", "imputed-panel", "mutpred2-scores", "laddr", "metabolite-masks", "cohort-ranks", "prs-validation", "gencall", "population-diversity", "atlas-diagram", "spin-tracks", "chia-loops", "imc-prepare", "mesmer-masks", "omero-review", "pathway-groups", "cancer-profiles", "nanowell", "xenium-nuclei", "reporter-quant", "gpu-atlas", "tile-projection", "trap-histo", "micro-ct", "snvstory", "snp-polisher", "mucor", "gland-roi", "xenium-view", "causal-fit", "signals", "postcode", "thorin", "camel", "spot-tracker", "corneto", "sitka", "adiposoft", "fish-quant", "vasometrics", "sfaira", "tissuetag", "duonovo", "ngchm", "moscot", "microaligner", "opencomet", "diana", "py-monocle", "pyarrow", "tidyverse", "shapmat", "discodivas", "figr", "archmap", "influential", "multivi", "scimilarity", "tosica", "scpoli", "cellharmony", "giotto", "neuronchat", "mocha", "ieugwasr", "plinkbinr", "speaqeasy", "recount", "snapseed", "spatialdata", "ricopili", "go-elite", "scamp", "pertpy", "telseq", "cellsnp", "svrare", "sigprofiler", "gwas-to-genes", "poibm", "mutation-cutoff", "graph-tables", "saintq", "protein-groups", "variant-maps", "mastr", "snptracker", "scimap", "cell-neighborhood", "hmmcopy", "cellhint", "forceatlas2", "strtree", "ditto-seq", "muon", "snp2cell", "pumice", "incommon", "pyclone-vi", "coco-conditional", "seriation", "mofa", "rrscale", "genwin", "bone-enrichment", "lipid-heatmap", "gut-plots", "nebula", "atlas-neighbors", "bretigea", "rsqlite", "mapit", "ukbtools", "rbcor", "otargen", "pgrm", "gwas-liftover", "rrho", "boostrfe", "scent", "doubletdetection", "cnmf", "drc", "tcgabiolinks", "ggbeeswarm", "emptydropmultiome", "annoy", "amulet", "altanalyze", "phenograph", "liana-plus", "genes2genes", "selectsim", "bayesprism", "optbinning", "scautoqc", "scib", "atlas-cells", "cotwas", "genopred", "snipar", "sbayess", "epixcan", "h2gene", "sparse-reml", "pics", "gwasrapidd", "qctool", "consensusclusterplus", "gem-gwas", "prsmix", "plsrglm", "brainxcan", "hornet-remap", "tskibd", "treemix", "tassel", "selscan", "psmc", "phylip", "bedops", "ape", "xpclr", "hornet", "megaprs", "mrlocus", "mr-link-2", "gpu-coloc", "pascal", "macs-iq-view", "vistoseg", "vcffilter", "xena", "semopy", "scikit-allel", "scater", "pesca", "oncoscore", "msprime", "metasoft", "ldblockshow", "lcmlkin", "hapgen2", "hapcon", "gepia2", "geomxtools", "genorm", "gaston", "dropest", "demultiplex2", "poplddecay", "msmc", "macsiqview", "deepvariant", "rmpfr", "robust-eqtl", "growth-models", "gentrain", "zcall", "isafe", "ggdist", "ccplotr", "steinbock", "r-stats", "geneoverlap", "drug2cell", "harmony-pytorch", "scib-metrics", "milopy", "bbknn", "decoupler", "nucfreq", "shortread", "pmdtools", "artms", "ld-db", "mr-instruments", "mr-linked", "clump",
        "mr-xwas", "mr-estimate", "mr-mvmr", "mr-multivariate", "coloc-clpp", "grnboost2", "glnexus", "anndata", "pegasus", "imaris", "matlab", "ldlink", "ldlinkr", "cbioportal", "macs2", "genomestudio", "glmnet", "logistf", "hyprcoloc", "locuszoom", "ukbnmr", "ampliconclassifier", "cellpose", "freebayes", "genabel", "haploview", "david", "ccgwas", "oncokb", "phm", "peacok", "emmax", "iranges", "verifybamid", "verifybamid2", "study-stats", "metafor", "shaprs", "r2redux", "poolr", "rapidopgs", "smtpred", "openmx", "score-trend", "chemstation", "burden-table", "linemodels", "genesis-m2", "qqman", "loo", "idep", "qvalue", "pheatmap", "complexheatmap", "mast", "lme4", "opencv-image", "ome-correction", "matlab-morphology", "pracma", "roimatchpub", "matlab-synapses", "bgenix", "impute5", "michigan-imputation", "shapeit4", "topmed-imputation", "vcftools", "r-survival", "multcomp", "matplotlib", "cellrank",
        "beta-regression", "penalized-regression",
        "statsmodels", "numpy", "scipy-stats", "sklearn", "rphenograph", "sysvi", "clumpp", "sprinter", "spyrrow", "ldsc", "twas", "pwas", "genomic-factor", "score-train", "score-apply",
        "conditional-score", "censored-regression", "ordinal-regression", "rare-events-logit", "survey-regression");

    static boolean accepts(String command) { return COMMANDS.contains(command); }

    static int run(String[] arguments, PrintStream error, ToIntFunction<String[]> action) {
        List<String> args = new ArrayList<>();
        Path explicitLog = null, output = null;
        boolean disabled = false, overwrite = false;
        try {
            if ((arguments[0].equals("ldlinkr") || arguments[0].equals("ldlink")) && Arrays.stream(arguments)
                    .anyMatch(arg -> arg.equals("--token") || arg.startsWith("--token=")))
                throw new IllegalArgumentException("Set LDLINK_TOKEN in the process environment; remove the token option");
            boolean packageVersion = arguments.length > 1 && arguments[0].equals("r2redux")
                    && arguments[1].equals("original");
            if (Arrays.stream(arguments).anyMatch(a -> a.equals("--help") || a.equals("-h")
                    || (!packageVersion && a.equals("--version")))
                    || arguments.length == 2 && arguments[1].equals("help"))
                return action.applyAsInt(arguments);
            for (int i = 0; i < arguments.length; i++) {
                String arg = arguments[i];
                if (arg.equals("--no-log")) { disabled = true; continue; }
                if (arg.equals("--log")) {
                    if (explicitLog != null || i+1 == arguments.length || arguments[i+1].startsWith("--"))
                        throw new IllegalArgumentException("--log requires one file path");
                    explicitLog = Path.of(arguments[++i]); continue;
                }
                args.add(arg);
                if (arg.equals("--overwrite")) overwrite = true;
                if ((arg.equals("--out") || arg.equals("--output")) && i+1 < arguments.length
                        && !arguments[i+1].startsWith("--")) output = Path.of(arguments[i+1]);
            }
            String[] forwarded = args.toArray(String[]::new);
            if (disabled) {
                if (explicitLog != null) throw new IllegalArgumentException("--log and --no-log cannot be combined");
                return action.applyAsInt(forwarded);
            }
            Path log = explicitLog != null ? explicitLog : output != null ? Path.of(output + ".log")
                : Path.of("logs", "jlinalg-" + arguments[0] + "-" + java.time.Instant.now().toEpochMilli()
                    + "-" + UUID.randomUUID() + ".log");
            // Never append timing data to an input or another requested output,
            // including aliases, even when the command allows --overwrite.
            for (String value : forwarded) {
                if (value.startsWith("--")) continue;
                Path candidate;
                try { candidate = Path.of(value); }
                catch (InvalidPathException ignored) { continue; }
                if (log.toAbsolutePath().normalize().equals(candidate.toAbsolutePath().normalize())
                        || Files.exists(log) && Files.exists(candidate) && Files.isSameFile(log,candidate))
                    throw new IllegalArgumentException("log path aliases a command input/output: " + log);
            }
            if (!overwrite) PipelinePaths.requireFreshOutputs(log);
            try (RunLog journal = RunLog.openPlain(log, overwrite)) {
                journal.info("command=" + String.join(" ", forwarded));
                journal.info("version=" + JLinAlgCli.version());
                // Keep log-location notices out of machine-readable stdout.
                error.println("Log: " + log.toAbsolutePath());
                int status = action.applyAsInt(forwarded);
                journal.info("exit_code=" + status);
                journal.complete(status == 0 ? "complete" : "failed");
                return status;
            }
        } catch (IOException | RuntimeException failure) {
            error.println("jlinalg: " + failure.getMessage());
            return 2;
        }
    }
}
