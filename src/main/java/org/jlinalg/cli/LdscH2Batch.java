/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.cli.AnalysisFileSupport.Pin;
import org.jlinalg.xwas.LdscHeritability;
import static org.jlinalg.cli.VariantScoreAnalysis.output;
import static org.jlinalg.cli.FollowupSupport.*;

/** Fit each univariate model on its own SNP intersection with the same unpartitioned LD panel. */
final class LdscH2Batch {
    private LdscH2Batch() {}
    static final String HELP = """
            ldsc-tools h2-batch --traits TRAITS.tsv --reference LD.tsv --m M --out NEW
              [--n-blocks 200] [--intercept-h2 free|NUMBER] [--two-step 30|off]
              [--chisq-max MAX] [--audit-variants yes|no] [--n-factors FILE]
            Native single-trait fits. List header: trait file [sample_prevalence population_prevalence].
            Use tabs and relative or absolute file paths. Use NA NA for observed scale. Each munged
            file needs SNP Z N. Joined reference header: CHR SNP BP L2 W_L2 in genomic order.
            For original scores replace --reference and --m with --ref-ld PREFIX --w-ld PREFIX
            or --ref-ld-chr PREFIX --w-ld-chr PREFIX (all 22 autosomes, @ or append number).
            Default M uses .l2.M_5_50. Use --not-m-5-50 true for .l2.M or --m to override.
            Free intercept uses two steps by default. A fixed intercept needs a single step.
            Optional --n-factors uses TSV header trait n_factor with one positive multiplier per
            trait. Apply only to unadjusted N. Check sample-sizes.tsv. Z and filters stay unchanged.
            Read traits.tsv and WARNINGS.md. Only OK fits enter estimates.tsv. SKIP3 restore
            missing files. FAIL2 correct inputs or model settings. Retry in a new directory.
            See docs/literature/ldsc-h2-batch.md.
            """;
    private static final Set<String> OPTIONS = Set.of("traits", "reference", "m", "out", "ref-ld",
            "ref-ld-chr", "w-ld", "w-ld-chr", "not-m-5-50", "n-blocks", "intercept-h2", "two-step",
            "chisq-max", "audit-variants", "n-factors");

    record Model(int blocks, Double intercept, Double step, Double max, boolean audit) {
        static Model parse(Map<String,String> o) throws IOException {
            Double intercept = LdscBatchPlan.intercept(o.getOrDefault("intercept-h2", "free"));
            String choice = o.getOrDefault("two-step", intercept == null ? "30" : "off");
            Double step = choice.equals("off") ? null : LdscBatchPlan.positive(choice, "two-step");
            if (step != null && intercept != null)
                throw new IOException("Remove --two-step or set it to off for a fixed intercept");
            Double max = o.containsKey("chisq-max") ? LdscBatchPlan.positive(o.get("chisq-max"), "chisq-max") : null;
            String audit = o.getOrDefault("audit-variants", "no");
            if (!Set.of("yes", "no").contains(audit)) throw new IOException("Use --audit-variants yes or no");
            if (o.containsKey("m") && o.containsKey("not-m-5-50"))
                throw new IOException("Use --m or --not-m-5-50 separately");
            return new Model(integer(o, "n-blocks", 200, 2, LdscHeritability.MAXIMUM_BLOCKS),
                    intercept, step, max, audit.equals("yes"));
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        return execute(args, out, err, "h2-batch", HELP, OPTIONS, (dir, opts, meta, warnings) -> {
            var result = analyse(dir, opts, meta, warnings);
            return new Counts(result.ok, result.skipped, result.failed);
        });
    }

    record Counts(int ok, int skipped, int failed) {}
    @FunctionalInterface
    interface Runner {
        Counts run(Path dir, Map<String,String> opts, Map<String,Object> meta, List<String> warnings)
                throws IOException;
    }

    static int execute(String[] args, PrintStream out, PrintStream err, String name,
                       String help, Set<String> keys, Runner runner) {
        args = Arrays.stream(args).filter(s -> !s.equals("--no-config") && !s.equals("--no-log"))
                .toArray(String[]::new);
        if (args.length == 0 || args.length == 1 && Set.of("-h","--help").contains(args[0])) {
            out.print(help);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] exit = {0};
        try {
            var opts = options(args, keys);
            externalTransaction(opts, "ldsc-tools " + name, (root, manifest) -> {
                Path dir = Files.createDirectory(root.resolve("work"));
                Counts result = null;
                try {
                    result = runner.run(dir, opts, manifest, warnings);
                    exit[0] = result.failed > 0 ? 2 : result.skipped > 0 ? 3 : 0;
                } catch (IOException | IllegalArgumentException | ArithmeticException ex) {
                    exit[0] = missing(ex) ? 3 : 2;
                    warnings.add("No batch results admitted. " + message(ex));
                }
                if (result != null) {
                    try (var files = Files.list(dir)) {
                        for (Path p : files.toList()) Files.move(p, root.resolve(p.getFileName()));
                    }
                }
                removeTree(dir);
                int ok = result == null ? 0 : result.ok;
                String state = exit[0] == 0 ? "completed" : ok > 0 ? "partial" : exit[0] == 3 ? "skipped" : "failed";
                if (exit[0] == 3 || result != null && result.skipped > 0)
                    warnings.add(0, "SKIP3. Restore missing files and read access, then retry in a new directory.");
                if (exit[0] == 2)
                    warnings.add(0, "FAIL2. Check the named inputs, LD panel, block count and model, then retry in a new directory.");
                manifest.put("analysis_status", state);
                manifest.put("admitted_traits", ok);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + state + "\",\"exit_code\":" + exit[0] + ",\"admitted_traits\":" + ok
                                + ",\"skipped_traits\":" + (result == null ? 0 : result.skipped)
                                + ",\"failed_traits\":" + (result == null ? 0 : result.failed) + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# LDSC heritability — " + state + "\n\n"
                        + String.join("\n\n", warnings) + "\n");
            });
            warnings.stream().limit(10).forEach(err::println);
            if (warnings.size() > 10) err.println("Review all notices in WARNINGS.md.");
            out.println("LDSC " + name + " " + opts.get("out") + ". Check analysis-status.json before using estimates.");
            return exit[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + message(ex) + ". Check ldsc-tools " + name + " --help and use a new output directory.");
            return 2;
        }
    }

    static boolean missing(Exception ex) {
        return ex instanceof VariantScoreAnalysis.Unavailable || ex instanceof NoSuchFileException
                || ex instanceof AccessDeniedException;
    }

    static String message(Exception ex) {
        return Objects.toString(ex.getMessage(), ex.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]", " ");
    }

    // A typo in the factor table must never cause a silent unadjusted fit.
    private static Map<String,Double> readFactors(Path file, Set<String> traits) throws IOException {
        var result = new HashMap<String,Double>();
        try (var reader = textReader(file)) {
            if (!"trait\tn_factor".equals(reader.readLine()))
                throw new IOException("Use the tab-separated header trait and n_factor in --n-factors");
            String line;
            int number = 1;
            while ((line = reader.readLine()) != null) {
                number++;
                String[] fields = line.split("\t", -1);
                if (fields.length != 2 || !traits.contains(fields[0]))
                    throw new IOException("Supply one listed trait and n_factor on line " + number + " of --n-factors");
                double factor = LdscBatchPlan.positive(fields[1], "n_factor for " + fields[0]);
                if (result.putIfAbsent(fields[0], factor) != null)
                    throw new IOException("Repeated trait in --n-factors at " + fields[0]);
            }
        }
        for (String id : traits)
            if (!result.containsKey(id))
                throw new IOException("Missing n_factor for " + id + ". Supply an explicit 1 to keep N unchanged");
        return result;
    }

    private static LdscH2Report analyse(Path dir, Map<String,String> opts, Map<String,Object> meta,
                                        List<String> warnings) throws IOException {
        var model = Model.parse(opts);
        var list = AnalysisFileSupport.input(opts, "traits");
        var prevalence = new LinkedHashMap<String,List<String>>();
        var traits = LdscBatchPlan.readTraits(list.path(), prevalence);
        Pin factorFile = opts.containsKey("n-factors") ? AnalysisFileSupport.input(opts, "n-factors") : null;
        Map<String,Double> factors = factorFile == null ? Map.of() : readFactors(factorFile.path(), traits.keySet());
        var reference = LdscH2Reference.read(opts);
        var pins = new ArrayList<>(reference.pins());
        pins.add(list);
        if (factorFile != null) {
            pins.add(factorFile);
            meta.put("sample_size_rule", "effective N = input N * n_factor per retained SNP");
            warnings.add("Check sample-sizes.tsv. The supplied n_factor multiplies each retained N before fitting. "
                    + "Do not adjust N twice or use lambda_gc as the multiplier. Z and SNP filters are unchanged. "
                    + "Standard errors treat the factors as fixed.");
        }
        meta.put("reference_variants_m", reference.m());
        meta.put("reference_rows_without_weights", reference.referenceOnly());
        meta.put("weights_without_reference", reference.weightsOnly());
        meta.put("joint_reference_rows", reference.panel().snps().length);
        meta.put("effective_two_step", model.step() == null ? "off" : model.step());
        meta.put("intercept", model.intercept() == null ? "free" : model.intercept());
        warnings.add("Use only OK traits in estimates.tsv. Check SNP coverage, LD ancestry, M and sample sizes. "
                + "Each trait uses its own intersection. Z is squared without allele filtering.");
        if (reference.referenceOnly() + reference.weightsOnly() > 0)
            warnings.add("LD panels differ. Reference only=" + reference.referenceOnly() + ", weights only="
                    + reference.weightsOnly() + ". Verify these exclusions.");
        if (model.intercept() != null)
            warnings.add("Fixed intercept. Verify the assumption before reporting results. Ratio and intercept SE are NA.");
        LdscH2Report result;
        try (var status = output(dir, "traits.tsv", "trait", "status", "retained", "outside_panel",
                        "missing_trait", "chisq_filtered", "step1_rows", "blocks", "reason");
             var estimates = output(dir, "estimates.tsv", "trait", "observed_h2", "observed_se",
                        "intercept", "intercept_se", "mean_chisq", "lambda_gc", "ratio", "ratio_se",
                        "h2", "se", "scale", "factor", "mean_n", "reference_m", "coefficient", "coefficient_se");
             var deletes = output(dir, "deletes.tsv", "trait", "block", "start", "end", "h2", "intercept");
             var sizes = factorFile == null ? null : output(dir, "sample-sizes.tsv", "trait", "retained",
                        "n_factor", "mean_input_n", "mean_effective_n");
             var variants = model.audit() ? output(dir, "variants.tsv", "trait", "snp", "status", "chisq", "stage1") : null) {
            result = new LdscH2Report(status, estimates, deletes, variants, warnings);
            for (var entry : traits.entrySet()) {
                String id = entry.getKey();
                LdscBatchTables.Trait values;
                try {
                    var pin = Pin.read(entry.getValue());
                    pins.add(pin);
                    values = LdscBatchTables.trait(pin.path(), reference.panel(), false);
                    pin.check();
                } catch (IOException | IllegalArgumentException ex) {
                    result.reject(id, missing(ex), message(ex));
                    continue;
                }
                // A write error invalidates the entire staged report, not just one trait.
                result.fit(id, values, reference, model, prevalence.get(id),
                        factorFile == null ? 1.0 : factors.get(id), sizes);
            }
        }
        var hashes = new LinkedHashMap<String,String>();
        for (Pin pin : pins) {
            pin.check();
            hashes.put(pin.path().toString(), pin.sha256());
        }
        meta.put("input_sha256", hashes);
        return result;
    }
}
