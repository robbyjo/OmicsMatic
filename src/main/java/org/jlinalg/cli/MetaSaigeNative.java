/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import com.google.gson.Gson;
import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.settest.MetaSaigeCct;

/** Native publication-release CCT and gene–phenotype significance scan from released summary tables. */
final class MetaSaigeNative {
    private MetaSaigeNative() {}
    static final String HELP = """
        meta-saige combine-masks (--input FILE [--phenotype ID] | --tables MANIFEST)
          [--mask-p-column COLUMN] --out NEW
        meta-saige scan-results (--input FILE [--phenotype ID] | --tables MANIFEST)
          [--exome-threshold P --phenotypes-tested N] --out NEW
        Manifest columns: phenotype and file, tab-separated. The study used P < 2.5e-6 and P < 2.5e-6/83.
        combine-masks uses the supplied mask values. scan-results reads the reported Cauchy values.
        """;
    private static final List<String> PRODUCTS = List.of("combined.tsv", "significant.tsv", "summary.tsv", "invalid-p-values.tsv");
    private static final Set<String> BASE = Set.of("input", "tables", "phenotype", "out");
    private static final String SUMMARY = "phenotype\tgenes\tcomponent_rows\treported_numeric\tcombined_numeric"
            + "\tno_components\tmissing_mask_p\tinvalid_mask_genes\tinvalid_mask_values\tinvalid_reported\tone_fallback\toverflow\tcompared\tdifferent\texome_hits\tphenome_hits\n";

    private static final class Counts {
        int genes, components, reported, combined, noComponents, missingMask, invalidGenes, invalidMasks, invalidReported, one, overflow, compared, different, exome, phenome;

        String row(String phenotype) {
            return String.join("\t", phenotype, Integer.toString(genes), Integer.toString(components),
                    Integer.toString(reported), Integer.toString(combined), Integer.toString(noComponents),
                    Integer.toString(missingMask), Integer.toString(invalidGenes), Integer.toString(invalidMasks),
                    Integer.toString(invalidReported), Integer.toString(one), Integer.toString(overflow),
                    Integer.toString(compared), Integer.toString(different), Integer.toString(exome), Integer.toString(phenome)) + "\n";
        }
    }

    private static String value(double p) {
        return Double.isNaN(p) ? "NA" : Double.toString(p);
    }

    private static void combine(MetaSaigeTables.Masks masks, String key, Counts counts, BufferedWriter output)
            throws IOException {
        double computed = Double.NaN;
        String status;
        if (masks.values.isEmpty()) {
            status = "no-component-rows";
        } else if (!masks.invalid.isEmpty()) {
            status = "invalid-mask-p";
        } else if (masks.values.containsValue(Double.NaN)) {
            status = "missing-mask-p";
            counts.missingMask++;
        } else {
            var result = MetaSaigeCct.combine(masks.values.values().stream().mapToDouble(Double::doubleValue).toArray());
            computed = result.pValue();
            if (result.overflow()) {
                counts.overflow++;
                status = "source-arithmetic-overflow";
            } else {
                counts.combined++;
                if (result.exactOneFallback()) counts.one++;
                status = result.exactOneFallback() ? "exact-one-fallback" : "computed";
                if (Double.isFinite(masks.reported)) {
                    counts.compared++;
                    double scale = Math.max(computed, masks.reported);
                    if (Math.abs(computed - masks.reported) > 1e-8 * scale + 8 * Math.ulp(scale))
                        counts.different++;
                }
            }
        }
        output.write(key + "\t" + masks.values.size() + "\t" + value(computed) + "\t" + value(masks.reported)
                + "\t" + status + "\n");
    }

    private static void analyze(boolean scan, Map<String,String> options, Path stage, Map<String,Object> manifest,
                                List<String> warnings) throws IOException {
        double exome = FollowupSupport.number(options, "exome-threshold", 2.5e-6);
        if (exome <= 0 || exome > 1) throw new IOException("--exome-threshold must be in (0,1]");
        int n = FollowupSupport.integer(options, "phenotypes-tested", 83, 1, Integer.MAX_VALUE);
        double phenome = exome / n;
        var studies = MetaSaigeTables.studies(options);
        var digests = new LinkedHashMap<String,String>();
        if (options.containsKey("tables"))
            digests.put("manifest", FollowupSupport.hash(Path.of(options.get("tables"))));
        if (scan) {
            manifest.put("strict_exome_threshold", exome);
            manifest.put("strict_phenome_threshold", phenome);
            manifest.put("phenotypes_tested", n);
        }
        long usable = 0, missing = 0, invalidMasks = 0, invalidReported = 0, reportedOnly = 0, divergent = 0, fallback = 0, overflow = 0;
        try (var output = Files.newBufferedWriter(stage.resolve(scan ? "significant.tsv" : "combined.tsv"));
             var summary = Files.newBufferedWriter(stage.resolve("summary.tsv"));
             var invalid = Files.newBufferedWriter(stage.resolve("invalid-p-values.tsv"))) {
            invalid.write("phenotype\tCHR\tGENE\tmask\toriginal_token\n");
            output.write(scan ? "phenotype\tCHR\tGENE\treported_cauchy\texome_wide\tphenome_wide\n"
                    : "phenotype\tCHR\tGENE\tmask_count\tcomputed_cauchy\treported_cauchy\tstatus\n");
            summary.write(SUMMARY);
            for (var study : studies) {
                var genes = MetaSaigeTables.read(study, options.get("mask-p-column"));
                digests.put(study.path().toString(), FollowupSupport.hash(study.path()));
                Counts counts = new Counts();
                counts.genes = genes.size();
                for (var entry : genes.entrySet()) {
                    var gene = entry.getKey();
                    var masks = entry.getValue();
                    String key = study.phenotype() + "\t" + gene.chromosome() + "\t" + gene.name();
                    counts.components += masks.values.size();
                    if (!masks.invalid.isEmpty()) {
                        counts.invalidGenes++;
                        counts.invalidMasks += masks.invalid.size();
                        for (var row : masks.invalid.entrySet())
                            invalid.write(key + "\t" + row.getKey() + "\t" + row.getValue() + "\n");
                    }
                    if (masks.invalidReported != null) {
                        counts.invalidReported++;
                        invalid.write(key + "\tcauchy\t" + masks.invalidReported + "\n");
                    }
                    if (masks.values.isEmpty()) counts.noComponents++;
                    boolean reported = Double.isFinite(masks.reported);
                    if (reported) {
                        counts.reported++;
                        if (scan && masks.values.isEmpty()) reportedOnly++;
                    }
                    if (scan && reported && masks.reported < exome) {
                        counts.exome++;
                        boolean pass = masks.reported < phenome;
                        if (pass) counts.phenome++;
                        output.write(key + "\t" + value(masks.reported) + "\ttrue\t" + pass + "\n");
                    } else if (!scan) {
                        combine(masks, key, counts, output);
                    }
                }
                invalidMasks += counts.invalidMasks;
                invalidReported += counts.invalidReported;
                if (scan) {
                    usable += counts.reported;
                    missing += counts.genes - counts.reported;
                } else {
                    usable += counts.combined;
                    missing += counts.missingMask + counts.noComponents;
                    divergent += counts.different;
                    fallback += counts.one;
                    overflow += counts.overflow;
                }
                summary.write(counts.row(study.phenotype()));
            }
        }
        manifest.put("source_sha256", digests);
        if (invalidMasks == 0 && invalidReported == 0) Files.delete(stage.resolve("invalid-p-values.tsv"));
        if (invalidMasks > 0) warnings.add("Invalid component P values: " + invalidMasks
                + ". Original tokens and identifiers are in invalid-p-values.tsv. "
                + (scan ? "The scan uses the independently reported Cauchy row." : "Affected genes have no computed CCT. Restore valid unadjusted mask values to combine them."));
        if (invalidReported > 0) warnings.add("Invalid reported Cauchy P values: " + invalidReported
                + ". See invalid-p-values.tsv and restore the original valid combined values before using these rows.");
        if (usable == 0) throw new IOException(scan ? "No gene has a numeric reported Cauchy P value; supply the combined rows"
                : "No gene has usable component P values; supply the original mask results");
        if (missing > 0) warnings.add((scan ? "Excluded from the scan because the reported Cauchy P is missing: "
                : "Missing or absent mask P values prevent combination for this many genes: ") + missing
                + ". Restore the original test rows to resolve these entries.");
        if (reportedOnly > 0) warnings.add("Reported Cauchy rows with no component tests: " + reportedOnly
                + ". These numbers were read as deposited. Confirm the underlying tests before interpreting them.");
        if (fallback > 0) warnings.add(fallback + " genes contain a mask P value of exactly one. The original CCT uses the minimum P times the number of masks, capped at one.");
        if (overflow > 0) warnings.add(overflow + " genes overflowed the upstream CCT arithmetic. Their raw source outputs are flagged; omit them from inference.");
        if (divergent > 0) warnings.add(divergent + " recomputed and reported gene P values differ. The v1.0 release can print adjusted mask P values while combining unadjusted values. Use raw mask values with --mask-p-column to reproduce the release combination, or scan-results to query the deposited statistic.");
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        boolean scan = args[0].equals("scan-results");
        var allowed = new java.util.HashSet<>(BASE);
        if (scan) allowed.addAll(List.of("exome-threshold", "phenotypes-tested"));
        else allowed.add("mask-p-column");
        int[] code = {0};
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            FollowupSupport.externalTransaction(options, "meta-saige-" + args[0], (stage, manifest) -> {
                List<String> warnings = new ArrayList<>();
                try {
                    analyze(scan, options, stage, manifest, warnings);
                } catch (NoSuchFileException missing) {
                    code[0] = 3;
                    warnings.add("SKIP3. Missing input " + missing.getFile() + ". Restore that file and rerun with a fresh --out.");
                } catch (Exception invalid) {
                    code[0] = 2;
                    warnings.add("FAIL2. " + invalid.getMessage() + ". Check the input table and command options, then rerun with a fresh --out.");
                }
                if (code[0] != 0) for (String product : PRODUCTS)
                    if (!product.equals("invalid-p-values.tsv")) Files.deleteIfExists(stage.resolve(product));
                String status = code[0] == 3 ? "skipped" : code[0] == 2 ? "failed"
                        : warnings.isEmpty() ? "completed" : "completed-with-warnings";
                manifest.put("analysis_status", status);
                manifest.put("warnings", warnings);
                if (!warnings.isEmpty()) Files.writeString(stage.resolve("WARNINGS.md"), String.join("\n\n", warnings) + "\n");
                Files.writeString(stage.resolve("analysis-status.json"), new Gson().toJson(
                        Map.of("operation", args[0], "exit_code", code[0], "status", status)) + "\n");
            });
            Path destination = Path.of(options.get("out"));
            if (Files.exists(destination.resolve("WARNINGS.md"))) err.print(Files.readString(destination.resolve("WARNINGS.md")));
            if (code[0] == 0) out.println("Wrote Meta-SAIGE " + args[0] + " results to " + destination);
        } catch (Exception error) {
            err.println("FAIL2. " + error.getMessage() + ". See meta-saige --help.");
            return 2;
        }
        return code[0];
    }
}
