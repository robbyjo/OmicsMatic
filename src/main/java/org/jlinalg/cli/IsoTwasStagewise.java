/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Set;
import java.util.stream.IntStream;
import jdistlib.Normal;
import org.jlinalg.settest.Acat091;

/** isoTWAS 1.0.0 p_screen and p_confirm, plus the paper's per-trait FDR procedure. */
final class IsoTwasStagewise {
    private IsoTwasStagewise() {}

    static final String HELP = """
            isotwas stagewise --input ASSOCIATIONS.tsv[.gz] --out NEW_DIR
                [--workflow components|p108-fdr] [--mode P|Z] [--alpha 0.05]
            Supply Gene, Transcript (or Feature), and P (or Z). Input row order is preserved.
            Components reports per-gene ACAT screens and within-gene confirmation at --alpha.
            P108-fdr takes one complete, prefiltered tissue/trait family with unique transcripts
            and nominal P. Supply permute.P for the final study discovery flag. It applies the paper's BH screening, R/G threshold and gene gate.
            See docs/literature/isotwas/STAGEWISE.md for input selection and permutation follow-up.
            """;

    private record Row(String gene, String feature, double p, double permutation) {}
    private record Family(String gene, List<Integer> indices, double[] p, double screen) {}
    private record Output(List<String[]> genes, List<String[]> transcripts) {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            var opts = FollowupSupport.options(args, Set.of("input", "out", "mode", "workflow", "alpha"));
            Path input = Path.of(FollowupSupport.required(opts, "input"));
            String mode = opts.getOrDefault("mode", "P");
            String workflow = opts.getOrDefault("workflow", "components");
            double alpha = FollowupSupport.number(opts, "alpha", 0.05);
            if (!Set.of("P", "Z").contains(mode)) throw new IllegalArgumentException("--mode requires P or Z");
            if (!Set.of("components", "p108-fdr").contains(workflow)) {
                throw new IllegalArgumentException("--workflow requires components or p108-fdr");
            }
            if (alpha < 0 || alpha > 1) throw new IllegalArgumentException("--alpha must be in [0,1]");
            boolean p108 = workflow.equals("p108-fdr");
            if (p108 && (!mode.equals("P") || alpha != 0.05)) {
                throw new IllegalArgumentException("P108 uses nominal P and alpha1=0.05. Use components for other settings.");
            }

            int[] status = {0};
            FollowupSupport.transaction(opts, "isotwas-stagewise", (dest, manifest) -> {
                var warnings = new LinkedHashSet<String>();
                Output result;
                try {
                    var rows = read(input, mode, p108);
                    result = calculate(rows, alpha, p108, warnings);
                } catch (IOException | IllegalArgumentException ex) {
                    String detail = "FAIL2: " + ex.getMessage() + " Check the input table and rerun with a new output directory.";
                    err.println(detail);
                    Files.writeString(dest.resolve("WARNINGS.md"), "# Stagewise analysis failed\n\n" + detail + "\n");
                    manifest.put("analysis_status", "failed");
                    status[0] = 2;
                    return;
                }

                FollowupSupport.table(dest.resolve("genes.tsv"),
                        List.of("Gene", "N.transcripts", "Screen.P", "Screen.P.Adjusted", "Screen.Passed", "Confirmation.Alpha"),
                        result.genes);
                FollowupSupport.table(dest.resolve("transcripts.tsv"),
                        List.of("Gene", "Transcript", "P", "Confirmation.P", "P108.Selected"), result.transcripts);
                if (!warnings.isEmpty()) {
                    Files.writeString(dest.resolve("WARNINGS.md"), "# Original ACAT warnings\n\n" + String.join("\n\n", warnings) + "\n");
                    for (String warning : warnings) err.println("WARNING: " + warning);
                }
                manifest.put("analysis_status", "completed");
                manifest.put("package_version", "1.0.0");
                manifest.put("acat_source_commit", Acat091.SOURCE_COMMIT);
                manifest.put("genes", result.genes.size());
                manifest.put("transcripts", result.transcripts.size());
            });
            if (status[0] == 0) out.println("Wrote gene and transcript results to " + opts.get("out"));
            return status[0];
        } catch (Exception ex) {
            err.println("FAIL2: " + ex.getMessage());
            return 2;
        }
    }

    private static List<Row> read(Path path, String mode, boolean p108) throws IOException {
        var result = new ArrayList<Row>();
        var seen = new HashSet<String>();
        try (var input = new IsoTwasInputs.Rows(path)) {
            int gene = input.index("Gene");
            int feature = input.names.contains("Transcript") ? input.index("Transcript") : input.index("Feature");
            int stat = input.index(mode);
            int permutation = input.names.indexOf("permute.P");
            if (permutation < 0) permutation = input.names.indexOf("Permutation P");
            for (String[] fields; (fields = input.next()) != null;) {
                if (IsoTwasInputs.missing(fields[gene]) || IsoTwasInputs.missing(fields[feature])) {
                    throw new IOException("Missing gene or transcript on line " + input.line);
                }
                if (p108 && !seen.add(fields[feature])) {
                    throw new IOException("Duplicate transcript on line " + input.line + ". Supply one prefiltered P108 tissue/trait.");
                }
                String text = fields[stat];
                double value;
                try {
                    value = switch (text) {
                        case "Inf", "+Inf" -> Double.POSITIVE_INFINITY;
                        case "-Inf" -> Double.NEGATIVE_INFINITY;
                        default -> Double.parseDouble(text);
                    };
                } catch (NumberFormatException ex) {
                    throw new IOException("Missing or invalid " + mode + " on line " + input.line, ex);
                }
                double p = mode.equals("Z") ? 2 * Normal.cumulative(-Math.abs(value), 0, 1, true, false) : value;
                if (!Double.isFinite(p) || p < 0 || p > 1) {
                    throw new IOException("Invalid " + mode + " on line " + input.line + ". Supply a nonmissing Z or P in [0,1].");
                }
                double perm = Double.NaN;
                if (p108 && permutation >= 0) {
                    try {
                        perm = Double.parseDouble(fields[permutation]);
                    } catch (NumberFormatException ex) {
                        throw new IOException("Invalid permutation P on line " + input.line, ex);
                    }
                    if (!Double.isFinite(perm) || perm < 0 || perm > 1) {
                        throw new IOException("Permutation P must be in [0,1] on line " + input.line);
                    }
                }
                result.add(new Row(fields[gene], fields[feature], p, perm));
            }
        }
        if (result.isEmpty()) throw new IOException("Provide at least one transcript");
        return result;
    }

    private static Output calculate(List<Row> rows, double alpha, boolean p108, Set<String> warnings) {
        var byGene = new LinkedHashMap<String, List<Integer>>();
        for (int i = 0; i < rows.size(); i++) {
            byGene.computeIfAbsent(rows.get(i).gene, unused -> new ArrayList<>()).add(i);
        }
        var families = new ArrayList<Family>();
        for (var entry : byGene.entrySet()) {
            var indices = entry.getValue();
            double[] p = indices.stream().mapToDouble(i -> rows.get(i).p).toArray();
            Acat091.Result result;
            try {
                result = Acat091.combine(p);
            } catch (Acat091.Failure error) {
                throw new IllegalArgumentException("ACAT for " + entry.getKey() + ": " + error.getMessage(), error);
            }
            warnings.addAll(result.sourceWarnings());
            var screen = result.columns().get(0);
            if (!screen.admitted()) warnings.add(screen.admissionIssue() + ". Original raw ACAT value retained for " + entry.getKey() + ".");
            families.add(new Family(entry.getKey(), indices, p, screen.rawPValue()));
        }

        double[] q = null;
        double threshold = alpha;
        if (p108) {
            q = adjustFdr(families.stream().mapToDouble(Family::screen).toArray());
            long passing = Arrays.stream(q).filter(v -> v < alpha).count();
            threshold = (passing * alpha) / families.size();
        }
        var genes = new ArrayList<String[]>();
        String[][] transcripts = new String[rows.size()][];
        for (int g = 0; g < families.size(); g++) {
            var f = families.get(g);
            boolean pass = !p108 || q[g] < alpha;
            double[] within = confirm(f.p, threshold);
            genes.add(new String[]{f.gene, Integer.toString(f.p.length), Double.toString(f.screen),
                    p108 ? Double.toString(q[g]) : "NA", p108 ? Boolean.toString(pass) : "NA", Double.toString(threshold)});
            for (int i = 0; i < within.length; i++) {
                int position = f.indices.get(i);
                Row row = rows.get(position);
                transcripts[position] = new String[]{row.gene, row.feature, Double.toString(row.p),
                        Double.toString(pass ? within[i] : 1.0),
                        p108 && !Double.isNaN(row.permutation)
                                ? Boolean.toString(pass && within[i] < threshold && row.permutation < 0.05) : "NA"};
            }
        }
        return new Output(genes, Arrays.asList(transcripts));
    }

    private static Integer[] order(double[] p) {
        Integer[] order = IntStream.range(0, p.length).boxed().toArray(Integer[]::new);
        Arrays.sort(order, Comparator.comparingDouble(i -> p[i]));
        return order;
    }

    /** R p.adjust(method="fdr") computes (n / rank) * p before the reverse cumulative minimum. */
    static double[] adjustFdr(double[] p) {
        double[] q = new double[p.length];
        Integer[] order = order(p);
        double next = 1;
        for (int i = p.length - 1; i >= 0; i--) {
            int index = order[i];
            next = Math.min(next, ((double) p.length / (i + 1)) * p[index]);
            q[index] = next;
        }
        return q;
    }

    /** The original first two multipliers are equal. A singleton's only multiplier is zero. */
    static double[] confirm(double[] p, double alpha) {
        double[] result = new double[p.length];
        Integer[] order = order(p);
        double largest = 0;
        for (int i = 0; i < p.length; i++) {
            int index = order[i];
            int multiplier = i == 0 ? p.length - 1 : p.length - i;
            largest = Math.max(largest, Math.min(1, p[index] * multiplier));
            result[index] = largest > alpha ? 1 : largest;
        }
        return result;
    }
}
