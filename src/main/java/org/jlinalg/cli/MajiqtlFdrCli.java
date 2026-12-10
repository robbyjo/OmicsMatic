/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.ScdrsScores;

import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Across-gene BH correction for the original, headerless MAJIQTL sGene output. */
final class MajiqtlFdrCli {
    private MajiqtlFdrCli() {}

    private static final List<String> COLUMNS = List.of("unweighted", "lambda_0", "lambda_0.25",
            "lambda_0.5", "lambda_0.75", "lambda_1", "lambda_1.5", "lambda_2", "lambda_2.5",
            "lambda_3", "lambda_3.5", "lambda_4", "lambda_4.5", "lambda_5", "lambda_7.5", "lambda_10");
    private static final String HELP = """
            majiqtl sgene-fdr --input FILE --out NEW [--format original|weighted-test] [--fdr 0.05] [--duplicate-genes error|rows]
            Read original 24-field sGene shards or the adapter’s combined genes.tsv, plain or gzipped.
            Alternatively select --format weighted-test for the native genes.tsv and its observed lambda grid.
            Apply Benjamini-Hochberg separately to each gene P-value column.
            By default every gene must occur once. With rows, keep repeated IDs as separate tests.
            adjusted.tsv preserves every source row and P value. summary.tsv reports counts for
            every column and all weighted choices maximizing the number of distinct significant genes.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help", "-h", "help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("input", "out", "format", "fdr", "duplicate-genes"));
            return VariantScoreAnalysis.execute("majiqtl", "sgene-fdr", options, out, err,
                    (dir, manifest, warnings) -> analyze(options, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See majiqtl sgene-fdr --help.");
            return 2;
        }
    }

    private record Row(String gene, String metadata, double[] values) {}
    private record Panel(List<Row> rows, List<String> columns) {}
    private record ColumnResult(double[] q, int tested, int significant, int distinct) {}

    private static void analyze(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        String duplicates = opts.getOrDefault("duplicate-genes", "error");
        if (!Set.of("error", "rows").contains(duplicates))
            throw new IllegalArgumentException("Choose --duplicate-genes error or rows");
        double cutoff = probability(opts.getOrDefault("fdr", "0.05"), "--fdr", false);
        Path path = Path.of(FollowupSupport.required(opts, "input"));
        if (!Files.isRegularFile(path))
            throw new VariantScoreAnalysis.Unavailable("Supply the original MAJIQTL gene summary with --input");
        String inputHash = FollowupSupport.hash(path);
        Set<String> genes = new HashSet<>();
        String format = opts.getOrDefault("format","original");
        Panel panel = switch (format) {
            case "original" -> new Panel(read(path, genes, duplicates), COLUMNS);
            case "weighted-test" -> readWeighted(path, genes);
            default -> throw new IllegalArgumentException("Choose --format original or weighted-test");
        };
        var rows = panel.rows;
        var columns = panel.columns;
        if (!inputHash.equals(FollowupSupport.hash(path)))
            throw new IllegalArgumentException("Input changed while reading. Retry with a stable gene summary");
        if (rows.size() != genes.size())
            warnings.add("Repeated gene IDs were retained as separate hypotheses. Row-level FDR uses every input row. "
                    + "Use one prespecified result per gene for gene-level FDR.");
        List<ColumnResult> results = new ArrayList<>();
        for (int col = 0; col < columns.size(); col++) results.add(adjust(rows, col, cutoff));
        int weightedStart = format.equals("original") ? 1 : 0;
        int maxGenes = results.subList(weightedStart, results.size()).stream().filter(c -> c.tested > 0)
                .mapToInt(ColumnResult::distinct).max().orElse(-1);
        try (var adjusted = Files.newBufferedWriter(dir.resolve("adjusted.tsv"));
             var summary = Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            adjusted.write("input_row\tgene\tchrom\tstart\tend\tstrand\tlead_p\tlead_junction\tlead_variant"
                    + "\tcolumn\traw_p\tbh_q\tsignificant\n");
            summary.write("column\ttested_rows\tmissing_rows\tsignificant_rows\tdistinct_significant_genes\tco_optimal\n");
            for (int col = 0; col < columns.size(); col++) {
                ColumnResult result = results.get(col);
                for (int i = 0; i < rows.size(); i++) {
                    Row row = rows.get(i);
                    double raw = row.values[col];
                    double q = result.q[i];
                    adjusted.write((i+1) + "\t" + row.metadata + "\t" + columns.get(col) + "\t"
                            + display(raw) + "\t" + display(q) + "\t"
                            + (Double.isNaN(q) ? "NA" : Boolean.toString(q <= cutoff)) + "\n");
                }
                boolean optimal = col >= weightedStart && result.tested > 0 && result.distinct == maxGenes;
                summary.write(columns.get(col) + "\t" + result.tested + "\t" + (rows.size() - result.tested)
                        + "\t" + result.significant + "\t" + result.distinct + "\t" + optimal + "\n");
            }
        }
        if (results.stream().anyMatch(c -> c.tested < rows.size()))
            warnings.add("Missing gene P values have NA adjusted values and are omitted within their column. "
                    + "Compare tested_rows before interpreting the discovery counts.");
        manifest.put("input_sha256", inputHash);
        manifest.put("format",format);
        manifest.put("input_rows", rows.size());
        manifest.put("distinct_genes", genes.size());
        manifest.put("duplicate_genes", duplicates);
        manifest.put("fdr_cutoff", cutoff);
        manifest.put("selection", "All weighted columns maximizing distinct genes at BH q <= cutoff");
    }

    private static List<Row> read(Path path, Set<String> genes, String duplicates) throws Exception {
        List<Row> rows = new ArrayList<>();
        try (var reader = FollowupSupport.textReader(path)) {
            String combinedHeader = "gene\tchrom\tstart\tend\tstrand\tlead_p\tjunction_id\tvariant_id\tunweighted_p\t"
                    + String.join("\t",COLUMNS.subList(1,COLUMNS.size()));
            String line;
            int lineNumber = 0;
            while ((line = reader.readLine()) != null) {
                lineNumber++;
                if (line.isBlank() || (lineNumber == 1 && line.equals(combinedHeader))) continue;
                String[] fields = line.strip().split("\\s+");
                String location = "line " + lineNumber;
                if (fields.length != 8 + COLUMNS.size())
                    throw new IllegalArgumentException("Expected 8 lead fields and 16 gene P values at " + location);
                if (!genes.add(fields[0]) && duplicates.equals("error"))
                    throw new IllegalArgumentException("Repeated gene " + fields[0] + " at " + location
                            + ". Supply one prespecified row per gene or use --duplicate-genes rows for a row-level analysis");
                probability(fields[5], location + " lead SNP", true);
                double[] values = new double[COLUMNS.size()];
                for (int i = 0; i < values.length; i++)
                    values[i] = probability(fields[8+i], location + " " + COLUMNS.get(i), true);
                rows.add(new Row(fields[0], String.join("\t", java.util.Arrays.copyOf(fields, 8)), values));
            }
        }
        if (rows.isEmpty()) throw new IllegalArgumentException("The gene summary contains no rows");
        return rows;
    }

    private record WeightedRow(String metadata, Map<Double,Double> p) {}

    private static Panel readWeighted(Path path, Set<String> genes) throws Exception {
        var weights = new java.util.TreeSet<Double>();
        var byGene = new java.util.LinkedHashMap<String,WeightedRow>();
        try (var reader = FollowupSupport.textReader(path)) {
            String expected = "gene\tlambda\tvariants\tjunctions\tnull_draws\tlead_variant\tlead_junction"
                    + "\tlead_nominal_p\tmaxT_quantile\tscale\tcalibration_volume\tobserved_max_margin"
                    + "\texceedances\tsgene_p\tstatus";
            if (!expected.equals(reader.readLine()))
                throw new IllegalArgumentException("Expected the header from majiqtl weighted-test genes.tsv");
            String line;
            int number = 1;
            while ((line = reader.readLine()) != null) {
                number++;
                String[] a = line.split("\t",-1);
                if (a.length != 15 || a[0].isBlank() || a[5].isBlank() || a[6].isBlank())
                    throw new IllegalArgumentException("Incomplete weighted-test result at line " + number);
                double lambda = Double.parseDouble(a[1]);
                if (!Double.isFinite(lambda) || lambda < 0)
                    throw new IllegalArgumentException("Invalid lambda at line " + number);
                if (lambda == 0) lambda = 0.0;
                double leadP = probability(a[7],"lead P at line " + number,true);
                double p = probability(a[13],"sGene P at line " + number,true);
                String metadata = String.join("\t",a[0],"NA","NA","NA","NA",display(leadP),a[6],a[5]);
                WeightedRow gene = byGene.computeIfAbsent(a[0], key -> new WeightedRow(metadata,new java.util.HashMap<>()));
                if (!gene.metadata.equals(metadata))
                    throw new IllegalArgumentException("Conflicting nominal lead for gene " + a[0] + " at line " + number);
                if (gene.p.putIfAbsent(lambda,p) != null)
                    throw new IllegalArgumentException("Repeated gene/lambda pair at line " + number);
                weights.add(lambda);
            }
        }
        if (byGene.isEmpty()) throw new IllegalArgumentException("No weighted-test results");
        var grid = List.copyOf(weights);
        var labels = grid.stream().map(v -> "lambda_" +
                java.math.BigDecimal.valueOf(v).stripTrailingZeros().toPlainString()).toList();
        List<Row> rows = new ArrayList<>();
        byGene.forEach((id, gene) -> {
            double[] values = grid.stream().mapToDouble(v -> gene.p.getOrDefault(v,Double.NaN)).toArray();
            rows.add(new Row(id,gene.metadata,values));
        });
        genes.addAll(byGene.keySet());
        return new Panel(rows,labels);
    }

    private static ColumnResult adjust(List<Row> rows, int col, double cutoff) {
        double[] raw = rows.stream().mapToDouble(r -> r.values[col]).filter(Double::isFinite).toArray();
        double[] corrected = raw.length == 0 ? new double[0] : ScdrsScores.benjaminiHochberg(raw);
        double[] q = new double[rows.size()];
        Set<String> significantGenes = new HashSet<>();
        int cursor = 0;
        int count = 0;
        for (int i = 0; i < rows.size(); i++) {
            Row row = rows.get(i);
            q[i] = Double.isNaN(row.values[col]) ? Double.NaN : corrected[cursor++];
            if (q[i] <= cutoff) {
                significantGenes.add(row.gene);
                count++;
            }
        }
        return new ColumnResult(q, raw.length, count, significantGenes.size());
    }

    private static double probability(String text, String where, boolean allowMissing) {
        if (allowMissing && (text.equalsIgnoreCase("NA") || text.equalsIgnoreCase("NaN"))) return Double.NaN;
        try {
            double value = Double.parseDouble(text);
            if (Double.isFinite(value) && value >= 0 && value <= 1) return value;
        } catch (NumberFormatException ignored) {
            // Include the offending source location below.
        }
        throw new IllegalArgumentException("Expected a probability in [0,1] at " + where + ", found " + text);
    }

    private static String display(double p) {
        return Double.isNaN(p) ? "NA" : Double.toString(p);
    }
}
