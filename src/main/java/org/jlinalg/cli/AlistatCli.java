/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.file.*;
import java.util.*;

/** Native Alistat reports for existing matrices, plus an across-family summary. */
public final class AlistatCli {
    private AlistatCli() {}
    static final String HELP = """
            alistat summarize (--input aligned.afa[.gz] | --manifest families.tsv[.gz])
                              [--pairs yes|no] --out NEW
            alistat aggregate --input summary.tsv[.gz] [--column average_identity_pct] --out NEW
            Each manifest row has family and input. Paths are relative to the manifest.
            Provide rectangular aligned FASTA with distinct first-field identifiers.
            Calculate full SQUID 1.9g identities. Optional pair output can be very large.
            Aggregate gives each reported family percentage equal weight.
            Read WARNINGS.md. NO_RESULT means no pair or no reported percentage.
            SKIP3 restore the indicated input. FAIL2 correct the file or options.
            Retry in a new directory. See docs/literature/alistat.md.
            """;
    private static final Set<String> MODES = Set.of("summarize","aggregate");

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && MODES.contains(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            if (!MODES.contains(args[0])) throw new IllegalArgumentException("Choose summarize or aggregate");
            boolean aggregate = args[0].equals("aggregate");
            var options = FollowupSupport.options(Arrays.copyOfRange(args,1,args.length), aggregate
                    ? Set.of("input","column","out") : Set.of("input","manifest","pairs","out"));
            FollowupSupport.externalTransaction(options,"alistat "+args[0],(root,manifest) -> {
                Path pending = Files.createDirectory(root.resolve("work"));
                String status;
                long count = 0;
                try {
                    if (options.containsKey("input") == options.containsKey("manifest"))
                        throw new IOException("Choose exactly one input source");
                    boolean batch = options.containsKey("manifest");
                    var main = AnalysisFileSupport.input(options, batch ? "manifest" : "input");
                    long result;
                    if (aggregate) {
                        String column = options.getOrDefault("column","average_identity_pct");
                        result = aggregate(main.path(), column, pending, warnings);
                        manifest.put("family_percentage_column", column);
                    } else {
                        boolean pairs = switch (options.getOrDefault("pairs","no")) {
                            case "yes" -> true;
                            case "no" -> false;
                            default -> throw new IOException("Specify --pairs yes or no");
                        };
                        result = summarize(main,batch,pairs,pending,warnings);
                        manifest.put("profile","SQUID Alistat 1.9g full pairwise");
                    }
                    verify(main);
                    manifest.put(batch ? "family_manifest_sha256" : "source_sha256",main.sha256());
                    count = result;
                    status = count == 0 ? "NO_RESULT" : "completed";
                    if (count == 0) warnings.add(0,"NO_RESULT. No family has a reportable identity. Review the input rows.");
                } catch (IOException | IllegalArgumentException | ArithmeticException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0,(skip ? "SKIP3. Restore the required files. " :
                            "FAIL2. Check options, identifiers, aligned widths and table fields. ")+message(ex)+
                            ". Retry in a new directory.");
                }
                if (code[0] == 0) {
                    try (var files = Files.list(pending)) {
                        for (Path file : files.toList()) Files.move(file, root.resolve(file.getFileName()));
                    }
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status", status);
                manifest.put("reported_families", count);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\""+status+"\",\"exit_code\":"+code[0]+",\"reported_families\":"+count+"}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# Alistat "+args[0]+" — "+status+
                        "\n\n"+String.join("\n\n",warnings)+"\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in "+options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. "+message(ex)+". See alistat --help and retry in a new directory.");
            return 2;
        }
    }

    private static boolean help(String s) { return s.equals("-h") || s.equals("--help"); }
    private static String message(Exception e) {
        return Objects.toString(e.getMessage(),e.getClass().getSimpleName()).replaceAll("[\\r\\n\\t]"," ");
    }
    private static void verify(AnalysisFileSupport.Pin pin) throws IOException {
        pin.check();
        if (!pin.sha256().equals(FollowupSupport.hash(pin.path()))) throw new IOException("Input changed during analysis");
    }

    private static long summarize(AnalysisFileSupport.Pin main, boolean batch, boolean pairs, Path root,
                                  List<String> warnings) throws IOException {
        try (var summaries = Files.newBufferedWriter(root.resolve("summary.tsv"));
             var members = Files.newBufferedWriter(root.resolve("members.tsv"));
             var pairFile = pairs ? Files.newBufferedWriter(root.resolve("pairs.tsv")) : null) {
            var stats = new AlistatStatistics(summaries, members, pairFile);
            if (!batch) return stats.summarize("input", main.path(), warnings) ? 1 : 0;
            var families = new HashSet<String>();
            long reported = 0;
            try (var table = AnalysisFileSupport.open(main.path(), "family","input");
                 var inputs = Files.newBufferedWriter(root.resolve("input-sha256.tsv"))) {
                inputs.write("family\tsha256\n");
                for (var row : table) {
                    String name = AnalysisFileSupport.field(row,"family");
                    if (name.chars().anyMatch(Character::isISOControl) || !families.add(name))
                        throw new IOException("Invalid or duplicate family at row "+row.getRecordNumber());
                    var file = main.path().resolveSibling(AnalysisFileSupport.field(row,"input")).normalize();
                    var pin = AnalysisFileSupport.Pin.read(file);
                    if (stats.summarize(name,file,warnings)) reported++;
                    verify(pin);
                    inputs.write(name+"\t"+pin.sha256()+"\n");
                }
            }
            if (families.isEmpty()) throw new IOException("Empty family manifest");
            return reported;
        }
    }

    // Across-family aggregation is an OmicsMatic operation on reported integer percentages.
    private static long aggregate(Path input, String column, Path root, List<String> warnings) throws IOException {
        long[] bins = new long[101];
        long n = 0, skipped = 0, total = 0;
        try (var table = AnalysisFileSupport.open(input, column)) {
            for (var row : table) {
                String raw = AnalysisFileSupport.field(row,column);
                if (raw.equals("NA") && row.isMapped("status") && row.get("status").equals("NO_RESULT")) {
                    skipped++;
                    continue;
                }
                int value;
                try {
                    value = new BigDecimal(raw).intValueExact();
                    if (value < 0 || value > 100) throw new ArithmeticException();
                } catch (ArithmeticException | NumberFormatException invalid) {
                    throw new IOException("Require integer percentages from 0 to 100 in "+column+" at row "+row.getRecordNumber());
                }
                bins[value]++;
                total = Math.addExact(total,value);
                n++;
            }
        }
        if (skipped != 0) warnings.add(skipped+" NO_RESULT families excluded. Check singleton rows before interpreting the mean.");
        if (skipped == 0 && n == 0) throw new IOException("No percentage rows");
        String mean = n == 0 ? "NA" : Double.toString((double)total/n);
        String rounded = n == 0 ? "NA" : BigDecimal.valueOf(total).divide(BigDecimal.valueOf(n),1,RoundingMode.HALF_EVEN).toPlainString();
        Files.writeString(root.resolve("aggregate.tsv"),"families\texcluded\tsum_pct\tmean_pct\tmean_pct_1dp\n"
                +n+"\t"+skipped+"\t"+total+"\t"+mean+"\t"+rounded+"\n");
        try (var binsOut = Files.newBufferedWriter(root.resolve("histogram.tsv"))) {
            binsOut.write("identity_pct\tfamilies\n");
            for (int i = 0; i < bins.length; i++)
                if (bins[i] > 0) binsOut.write(i+"\t"+bins[i]+"\n");
        }
        return n;
    }
}
