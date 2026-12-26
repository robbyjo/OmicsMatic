/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

import org.jlinalg.sequence.SomaticPaperCriteria;
import org.jlinalg.sequence.SomaticPaperCriteria.Decision;
import static org.jlinalg.cli.FollowupSupport.*;

/** Per-caller audit of reported P042 small-variant metrics from a matched pair. */
public final class P042SomaticQcCli {
    private P042SomaticQcCli() {}
    private static final String INPUT =
            "pair\tallele\tcaller\ttumor_alt\tnormal_alt\tmq\ttumor_vaf\tpanel_af";
    private static final String OUTPUT = INPUT
            + "\ttumor_alt_check\tnormal_alt_check\tmq_check\ttumor_vaf_check\tpanel_af_check\tdecision";
    private static final String HELP = """
            p042-somatic-qc --input evidence.tsv --out NEW
            Research audit of the P042 SNV and short indel thresholds. No CancerVision execution.
            Supply a UTF-8 TSV with a unique pair, allele and caller per row
            """ + INPUT + """


            Use Mutect2 or Strelka2. Keep callers separate. Use - for missing metrics.
            Require tumor_alt >= 2, normal_alt <= 1 and reported mapping quality mq >= 15.
            Use fractions. The paper reports tumor_vaf <= 0.05 and panel_af <= 0.01.
            Verify this unusual upper VAF bound before use. Supply measured values only.
            A FAIL overrides missing evidence. Otherwise missing means UNASSESSABLE.
            Check decisions.tsv, WARNINGS.md and analysis-status.json. Keep inputs and outputs private.
            SKIP3. Supply readable input. FAIL2. Correct the input and retry in a new directory.
            """;
    private static final Pattern NUMBER = Pattern.compile(
            "(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private record Key(String pair, String allele, String caller) {}

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) {
            out.print(HELP + "\n" + P042CallerComparison.HELP + "\n" + P042Math.HELP + "\n" + P042HrPathway.HELP + "\n" + P042Brca.HELP);
            return 0;
        }
        try {
            if ("brca".equals(args[0]))
                return P042Brca.run(Arrays.copyOfRange(args,1,args.length),out,err);
            if ("hr-pathway".equals(args[0]))
                return P042HrPathway.run(Arrays.copyOfRange(args,1,args.length),out,err);
            if ("math".equals(args[0]))
                return P042Math.run(Arrays.copyOfRange(args,1,args.length),out,err);
            if ("compare".equals(args[0]))
                return P042CallerComparison.run(Arrays.copyOfRange(args,1,args.length),out,err);
            var opts = options(args, Set.of("input", "out"));
            int[] exit = {0};
            var warnings = new ArrayList<String>();
            transaction(opts, "p042-somatic-qc", (dir, manifest) -> {
                manifest.put("study", "P042");
                manifest.put("doi", "10.1038/s41586-025-09812-3");
                manifest.put("method", "Reported small-variant thresholds per caller, supplied evidence only");
                String status;
                try {
                    String path = opts.get("input");
                    if (path == null || path.isBlank() || !Files.isRegularFile(Path.of(path))
                            || !Files.isReadable(Path.of(path)))
                        throw new NoSuchFileException("Supply a readable evidence TSV with --input");
                    Path input = Path.of(path);
                    long total = analyze(input, dir, warnings);
                    if (!(manifest.get("input_sha256") instanceof Map<?, ?> inputs)
                            || !hash(input).equals(inputs.get("input")))
                        throw new IOException("Input changed during analysis. Supply a stable TSV");
                    manifest.put("evidence_rows", total);
                    status = total == 0 ? "no_result" : "completed";
                } catch (IOException | IllegalArgumentException e) {
                    Files.deleteIfExists(dir.resolve("decisions.tsv"));
                    Files.deleteIfExists(dir.resolve("summary.tsv"));
                    boolean skip = e instanceof NoSuchFileException || e instanceof AccessDeniedException;
                    exit[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.clear();
                    warnings.add((skip ? "SKIP3. ANALYSIS SKIPPED. " : "FAIL2. ANALYSIS FAILED. ")
                            + Objects.toString(e.getMessage(), e.getClass().getSimpleName())
                            + ". Check p042-somatic-qc --help and retry in a new directory.");
                }
                manifest.put("analysis_status", status);
                Files.writeString(dir.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + exit[0] + "}\n");
                Files.writeString(dir.resolve("WARNINGS.md"), "# P042 small-variant audit — " + status + "\n\n"
                        + String.join("\n\n", warnings) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review WARNINGS.md and analysis-status.json in " + opts.get("out"));
            return exit[0];
        } catch (Exception e) {
            err.println("FAIL2. ANALYSIS FAILED. " + e.getMessage()
                    + ". Check p042-somatic-qc --help and choose a new directory.");
            return 2;
        }
    }

    static boolean identifier(String value) {
        return !value.isEmpty() && !value.equals("-") && value.codePoints().noneMatch(
                c -> Character.isWhitespace(c) || Character.isSpaceChar(c) || Character.isISOControl(c));
    }

    private static Long count(String value, String field) {
        if ("-".equals(value)) return null;
        if (value.matches("[0-9]+")) {
            try { return Long.valueOf(value); }
            catch (NumberFormatException overflow) { /* report the field without the submitted value */ }
        }
        throw new IllegalArgumentException("Expected a nonnegative 64-bit integer or - for " + field);
    }

    static BigDecimal decimal(String value, String field) {
        if ("-".equals(value)) return null;
        if (NUMBER.matcher(value).matches()) {
            try { return new BigDecimal(value); }
            catch (NumberFormatException overflow) { /* report the field without the submitted value */ }
        }
        throw new IllegalArgumentException("Expected a nonnegative decimal or - for " + field);
    }

    private static long analyze(Path input, Path dir, List<String> warnings) throws IOException {
        var seen = new HashSet<Key>();
        var totals = new EnumMap<Decision, Long>(Decision.class);
        long incomplete = 0;
        try (var in = Files.newBufferedReader(input); var w = Files.newBufferedWriter(dir.resolve("decisions.tsv"))) {
            if (!INPUT.equals(in.readLine())) throw new IOException("Expected tab-separated header " + INPUT);
            w.write(OUTPUT + "\n");
            long line = 1;
            for (String text; (text = in.readLine()) != null;) {
                line++;
                String[] v = text.split("\t", -1);
                if (v.length != 8) throw new IOException("Line " + line + " requires eight tab-separated fields");
                if (!identifier(v[0]) || !identifier(v[1]))
                    throw new IOException("Line " + line + " needs pair and allele IDs without whitespace");
                if (!"Mutect2".equals(v[2]) && !"Strelka2".equals(v[2]))
                    throw new IOException("Line " + line + " requires caller Mutect2 or Strelka2");
                if (!seen.add(new Key(v[0], v[1], v[2])))
                    throw new IOException("Line " + line + " repeats a pair, allele and caller");
                SomaticPaperCriteria.Assessment a;
                try {
                    a = SomaticPaperCriteria.p042ExactMetrics(count(v[3], "tumor_alt"), count(v[4], "normal_alt"),
                            decimal(v[5], "mq"), decimal(v[6], "tumor_vaf"), decimal(v[7], "panel_af"));
                } catch (IllegalArgumentException bad) {
                    throw new IOException("Line " + line + ". " + bad.getMessage());
                }
                totals.merge(a.decision(), 1L, Long::sum);
                if (a.criteria().containsValue(Decision.UNASSESSABLE)) incomplete++;
                w.write(text);
                for (Decision d : a.criteria().values()) w.write("\t" + d);
                w.write("\t" + a.decision() + "\n");
            }
        }
        long failed = totals.getOrDefault(Decision.FAIL, 0L);
        long unknown = totals.getOrDefault(Decision.UNASSESSABLE, 0L);
        Files.writeString(dir.resolve("summary.tsv"),
                "rows\tpass\tfail\tunassessable\trows_with_missing_evidence\n" + seen.size() + "\t"
                + totals.getOrDefault(Decision.PASS, 0L) + "\t" + failed + "\t" + unknown + "\t" + incomplete + "\n");
        if (seen.isEmpty()) warnings.add("NO_RESULT. Supply one evidence row per pair, allele and caller.");
        if (failed > 0) warnings.add("FAIL (" + failed + "). Review each failed threshold in decisions.tsv.");
        if (incomplete > 0) warnings.add("Missing evidence on " + incomplete + " rows. Supply the measurements"
                + " marked UNASSESSABLE. A failed threshold overrides missing evidence in the final decision.");
        warnings.add("Verify the reported upper bound tumor_vaf <= 0.05. Use fractions. Check the source of mq and panel_af.");
        warnings.add("CancerVision execution is skipped. Research use only. This audit keeps callers separate."
                + " A PASS does not establish a somatic mutation or clinical significance.");
        return seen.size();
    }
}
