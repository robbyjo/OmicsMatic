/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.DecodeReports.value;
import static org.jlinalg.cli.VariantScoreAnalysis.*;

/** R047 main-phase sample QC using existing VerifyBamID and read_haps summaries. */
final class SangerReports {
    static final String HEADER = "sample\tselfsm\tread_haps\tcoverage_15x\tproper_pairs\tmin_length\tnrd";
    private static final BigDecimal LOW = new BigDecimal("0.01");
    private static final BigDecimal HIGH = new BigDecimal("0.05");
    private static final BigDecimal LIMIT = new BigDecimal("0.002");
    private SangerReports() {}

    record Evidence(String ratio, String printed, String flag, String comparison) {
        static final Evidence ABSENT = new Evidence("-", "-", "-", "ABSENT");
    }

    private static int count(Map<String,String> report, String key) throws IOException {
        String s = value(report, key);
        if (!s.matches("[0-9]{1,10}") || Long.parseLong(s) > Integer.MAX_VALUE)
            throw new IOException("Check " + key + ". Require a nonnegative 32-bit integer");
        return Integer.parseInt(s);
    }

    static Evidence evidence(Map<String,String> report) throws IOException {
        int n = count(report, "SNP_PAIRS");
        int errors = count(report, "ERROR_PAIRS");
        int doubles = count(report, "DOUBLE_ERROR_PAIR_COUNT");
        if (doubles > errors || errors > n)
            throw new IOException("Require DOUBLE_ERROR_PAIR_COUNT <= ERROR_PAIRS <= SNP_PAIRS");
        String flag = value(report, "PASS_FAIL");
        if (!Set.of("PASS", "FAIL").contains(flag)) throw new IOException("Check read_haps PASS_FAIL");
        String printed = value(report, "DOUBLE_ERROR_FRACTION");
        if (n == 0) {
            if (!printed.matches("(?i)-?nan|-"))
                throw new IOException("Zero SNP_PAIRS requires an undefined DOUBLE_ERROR_FRACTION (NaN or dash)");
            return new Evidence("-", "-", flag, "ZERO_PAIRS");
        }

        // Accept either an exact decimal or the six-significant-digit read_haps display.
        BigDecimal shown = SevenBridgesQc.fraction(printed, "DOUBLE_ERROR_FRACTION");
        if (shown.multiply(BigDecimal.valueOf(n)).compareTo(BigDecimal.valueOf(doubles)) != 0
                && shown.compareTo(new BigDecimal(ReadHapsSummary.display((float)((double)doubles / n)))) != 0)
            throw new IOException("DOUBLE_ERROR_FRACTION disagrees with counts. Restore the original read_haps summary");
        boolean changed = (500L * doubles < n) != (shown.compareTo(LIMIT) < 0);
        return new Evidence(doubles + "/" + n, printed, flag, changed ? "ROUNDING" : "AGREE");
    }

    private static Map<String,String> read(Path parent, String file, int line, String role,
                                          TableWriter sources, Set<Object> used) throws IOException {
        if (file.isBlank() || file.equals("-")) throw new IOException("Supply a path for " + role);
        try {
            Path p = parent.resolve(file).normalize();
            var pin = AnalysisFileSupport.Pin.read(p);
            Object key = pin.initial().fileKey();
            if (!used.add(key == null ? p.toRealPath() : key))
                throw new IOException("Report reused. Supply separate " + role + " files for each sample");
            Map<String,String> row;
            try (var reader = Files.newBufferedReader(p)) {
                row = DecodeReports.table(reader, role, null);
            }
            SevenBridgesNrd.verify(pin);
            sources.printRecord(line, role, pin.sha256());
            return row;
        } catch (Unavailable | NoSuchFileException | AccessDeniedException e) {
            throw new Unavailable("Restore a readable " + role + " report");
        } catch (InvalidPathException | FileSystemException e) {
            throw new IOException("Check " + role + " path and permissions");
        } catch (IOException e) {
            String message = Objects.toString(e.getMessage(), "");
            throw new IOException("Check " + role + ". " +
                    (message.isBlank() || message.contains(file) ? "Supply a stable, nonempty report" : message));
        }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        var opts = FollowupSupport.options(args, Set.of("reports", "out"));
        return execute("seven-bridges-qc", "sanger", Map.of("out", FollowupSupport.required(opts, "out")),
                out, err, (dir, manifest, warnings) -> importReports(opts, dir, manifest, warnings));
    }

    private static void importReports(Map<String,String> opts, Path dir, Map<String,Object> manifest,
                                      List<String> warnings) throws IOException {
        if (opts.getOrDefault("reports", "").isBlank()) throw new Unavailable("Supply --reports samples.tsv");
        Path input = Path.of(opts.get("reports")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(input) || !Files.isReadable(input))
            throw new Unavailable("Restore the readable --reports manifest");
        var pin = AnalysisFileSupport.Pin.read(input);
        manifest.put("study", "R047 Sanger main phase, Supplementary Note 3");
        manifest.put("input_sha256", Map.of("reports", pin.sha256()));
        var samples = new HashSet<String>();
        var used = new HashSet<Object>();
        int rounding = 0, flags = 0, empty = 0, boundary = 0;
        Path metrics = dir.resolve("metrics.tsv");
        try (var in = Files.newBufferedReader(input);
             var out = Files.newBufferedWriter(metrics);
             var source = output(dir, "sources.tsv", "line", "role", "sha256");
             var audit = output(dir, "contamination.tsv", "sample", "freemix", "requires_haps",
                     "count_ratio", "printed_fraction", "upstream_flag", "comparison")) {
            if (!HEADER.equals(in.readLine())) throw new IOException("Use the tab-separated sanger header from --help");
            source.printRecord(1, "reports", pin.sha256());
            out.write(SevenBridgesQcCli.INPUT + "\n");
            int line = 1;
            for (String text; (text = in.readLine()) != null;) {
                line++;
                String[] row = text.split("\t", -1);
                if (row.length != 7 || !row[0].matches("[A-Za-z0-9_][A-Za-z0-9_.:-]{0,255}") || !samples.add(row[0]))
                    throw new IOException("Line " + line + " requires seven fields and a unique simple sample ID");
                try {
                    var mix = read(input.getParent(), row[1], line, "selfsm", source, used);
                    if (!row[0].equals(value(mix, "#SEQ_ID")) || !"ALL".equals(value(mix, "RG")))
                        throw new IOException("Check selfSM #SEQ_ID against sample and require RG ALL");
                    if (row[0].equals("UNKNOWN_SM"))
                        warnings.add("UNBOUND SAMPLE. Check the original sample assignment before using line " + line + ".");
                    String raw = value(mix, "FREEMIX");
                    BigDecimal fraction = SevenBridgesQc.fraction(raw, "FREEMIX");
                    boolean required = fraction.compareTo(LOW) >= 0 && fraction.compareTo(HIGH) < 0;
                    if (fraction.compareTo(LOW) == 0) boundary++;
                    Evidence ev = row[2].equals("-") ? Evidence.ABSENT :
                            evidence(read(input.getParent(), row[2], line, "read_haps", source, used));
                    if (ev.comparison().equals("ROUNDING") && required) rounding++;
                    if (ev.comparison().equals("ZERO_PAIRS")) empty++;
                    if (ev.flag().equals("FAIL")) flags++;
                    audit.printRecord(row[0], raw, required, ev.ratio(), ev.printed(), ev.flag(), ev.comparison());
                    out.write(String.join("\t", row[0], raw, ev.ratio(), row[3], row[4], row[5], row[6]) + "\n");
                } catch (Unavailable e) {
                    throw new Unavailable("Line " + line + ". " + e.getMessage());
                } catch (IOException e) {
                    throw new IOException("Line " + line + ". " + e.getMessage(), e);
                }
            }
        }
        SevenBridgesNrd.verify(pin);
        if (rounding > 0) warnings.add("ROUNDING (" + rounding + "). The printed fraction changes the required test."
                + " Check contamination.tsv. Decisions use the exact count ratio.");
        if (flags > 0) warnings.add("UPSTREAM FAIL (" + flags + "). Review read_haps separately before using results."
                + " The study rule uses the counts independently of the software flag.");
        if (empty > 0) warnings.add("ZERO_PAIRS (" + empty + "). Treat double error as missing. Check the source reports.");
        if (boundary > 0) warnings.add("FREEMIX TIE (" + boundary + "). At 1% this implementation requires read_haps.");
        warnings.add("Verify manifest assignments. The read_haps summary does not identify its sample."
                + " Use Sanger main-phase measurements and review contamination.tsv and decisions.tsv.");
        long total = SevenBridgesQcCli.analyze(metrics, dir, warnings, null);
        manifest.put("samples", total);
        manifest.put("rounding_disagreements_requiring_haps", rounding);
    }
}
