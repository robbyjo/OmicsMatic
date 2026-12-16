/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.math.BigDecimal;
import java.nio.file.*;
import java.util.*;

import static org.jlinalg.cli.AnalysisFileSupport.*;

/** R040 extreme-tail recovery without converting decimal input to machine doubles. */
final class RmpfrCli {
    private RmpfrCli() { }

    static final String HELP = """
            rmpfr recover --input TSV --out NEW --rscript FILE [--bits 10000] [--digits N]
                           [--combine none|cauchy] [--timeout-seconds 3600]
            Use Rmpfr 0.9-4 for upper chi-square or two-sided normal and Wald P values.
            Columns group, test, kind, value, aux. Kind z or p takes aux dot, wald takes
            beta and positive SE, chisq takes statistic and integer df (1 to 1000).
            Supply original statistics for reported zeros. No floor or silent P substitution.
            --bits accepts 128 to 10000. Optional equal-weight Cauchy requires 0 < P < 1.
            See docs/rmpfr.md. A missing runtime skips the analysis (SKIP3). Invalid data
            or numerical failure produces FAIL2. Read WARNINGS.md before using results.
            """;
    private static final String INSTALL = "Supply --rscript FILE with Rmpfr 0.9-4 and gmp. "
            + "Install only if permitted. Otherwise skip this analysis. See docs/rmpfr.md";
    private static final Set<String> OPTIONS = Set.of(
            "input", "out", "rscript", "bits", "digits", "combine", "timeout-seconds");

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"})) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args.length == 0 || !args[0].equals("recover")) throw new IOException("Use rmpfr recover");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), OPTIONS);
            return VariantScoreAnalysis.execute("Rmpfr", "recover", options, out, err,
                    (dir, manifest, warnings) -> analyze(dir, options, manifest, warnings));
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See rmpfr --help.");
            return 2;
        }
    }

    private record Term(String group, String test, String kind, String value, String aux) { }

    private static BigDecimal decimal(String text, String where) throws IOException {
        if (text.length() <= 8192 && text.matches("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?")) {
            try {
                BigDecimal x = new BigDecimal(text);
                if (Math.abs((long)x.scale()) <= 400_000_000L) return x;
            } catch (NumberFormatException ignored) { }
        }
        throw new IOException("Expected a finite decimal for " + where);
    }

    private static void check(Term t, long index, boolean combine) throws IOException {
        String where = " at row " + index;
        for (String id : List.of(t.group, t.test)) {
            if (id.chars().anyMatch(Character::isISOControl)) throw new IOException("Invalid identifier" + where);
        }
        var value = decimal(t.value, "value" + where);
        switch (t.kind) {
            case "z", "p" -> {
                if (!t.aux.equals(".")) throw new IOException("Use . in aux for " + t.kind + where);
                if (t.kind.equals("p") && (value.signum() <= 0 || value.compareTo(BigDecimal.ONE) >= 0))
                    throw new IOException("Supply 0 < P < 1 or the original statistic to recover a rounded endpoint" + where);
            }
            case "chisq" -> {
                if (value.signum() < 0 || !t.aux.matches("[1-9][0-9]{0,2}|1000"))
                    throw new IOException("Supply nonnegative chisq and integer df from 1 to 1000" + where);
            }
            case "wald" -> {
                if (decimal(t.aux, "SE" + where).signum() <= 0) throw new IOException("SE must be positive" + where);
            }
            default -> throw new IOException("Expected kind z, p, chisq or wald" + where);
        }
        if (combine && value.signum() == 0) throw new IOException("Cauchy cannot combine P = 1" + where);
    }

    private static void analyze(Path dir, Map<String,String> opts, Map<String,Object> manifest,
                                List<String> warnings) throws Exception {
        Pin pin = input(opts, "input");
        int bits = FollowupSupport.integer(opts, "bits", 10000, 128, 10000);
        int max = bits * 301 / 1000 - 10;
        int digits = FollowupSupport.integer(opts, "digits", Math.min(60, max), 16, max);
        int timeout = positive(opts.getOrDefault("timeout-seconds", "3600"), "timeout-seconds");
        String mode = opts.getOrDefault("combine", "none");
        if (!Set.of("none", "cauchy").contains(mode)) throw new IOException("Choose --combine none or cauchy");
        boolean combine = mode.equals("cauchy");
        var terms = new ArrayList<Term>();
        var groups = new LinkedHashMap<String,Set<String>>();
        var ordinals = new LinkedHashMap<String,Integer>();
        Path tmp = Files.createDirectory(dir.resolve("runtime"));
        try (var table = open(pin.path(), "group", "test", "kind", "value", "aux");
             var stream = Files.newBufferedWriter(tmp.resolve("terms.tsv"))) {
            if (table.getHeaderNames().size() != 5) throw new IOException("Supply only group, test, kind, value and aux");
            for (var row : table) {
                var t = new Term(field(row,"group"), field(row,"test"), field(row,"kind"),
                        field(row,"value"), field(row,"aux"));
                check(t, row.getRecordNumber(), combine);
                if (!groups.computeIfAbsent(t.group, k -> new HashSet<>()).add(t.test))
                    throw new IOException("Duplicate group and test at row " + row.getRecordNumber());
                int k = ordinals.computeIfAbsent(t.group, key -> ordinals.size() + 1);
                stream.write(k + "\t" + t.kind + "\t" + t.value + "\t" + t.aux + "\n");
                terms.add(t);
            }
        }
        pin.check();
        if (terms.isEmpty()) throw new IOException("Supply at least one test");
        manifest.put("input_sha256", pin.sha256());
        manifest.put("working_bits", bits);
        manifest.put("digits", digits);
        manifest.put("combination", mode);
        manifest.put("tests", terms.size());
        manifest.put("groups", groups.size());
        Path r = Path.of(opts.getOrDefault("rscript", "")).toAbsolutePath().normalize();
        if (!Files.isRegularFile(r) || !Files.isExecutable(r)) throw new VariantScoreAnalysis.Unavailable(INSTALL);
        Files.writeString(tmp.resolve("recover.R"), RmpfrScript.CODE);
        Path log = dir.resolve("runtime.log");
        int code = process(List.of(r.toString(), "--vanilla", "recover.R", ""+bits, ""+digits, mode), log, tmp, timeout);
        if (code == 3) throw new VariantScoreAnalysis.Unavailable(INSTALL);
        if (code != 0 || !Files.isRegularFile(tmp.resolve("versions.txt")))
            throw new IOException("Rmpfr failed. Check input magnitude and increase precision if possible. " + diagnostic(log));
        var versions = Files.readAllLines(tmp.resolve("versions.txt"));
        if (versions.size() != 4 || !versions.get(1).equals("0.9-4") || versions.stream().anyMatch(String::isBlank))
            throw new IOException("Incomplete Rmpfr environment record");
        manifest.put("R", versions.get(0));
        manifest.put("Rmpfr", versions.get(1));
        manifest.put("MPFR", versions.get(2));
        manifest.put("gmp", versions.get(3));
        try (var reader = read(tmp.resolve("tails.tsv"));
             var table = VariantScoreAnalysis.output(dir, "results.tsv", "group","test","kind","value","aux","p","neg_log10_p")) {
            int index = 0;
            for (Term t : terms) {
                var fields = tail(reader, ++index, !combine && new BigDecimal(t.value).signum() == 0);
                table.printRecord(t.group, t.test, t.kind, t.value, t.aux, fields[1], fields[2]);
            }
            if (reader.readLine() != null) throw new IOException("Extra tail rows");
        }
        if (combine) {
            try (var reader = read(tmp.resolve("groups.tsv"));
                 var table = VariantScoreAnalysis.output(dir, "combined.tsv", "group","tests","p","neg_log10_p")) {
                int index = 0;
                for (var group : groups.entrySet()) {
                    var fields = tail(reader, ++index, false);
                    table.printRecord(group.getKey(), group.getValue().size(), fields[1], fields[2]);
                }
                if (reader.readLine() != null) throw new IOException("Extra Cauchy rows");
            }
            warnings.add("Equal-weight mathematical Cauchy combination. Extreme opposing terms can cancel. "
                    + "Check sensitivity to precision and retain unrounded inputs. ACAT 0.91 is a separate workflow.");
        }
        warnings.add("Precision does not restore missing information. Rounded statistics yield approximate tails. "
                + "Read P values as decimal text to avoid underflow. See docs/rmpfr.md.");
        pin.check();
    }

    private static BufferedReader read(Path p) throws IOException {
        if (!Files.isRegularFile(p)) throw new IOException("Missing Rmpfr results file " + p.getFileName());
        return Files.newBufferedReader(p);
    }

    static String[] tail(BufferedReader reader, int index, boolean expectOne) throws IOException {
        String line = reader.readLine();
        String[] f = line == null ? new String[0] : line.split("\t", -1);
        if (f.length != 3 || !f[0].equals(Integer.toString(index))) throw new IOException("Missing or misordered Rmpfr row " + index);
        BigDecimal p = decimal(f[1], "P");
        BigDecimal log = decimal(f[2], "-log10(P)");
        if (p.signum() <= 0 || p.compareTo(BigDecimal.ONE) > 0 || (p.compareTo(BigDecimal.ONE) == 0) != expectOne
                || log.signum() < 0 || (log.signum() == 0) != expectOne)
            throw new IOException("Out-of-range or rounded tail at row " + index + ". Increase --digits and --bits");
        return f;
    }
}
