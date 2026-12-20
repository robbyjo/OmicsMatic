/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigInteger;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Reads the final Flye report, whose schema changed between releases 2.4.1 and 2.8.1. */
final class FlyeInspect {
    static final String HELP = """
        flye inspect --info assembly_info.txt[.gz] [--assembly assembly.fasta[.gz]] --out NEW
        Read the seven- or eight-column final Flye report. Optionally match every FASTA ID and length.
        fragments.tsv preserves report order, flags and signed paths. summary.tsv reports Flye's
        strict-half fragment N50, length-weighted integer coverage and graph-path counts.
        """;
    private static final String LEGACY = "seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\tgraph_path";
    private static final String MODERN = "#seq_name\tlength\tcov.\tcirc.\trepeat\tmult.\talt_group\tgraph_path";

    private FlyeInspect() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("info", "assembly", "out"));
            return VariantScoreAnalysis.execute("flye", "inspect", options, out, err,
                    (dir, manifest, warnings) -> inspect(options, dir, manifest, warnings));
        } catch (Exception e) { err.println("FAIL2. " + e.getMessage()); return 2; }
    }

    private record GraphPath(int edges, int gaps, boolean left, boolean right) {}
    private record Fragment(String id, long length, long coverage, boolean circular, boolean repeat,
                            long multiplicity, String alt, String path, GraphPath geometry) {}

    private static GraphPath graphPath(String value) throws IOException {
        String[] tokens = value.split(",", -1);
        boolean left = tokens[0].equals("*");
        boolean right = tokens[tokens.length - 1].equals("*");
        int first = left ? 1 : 0;
        int end = right ? tokens.length - 1 : tokens.length;
        int edges = 0, gaps = 0;
        boolean lastWasGap = true;
        for (int i = first; i < end; i++) {
            if (tokens[i].equals("??")) {
                if (lastWasGap) throw new IOException("Gap without preceding edge: " + value);
                lastWasGap = true;
                gaps++;
            } else {
                if (!tokens[i].matches("-?[1-9][0-9]*")) throw new IOException("Invalid signed graph edge: " + value);
                lastWasGap = false;
                edges++;
            }
        }
        if (lastWasGap) throw new IOException("Graph path must end with an edge before the optional terminal node: " + value);
        return new GraphPath(edges, gaps, left, right);
    }

    private static long integer(String value, boolean positive) {
        long n = Long.parseLong(value);
        if (n < 0 || (positive && n == 0)) throw new IllegalArgumentException("Invalid integer " + value);
        return n;
    }

    private static boolean flag(String value, boolean legacy) {
        if (value.equals(legacy ? "+" : "Y")) return true;
        if (value.equals(legacy ? "-" : "N")) return false;
        throw new IllegalArgumentException("Unexpected source flag " + value);
    }

    private static Fragment fragment(String line, boolean legacy) throws IOException {
        String[] f = line.split("\t", -1);
        if (f.length != (legacy ? 7 : 8)) throw new IOException("Incorrect number of columns");
        if (f[0].isEmpty() || f[0].chars().anyMatch(Character::isWhitespace)) throw new IOException("Invalid sequence ID");
        String alt = legacy ? "NA" : f[6];
        if (!legacy && !alt.equals("*")) integer(alt, false);
        String path = f[f.length - 1];
        return new Fragment(f[0], integer(f[1], true), integer(f[2], false), flag(f[3], legacy),
                flag(f[4], legacy), integer(f[5], true), alt, path, graphPath(path));
    }

    private record Report(boolean legacy, Map<String,Fragment> rows) {}

    static int validateAssembly(Path info, Path assembly) throws IOException {
        Report report = readReport(info);
        verifyFasta(assembly, report.rows());
        return report.rows().size();
    }

    private static Report readReport(Path info) throws IOException {
        var rows = new LinkedHashMap<String,Fragment>();
        boolean legacy;
        try (var reader = FollowupSupport.textReader(info)) {
            String header = reader.readLine();
            legacy = LEGACY.equals(header);
            if (!legacy && !MODERN.equals(header)) throw new IOException("Expected a final Flye seven- or eight-column assembly_info.txt header");
            int lineNo = 1;
            for (String line; (line = reader.readLine()) != null;) {
                lineNo++;
                if (line.isBlank()) continue;
                try {
                    Fragment f = fragment(line, legacy);
                    if (rows.putIfAbsent(f.id(), f) != null) throw new IOException("Duplicate sequence ID " + f.id());
                } catch (IllegalArgumentException | IOException e) {
                    throw new IOException("assembly_info.txt line " + lineNo + ": " + e.getMessage(), e);
                }
            }
        }
        if (rows.isEmpty()) throw new VariantScoreAnalysis.Unavailable("The report header is present but there are no assembly fragments");
        return new Report(legacy, rows);
    }

    private static void inspect(Map<String,String> options, Path dir, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        Path info = Path.of(FollowupSupport.required(options, "info"));
        Report report = readReport(info);
        Map<String,Fragment> rows = report.rows();
        boolean legacy = report.legacy();
        boolean checked = options.containsKey("assembly");
        if (checked) {
            Path fasta = Path.of(options.get("assembly"));
            verifyFasta(fasta, rows);
            manifest.put("assembly_sha256", FollowupSupport.hash(fasta));
        } else warnings.add("FASTA concordance was not checked. Supply the matching final --assembly to verify IDs and lengths.");
        if (legacy) warnings.add("The seven-column Flye report has no alternative-group field. Its alternative counts are NA.");
        try (var writer = Files.newBufferedWriter(dir.resolve("fragments.tsv"))) {
            writer.write("id\tlength_bp\tcoverage\tcircular\trepetitive\tmultiplicity\talt_group\tgraph_path\tedge_visits\tscaffold_gaps\tleft_terminal\tright_terminal\n");
            for (Fragment f : rows.values()) {
                GraphPath g = f.geometry();
                writer.write(String.join("\t", f.id(), Long.toString(f.length()), Long.toString(f.coverage()),
                        Boolean.toString(f.circular()), Boolean.toString(f.repeat()), Long.toString(f.multiplicity()), f.alt(),
                        f.path(), Integer.toString(g.edges()), Integer.toString(g.gaps()), Boolean.toString(g.left()), Boolean.toString(g.right())) + "\n");
            }
        }
        writeSummary(rows, dir, legacy);
        manifest.put("info_sha256", FollowupSupport.hash(info));
        manifest.put("info_columns", legacy ? 7 : 8);
        manifest.put("all_fasta_ids_and_lengths_verified", checked);
    }

    private static void verifyFasta(Path source, Map<String,Fragment> fragments) throws IOException {
        var seen = new HashSet<String>();
        Fragment current = null;
        long length = 0;
        try (var reader = FollowupSupport.textReader(source)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.startsWith(">")) {
                    verifyLength(current, length);
                    String id = line.substring(1).strip().split("\\s+", 2)[0];
                    current = fragments.get(id);
                    if (current == null || !seen.add(id)) throw new IOException("Unknown or duplicate FASTA sequence ID: " + id);
                    length = 0;
                } else {
                    if (line.isBlank()) continue;
                    if (current == null) throw new IOException("FASTA sequence before first header");
                    for (int i = 0; i < line.length(); i++) {
                        char c = line.charAt(i);
                        if (Character.isWhitespace(c)) continue;
                        if ("ACGTRYSWKMBDHVN".indexOf(Character.toUpperCase(c)) < 0)
                            throw new IOException("Invalid assembly FASTA symbol in " + current.id() + ": " + c);
                        length++;
                    }
                }
            }
        }
        verifyLength(current, length);
        if (seen.size() != fragments.size()) {
            String missing = fragments.keySet().stream().filter(id -> !seen.contains(id)).findFirst().orElseThrow();
            throw new IOException("Missing FASTA record: " + missing);
        }
    }

    private static void verifyLength(Fragment f, long actual) throws IOException {
        if (f != null && actual != f.length())
            throw new IOException("Length mismatch for " + f.id() + ": report " + f.length() + ", FASTA " + actual);
    }

    private static void writeSummary(Map<String, Fragment> rows, Path dir, boolean legacy) throws IOException {
        long total = 0, gaps = 0, edges = 0, circular = 0, repeats = 0, alternatives = 0;
        var groups = new HashSet<String>();
        BigInteger covered = BigInteger.ZERO;
        for (Fragment f : rows.values()) {
            total = Math.addExact(total, f.length());
            covered = covered.add(BigInteger.valueOf(f.length()).multiply(BigInteger.valueOf(f.coverage())));
            gaps += f.geometry().gaps();
            edges += f.geometry().edges();
            if (f.circular()) circular++;
            if (f.repeat()) repeats++;
            if (!legacy && !f.alt().equals("*")) { alternatives++; groups.add(f.alt()); }
        }
        var lengths = rows.values().stream().map(Fragment::length).sorted(Comparator.reverseOrder()).toList();
        long cum = 0, n50 = 0;
        for (long len : lengths) {
            cum += len;
            if (cum > total / 2) { n50 = len; break; }
        }
        try (var w = Files.newBufferedWriter(dir.resolve("summary.tsv"))) {
            w.write("fragments\ttotal_bp\tlargest_bp\tflye_fragment_n50_bp\tflye_mean_coverage\tscaffold_gaps\tcomponent_contigs\tedge_visits\tcircular_fragments\trepetitive_fragments\talternative_fragments\talternative_groups\n");
            w.write(String.join("\t", Integer.toString(rows.size()), Long.toString(total), Long.toString(lengths.get(0)),
                    Long.toString(n50), covered.divide(BigInteger.valueOf(total)).toString(), Long.toString(gaps),
                    Long.toString(rows.size() + gaps), Long.toString(edges), Long.toString(circular), Long.toString(repeats),
                    legacy ? "NA" : Long.toString(alternatives), legacy ? "NA" : Integer.toString(groups.size())) + "\n");
        }
    }
}
