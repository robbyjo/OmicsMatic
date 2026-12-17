/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Contrast of a supplied symmetric count matrix for static display. */
public final class PretextMapCli {
    private PretextMapCli() {}
    private static final String HELP = """
            pretext-map contrast --input counts.tsv[.gz] --out NEW
              Single-level PretextMap 0.1.9 contrast on a symmetric integer matrix.
              Start with bin and 1 to 4096 unique labels. Use counts from 0 to 65535.
              Use levels.tsv with pretext-view render. No raw input or .pretext export.
              NO_RESULT means undefined contrast. Read WARNINGS.md for the reason.
              SKIP3 restore missing input. FAIL2 fix the table, options or output path.
              Retry in a new directory. See docs/literature/pretext-map.md.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && args[0].equals("contrast") && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            if (!args[0].equals("contrast")) throw new IllegalArgumentException("Choose contrast");
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), Set.of("input", "out"));
            FollowupSupport.externalTransaction(options, "pretext-map contrast", (root, manifest) -> {
                String status;
                Path pending = root.resolve("pending.tsv");
                try {
                    var pin = AnalysisFileSupport.input(options, "input");
                    var matrix = read(pin.path());
                    manifest.put("source_sha256", pin.sha256());
                    manifest.put("bins", matrix.ids.length);
                    manifest.put("profile", "PretextMap 0.1.9 single-level contrast before compression");
                    boolean valid = new PretextContrast(matrix.pixels, manifest, warnings).apply();
                    if (valid) matrix.write(pending);
                    verify(pin);
                    status = valid ? "completed" : "NO_RESULT";
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Restore the required input. " :
                            "FAIL2. Check labels, symmetry and counts. ") + message(ex) + ". Retry in a new directory.");
                }
                if (status.equals("completed")) Files.move(pending, root.resolve("levels.tsv"));
                else Files.deleteIfExists(pending);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# PretextMap contrast — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + message(ex) + ". See pretext-map --help and retry in a new directory.");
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

    private record Matrix(String[] ids, char[][] pixels) {
        void write(Path path) throws IOException {
            try (var writer = Files.newBufferedWriter(path)) {
                writer.write("bin\t" + String.join("\t", ids) + "\n");
                var row = new StringBuilder();
                for (int i = 0; i < ids.length; i++) {
                    row.setLength(0);
                    row.append(ids[i]);
                    for (int j = 0; j < ids.length; j++)
                        row.append('\t').append((int) pixels[Math.min(i, j)][Math.abs(i - j)]);
                    writer.write(row.append('\n').toString());
                }
            }
        }
    }

    private static void check(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    private static final Pattern LABEL = Pattern.compile("[A-Za-z0-9_][A-Za-z0-9_.-]{0,23}");

    private static Matrix read(Path file) throws IOException {
        try (var in = FollowupSupport.textReader(file)) {
            String first = in.readLine();
            check(first != null, "Empty matrix");
            String[] header = first.split("\t", -1);
            int n = header.length - 1;
            check(header[0].equals("bin") && n >= 1 && n <= 4096, "Start header with bin and supply 1 to 4096 labels");
            String[] ids = Arrays.copyOfRange(header, 1, n + 1);
            Set<String> seen = new HashSet<>();
            for (String id : ids) {
                check(LABEL.matcher(id).matches() && !id.equals("NA") && !id.equals("bin") && seen.add(id),
                        "Use unique 1–24 character axis IDs excluding bin and NA");
            }
            char[][] pixels = new char[n][];
            for (int i = 0; i < n; i++) {
                String line = in.readLine();
                check(line != null, "Missing row " + ids[i]);
                String[] fields = line.split("\t", -1);
                check(fields.length == n + 1 && ids[i].equals(fields[0]), "Expected complete row for " + ids[i]);
                pixels[i] = new char[n - i];
                for (int j = 0; j < n; j++) {
                    String field = fields[j + 1];
                    int value = 0;
                    if (field.isEmpty() || field.length() > 5) throw invalid(ids[i], ids[j]);
                    for (int k = 0; k < field.length(); k++) {
                        int digit = field.charAt(k) - '0';
                        if (digit < 0 || digit > 9) throw invalid(ids[i], ids[j]);
                        value = 10 * value + digit;
                    }
                    if (value > 65535) throw invalid(ids[i], ids[j]);
                    if (j < i && value != pixels[j][i - j]) {
                        throw new IOException("Asymmetric counts at " + ids[i] + " and " + ids[j]);
                    }
                    if (j >= i) pixels[i][j - i] = (char) value;
                }
            }
            check(in.readLine() == null, "Unexpected extra matrix rows");
            return new Matrix(ids, pixels);
        }
    }

    private static IOException invalid(String row, String col) {
        return new IOException("Use one to five decimal digits from 0 to 65535 at " + row + ", " + col);
    }
}
