/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** Render precomputed per-window identity comparisons for P171. */
public final class StainedGlassCli {
    private StainedGlassCli() {}

    private static final String HELP = """
            stainedglass plot --input identity.tsv[.gz] --out NEW [--scale panel|shared]
            stainedglass original --input identity.tsv[.gz] --out NEW --script aln_plot.R [--rscript PATH]
              Self comparisons with q, q_st, q_en, r, r_st, r_en and perID_by_events.
              Also accepts the long StainedGlass header. Use percent identity, 0 to 100.
              Plot writes SVG and numeric data in Java. Original needs the pinned v0.6
              script, R and plotting packages. See docs/literature/stainedglass.md.
              SKIP3 restore missing inputs or runtime. FAIL2 fix data or options.
              Check analysis-status.json and WARNINGS.md. NO_RESULT means no comparisons.
              Use stainedglass --license for palette credits.
            """;

    public static void main(String[] args) { System.exit(run(args, System.out, System.err)); }

    public static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && help(args[0]) ||
                args.length == 2 && Set.of("plot", "original").contains(args[0]) && help(args[1])) {
            out.print(HELP);
            return 0;
        }
        if (Arrays.equals(args, new String[]{"--license"})) {
            out.print(StainedGlassPlot.NOTICE);
            return 0;
        }
        var warnings = new ArrayList<String>();
        int[] code = {0};
        try {
            boolean original = switch (args[0]) {
                case "original" -> true;
                case "plot" -> false;
                default -> throw new IllegalArgumentException("Choose plot or original");
            };
            var options = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    original ? Set.of("input", "out", "script", "rscript") : Set.of("input", "out", "scale"));
            FollowupSupport.externalTransaction(options, "stainedglass " + args[0], (root, manifest) -> {
                String status;
                Path pending = Files.createDirectory(root.resolve("pending"));
                try {
                    var pin = AnalysisFileSupport.input(options, "input");
                    var panels = read(pin.path());
                    manifest.put("source_sha256", pin.sha256());
                    manifest.put("plot_version", "0.6");
                    manifest.put("panels", panels.size());
                    manifest.put("comparisons", panels.values().stream().mapToInt(List::size).sum());
                    boolean shared = switch (options.getOrDefault("scale", "panel")) {
                        case "panel" -> false;
                        case "shared" -> true;
                        default -> throw new IOException("Choose --scale panel or shared");
                    };
                    if (panels.isEmpty()) {
                        warnings.add("NO_RESULT. Header only. Supply precomputed comparisons for at least one panel.");
                        status = "NO_RESULT";
                    } else {
                        if (original) {
                            writeStandard(pending.resolve("points.tsv"), panels);
                            StainedGlassOriginal.plot(pending, options, manifest, warnings, List.copyOf(panels.keySet()));
                        } else {
                            manifest.put("scale", shared ? "shared" : "panel");
                            StainedGlassPlot.draw(panels, shared, pending, warnings);
                        }
                        status = "completed";
                    }
                    verify(pin);
                } catch (IOException | IllegalArgumentException | UncheckedIOException ex) {
                    boolean skip = ex instanceof VariantScoreAnalysis.Unavailable ||
                            ex instanceof NoSuchFileException || ex instanceof AccessDeniedException;
                    code[0] = skip ? 3 : 2;
                    status = skip ? "skipped" : "failed";
                    warnings.add(0, (skip ? "SKIP3. Restore the indicated file or plotting runtime. " :
                            "FAIL2. Check inputs and options. ") + message(ex).replaceFirst("[.]$", "") +
                            ". See stainedglass --help and retry in a new directory.");
                }
                if (status.equals("completed")) {
                    try (var files = Files.list(pending)) {
                        for (Path path : files.toList()) Files.move(path, root.resolve(path.getFileName()));
                    }
                }
                FollowupSupport.removeTree(pending);
                manifest.put("analysis_status", status);
                Files.writeString(root.resolve("analysis-status.json"),
                        "{\"status\":\"" + status + "\",\"exit_code\":" + code[0] + "}\n");
                Files.writeString(root.resolve("WARNINGS.md"), "# StainedGlass — " + status + "\n\n" +
                        (warnings.isEmpty() ? "No warnings." : String.join("\n\n", warnings)) + "\n");
            });
            warnings.forEach(err::println);
            out.println("Review analysis-status.json and WARNINGS.md in " + options.get("out"));
            return code[0];
        } catch (Exception ex) {
            err.println("FAIL2. " + message(ex) + ". See stainedglass --help and retry in a new directory.");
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

    record Point(int x, int xEnd, int y, int yEnd, double identity) {
        int width() { return xEnd - x; }
    }

    private static final String LONG = "#query_name\tquery_start\tquery_end\treference_name\t"
            + "reference_start\treference_end\tperID_by_events";
    private static final String SHORT = "q\tq_st\tq_en\tr\tr_st\tr_en\tperID_by_events";
    private static final Pattern LABEL = Pattern.compile("[A-Za-z][A-Za-z0-9_.-]{0,63}");
    private static final Pattern RESERVED = Pattern.compile(
            "(?i)(CON|PRN|AUX|NUL|COM[1-9]|LPT[1-9])(?:\\..*)?|T|F|TRUE|FALSE|NA|NAN|INF");
    private static final Pattern NUMBER = Pattern.compile("[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][-+]?[0-9]+)?");

    private static int position(String text, long row) throws IOException {
        try {
            if (text.isEmpty() || text.length() > 10 || !text.chars().allMatch(c -> c >= '0' && c <= '9'))
                throw new NumberFormatException();
            return Integer.parseInt(text);
        } catch (NumberFormatException ex) {
            throw new IOException("Use coordinates from 0 through 2147483647 on line " + row);
        }
    }

    private static Map<String, List<Point>> read(Path file) throws IOException {
        Map<String, List<Point>> panels = new LinkedHashMap<>();
        Set<String> used = new HashSet<>();
        try (var in = FollowupSupport.textReader(file)) {
            String first = in.readLine();
            if (first == null) throw new IOException("Missing tab-delimited header");
            List<String> header = Arrays.asList(first.split("\t", -1));
            if (header.contains("") || new HashSet<>(header).size() != header.size())
                throw new IOException("Use unique nonempty column names");
            String format = header.contains("#query_name") ? LONG : SHORT;
            int[] index = Arrays.stream(format.split("\t")).mapToInt(header::indexOf).toArray();
            if (Arrays.stream(index).min().orElseThrow() < 0)
                throw new IOException("Use all required columns " + format);
            long line = 1;
            for (String text; (text = in.readLine()) != null; ) {
                line++;
                String[] fields = text.split("\t", -1);
                if (fields.length != header.size()) throw new IOException("Check column count on line " + line);
                String name = fields[index[0]];
                if (!name.equals(fields[index[3]]))
                    throw new IOException("Use only self comparisons. Check names on line " + line);
                if (!panels.containsKey(name)) {
                    if (!LABEL.matcher(name).matches() || name.endsWith(".") || RESERVED.matcher(name).matches()
                            || !used.add(name.toLowerCase(Locale.ROOT)))
                        throw new IOException("Check panel name and case aliases on line " + line);
                    panels.put(name, new ArrayList<>());
                }
                int x = position(fields[index[1]], line), xe = position(fields[index[2]], line);
                int y = position(fields[index[4]], line), ye = position(fields[index[5]], line);
                if (x >= xe || y >= ye) throw new IOException("Intervals need positive width on line " + line);
                String raw = fields[index[6]];
                if (raw.length() > 64 || !NUMBER.matcher(raw).matches())
                    throw new IOException("Supply decimal percent identity on line " + line);
                double identity = Double.parseDouble(raw);
                if (identity > 100) throw new IOException("Use percent identity from 0 through 100 on line " + line);
                panels.get(name).add(new Point(x, xe, y, ye, identity));
            }
        }
        return panels;
    }

    private static void writeStandard(Path file, Map<String, List<Point>> panels) throws IOException {
        try (var writer = Files.newBufferedWriter(file)) {
            writer.write(LONG + "\n");
            for (var item : panels.entrySet()) {
                String name = item.getKey();
                for (Point p : item.getValue())
                    writer.write(name + "\t" + p.x + "\t" + p.xEnd + "\t" + name + "\t" + p.y + "\t" +
                            p.yEnd + "\t" + p.identity + "\n");
            }
        }
    }
}
