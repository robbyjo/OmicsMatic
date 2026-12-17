/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Static SafFire review of previously measured human intervals (P235). */
final class SafFireCli {
    private SafFireCli() {}
    private static final String REVISION = "585f5ba5b471b783237121da138afe7851f3bccf";
    private static final String FORWARD = "#2081f9", REVERSE = "#f99820";
    private static final double BASE = 0.8 * 413 - 40;
    private static final String HELP = """
            saffire plot --input summaries.tsv[.gz] --out NEW [--reference LABEL]
                [--query LABEL] [--from START --to END]
              Draw ribbons and percent identity for existing human observations.
              Select one reference if the table includes several. Omit --query to show all.
              Use integer window boundaries on the unshifted reference axis.
              SKIP3 missing input. FAIL2 invalid data or empty selection. Check WARNINGS.md.
              See docs/literature/saffire.md for the SafFire summary columns and limits.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        try {
            require(args[0].equals("plot"), "Choose plot");
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length),
                    Set.of("input", "out", "reference", "query", "from", "to"));
            return VariantScoreAnalysis.execute("saffire", "plot", opts, out, err, (dir, manifest, warnings) -> {
                var pin = input(opts, "input");
                manifest.put("input_sha256", pin.sha256());
                manifest.put("study", "P235");
                manifest.put("display_revision", REVISION);
                plot(pin.path(), dir, opts, warnings);
                pin.check();
            });
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See saffire --help.");
            return 2;
        }
    }

    private static void require(boolean ok, String message) {
        if (!ok) throw new IllegalArgumentException(message);
    }

    private static String label(String value) {
        require(value.matches("[a-zA-Z0-9_][a-zA-Z0-9_:.+|-]{0,79}") && !value.equals("NA"),
                "Use short anonymous labels containing letters, digits and basic punctuation");
        return value;
    }

    private static int count(CSVRecord row, String name) throws IOException {
        String value = field(row, name);
        if (!value.matches("[0-9]+")) throw new IOException("Check " + name + " at row " + row.getRecordNumber());
        return Integer.parseInt(value);
    }

    private record Span(int start, int end, int length) {
        Span(CSVRecord row, String prefix) throws IOException {
            this(count(row, prefix + "_start"), count(row, prefix + "_end"), count(row, prefix + "_length"));
            require(length > 0 && start <= end && end <= length, "Check " + prefix + " bounds at row " + row.getRecordNumber());
        }
        int width() { return end - start; }
        double mid() { return (start + (double)end) / 2; }
    }

    private record Band(long row, Span target, String name, Span query, boolean reverse, double identity) {}

    private static final class Track {
        int first = Integer.MAX_VALUE, start = Integer.MAX_VALUE, end, length;
        double refSum, querySum, weight, y;

        void observe(Band b) {
            first = Math.min(first, b.target.start);
            require(length == 0 || length == b.query.length, "Inconsistent length for query " + b.name);
            length = b.query.length;
        }

        void include(Band b) {
            start = Math.min(start, b.query.start);
            end = Math.max(end, b.query.end);
            int n = b.query.width();
            refSum += n * b.target.mid();
            querySum += n * b.query.mid();
            weight += n;
        }

        double offset() { return (refSum - querySum) / weight; }
    }

    private static void plot(Path file, Path dir, Map<String,String> opts, List<String> warnings) throws IOException {
        String ref = opts.containsKey("reference") ? label(opts.get("reference")) : null;
        String query = opts.containsKey("query") ? label(opts.get("query")) : null;
        var bands = new ArrayList<Band>();
        var tracks = new LinkedHashMap<String, Track>();
        int refLength = 0, excluded = 0, replaced = 0;
        long rows = 0;
        double min = 100, max = 0;
        long domain = 0;
        try (var data = open(file, "#reference_name", "reference_start", "reference_end", "reference_length",
                "strand", "query_name", "query_start", "query_end", "query_length", "perID_by_events",
                "matches", "mismatches")) {
            for (var r : data) {
                rows++;
                String current = label(field(r, "#reference_name"));
                if (ref == null) ref = current;
                if (!current.equals(ref)) {
                    require(opts.containsKey("reference"), "Select one --reference for a multi-reference table");
                    continue;
                }
                String name = label(field(r,"query_name"));
                if (query != null && !query.equals(name)) continue;
                var t = new Span(r, "reference");
                var q = new Span(r, "query");
                require(refLength == 0 || refLength == t.length, "Inconsistent reference length");
                refLength = t.length;
                String strand = field(r, "strand");
                require(strand.equals("+") || strand.equals("-"), "Expected + or - at row " + rows);
                String raw = r.get("perID_by_events");
                boolean fallback = raw.isEmpty() || raw.equals("NA") || raw.equals("0");
                double id = fallback ? 100 : number(raw, "perID_by_events");
                require(id >= 0 && id <= 100, "Percent identity outside 0 to 100 at row " + rows);
                long evidence = (long)count(r, "matches") + count(r, "mismatches");
                if (evidence == 0 || id == 0 || t.width() <= 1 || q.width() <= 1) {
                    excluded++;
                    continue;
                }
                if (fallback) replaced++;
                var b = new Band(rows, t, name, q, strand.equals("-"), id);
                bands.add(b);
                tracks.computeIfAbsent(name, key -> new Track()).observe(b);
                min = Math.min(min, id);
                max = Math.max(max, id);
                domain = Math.max(domain, Math.max(t.length, q.end + 1_000_000L));
            }
        }
        require(!bands.isEmpty(), "No drawable rows. Check reference, query, lengths and counts");
        require(opts.containsKey("from") == opts.containsKey("to"), "Supply both --from and --to");
        long from = 0, to = domain;
        if (opts.containsKey("from")) {
            from = FollowupSupport.integer(opts, "from", 0, 0, refLength);
            to = FollowupSupport.integer(opts, "to", refLength, 0, refLength);
            require(from < to, "Window end must exceed its start");
        }
        if (replaced > 0) warnings.add("SafFire displayed " + replaced +
                " blank, NA or literal 0 identities as 100%. Verify these values before interpretation.");
        if (excluded > 0) warnings.add("Excluded " + excluded +
                " rows for short spans, zero evidence or zero identity. Check counts and coordinates.");
        if (tracks.size() > 6) warnings.add("Labels are hidden for dense tracks. Use tracks.tsv or choose one --query.");
        if (min < 89) warnings.add("The SafFire identity axis starts at 89% or higher. Inspect ribbons.tsv for off-scale values.");
        var ordered = new ArrayList<>(tracks.entrySet());
        ordered.sort(Comparator.comparingInt(e -> e.getValue().first));
        double spacing = Math.min(20, 80.0 / tracks.size());
        for (int i = 0; i < ordered.size(); i++)
            ordered.get(i).getValue().y = query != null ? 60 : 40 + (ordered.size() - 1 - i) * spacing;
        // Like the zoom callback, center on the padded selection without rescaling identity.
        var view = new View(from, to, min, max);
        int overlap = 0;
        for (var b : bands) {
            if (view.keep(b)) tracks.get(b.name).include(b);
            if (b.target.end > from && b.target.start < to) overlap++;
        }
        require(overlap > 0, "No reference spans overlap this window. Check the boundaries");
        int drawn = render(dir, ref, refLength, view, bands, ordered, tracks);
        try (var report = output(dir, "summary.tsv", "reference", "from", "to", "input_rows", "filtered",
                "fallback", "eligible", "drawn", "overlap", "identity_min", "identity_max")) {
            report.printRecord(ref, from, to, rows, excluded, replaced, bands.size(), drawn, overlap, min, max);
        }
    }

    private static double linear(double value, double low, double high, double a, double b) {
        double t = high == low ? 0.5 : (value - low) / (high - low);
        return a * (1 - t) + b * t;
    }

    private record View(long from, long to, double min, double max) {
        boolean keep(Band b) { return b.target.end >= from - 10_000_000 && b.target.start <= to + 10_000_000; }
        double x(double point) { return linear(point, from, to, 40, 1160); }
        double opacity(double identity) { return linear(identity, min, max, 0.5, 0.7); }
        double level(double identity) { return linear(identity, Math.max(89, min), max, 413, 363); }
    }

    private static int render(Path dir, String ref, int length, View view, List<Band> bands,
                              List<Map.Entry<String,Track>> ordered, Map<String,Track> tracks) throws IOException {
        int drawn = 0;
        try (var svg = Files.newBufferedWriter(dir.resolve("plot.svg"));
             var result = output(dir, "ribbons.tsv", "row", "query", "offset", "target_start_x", "target_end_x",
                     "query_start_x", "query_end_x", "query_y", "identity", "identity_y", "color", "opacity");
             var lanes = output(dir, "tracks.tsv", "query", "y", "offset", "start", "end", "length")) {
            svg.write("""
                    <svg xmlns="http://www.w3.org/2000/svg" viewBox="-132 -70 1340 536" role="img" aria-labelledby="title desc">
                      <title id="title">Human regional comparison</title>
                      <desc id="desc">Query tracks above the reference. Ribbons join supplied observations. Darker fill indicates higher identity.</desc>
                      <style>
                        text {font:14px Arial,sans-serif;fill:#20374a}
                        .label {font-weight:600} .header {font-size:22px;font-weight:bold}
                        .small {font-size:12px;fill:#405c6a} .band:hover {opacity:1}
                      </style>
                      <defs>
                        <clipPath id="window"><rect x="40" width="1120" height="301"/></clipPath>
                        <clipPath id="levels"><rect x="40" y="362" width="1120" height="52"/></clipPath>
                      </defs>
                      <rect x="-132" y="-70" width="1340" height="536" fill="white"/>
                      <text x="-110" y="-30" class="header">Regional comparison</text>
                      <rect x="650" y="-43" width="17" height="14" rx="2" fill="#2081f9"/>
                      <text x="675" y="-31">Forward</text>
                      <rect x="765" y="-43" width="17" height="14" rx="2" fill="#f99820"/>
                      <text x="790" y="-31">Reverse</text>
                      <text x="1160" y="-31" text-anchor="end">Darker fill indicates higher identity</text>
                      <text x="-110" y="9" class="small">QUERY</text>
                      <rect x="40" y="362" width="1120" height="52" fill="#f1f5f7"/>
                      <text x="-110" y="392" class="label">Identity</text>
                      <text x="-110" y="278" class="small">REFERENCE</text>
                      <text x="40" y="450" class="small">Reference position in bases. Query tracks are shifted to their weighted centers. Review the numeric tables for exact values.</text>
                    """);
            svg.write(text(27, 367, percent(view.max)) + text(27, 417, percent(Math.max(89, view.min))));
            svg.write(labelAt(ref, BASE));
            int ticks = (int)Math.min(5, view.to - view.from);
            for (int i = 0; i <= ticks; i++) {
                double x = 40 + 1120.0 * i / ticks;
                long pos = Math.round(view.from + i * (view.to - view.from) / (double)ticks);
                svg.write("<path d=\"M" + x + ",25V315\" stroke=\"#e2ebf0\"/>\n");
                svg.write("<text x=\"" + x + "\" y=\"334\" text-anchor=\"middle\" class=\"small\">" +
                        String.format(Locale.ROOT, "%,d", pos) + "</text>\n");
            }
            for (var b : bands) {
                if (!view.keep(b)) continue;
                var track = tracks.get(b.name);
                double delta = track.offset(), y = track.y, mid = (BASE + y) / 2;
                double a = view.x(b.target.start), z = view.x(b.target.end);
                double u = view.x(delta + (b.reverse ? b.query.end : b.query.start));
                double v = view.x(delta + (b.reverse ? b.query.start : b.query.end));
                double opacity = view.opacity(b.identity), level = view.level(b.identity);
                require(Double.isFinite(level), "Identity scale overflow. Check the input precision");
                String color = b.reverse ? REVERSE : FORWARD;
                result.printRecord(b.row, b.name, delta, a, z, u, v, y, b.identity, level, color, opacity);
                svg.write("<path class=\"band\" clip-path=\"url(#window)\" d=\"M" + a + "," + BASE + "L" + z + "," + BASE +
                        "C" + z + "," + mid + " " + v + "," + mid + " " + v + "," + y + "L" + u + "," + y +
                        "C" + u + "," + mid + " " + a + "," + mid + " " + a + "," + BASE + "Z\" fill=\"" + color +
                        "\" opacity=\"" + opacity + "\"><title>Row " + b.row + " · " + ref + " " + b.target.start + "–" +
                        b.target.end + " · " + b.name + " " + b.query.start + "–" + b.query.end + " · " + b.identity +
                        "%</title></path>\n");
                svg.write("<path class=\"identity\" clip-path=\"url(#levels)\" d=\"M" + a + "," + level + "L" +
                        z + "," + level + "Z\" stroke=\"black\"/>\n");
                drawn++;
            }
            svg.write(bar(view.x(0), view.x(length), BASE, false));
            for (var entry : ordered) {
                var t = entry.getValue();
                if (t.weight == 0) continue;
                String name = entry.getKey();
                double delta = t.offset();
                lanes.printRecord(name, t.y, delta, t.start, t.end, t.length);
                if (ordered.size() <= 6) svg.write(labelAt(name, t.y));
                svg.write(bar(view.x(delta), view.x(t.length + delta), t.y, true));
                svg.write(bar(view.x(t.start + delta), view.x(t.end + delta), t.y, false));
            }
            svg.write("</svg>\n");
        }
        return drawn;
    }

    private static String bar(double start, double end, double y, boolean dashed) {
        return "<path clip-path=\"url(#window)\" d=\"M" + start + "," + y + "H" + end +
                "\" stroke=\"black\" stroke-width=\"0.5\"" +
                (dashed ? " opacity=\"0.45\" stroke-dasharray=\"1 1\"" : "") + "/>\n";
    }

    private static String percent(double id) { return String.format(Locale.ROOT, "%.3f%%", id); }
    private static String text(double x, double y, String s) {
        return "<text x=\"" + x + "\" y=\"" + y + "\" text-anchor=\"end\" class=\"small\">" + s + "</text>\n";
    }

    private static String labelAt(String name, double y) {
        return text(27, y + 4, name.length() > 18 ? name.substring(0, 17) + "…" : name);
    }
}
