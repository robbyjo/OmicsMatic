/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.GenomicIntervals;

/** Closed signed integer ranges and the associated linear genomic range operations. */
final class IRangesCli {
    private IRangesCli() {}
    private static final int LIMIT = Integer.MAX_VALUE; // R's INT_MIN is NA_integer_.
    private static final String PLAIN = "id\tstart\tend";
    private static final String GENOMIC = "id\tseqnames\tstart\tend\tstrand";
    private static final String HELP = """
            iranges resize --input RANGES.tsv --width N [--fix start|end|center] [--ignore-strand true|false] --out NEW
            iranges promoters --input RANGES.tsv --upstream N --downstream N [--seqlengths SIZES.tsv] --out NEW
            iranges overlaps --query Q.tsv --subject S.tsv [--type any|start|end|within|equal]
                [--maxgap N] [--minoverlap N] [--ignore-strand true|false] --out NEW
            Supply tab-separated id,start,end or id,seqnames,start,end,strand columns in that order.
            Coordinates are 1-based closed; end=start-1 is empty. Genomic strand is +, - or *.
            Resize and promoters write ranges.tsv. Overlaps writes hits.tsv, counts.tsv and subset.tsv.
            For Bioconductor execution, use resize-original, promoters-original or overlaps-original --help.
            """;

    private record Range(String id, String seq, int start, int end, String strand, int index) {
        long width() { return (long) end - start + 1; }
        boolean minus() { return strand.equals("-"); }

        Range at(long s, long e) throws IOException {
            checkBounds(s, e);
            return new Range(id, seq, (int)s, (int)e, strand, index);
        }

        // The extra coordinate unit represents an empty insertion range. Exact predicates filter candidates.
        GenomicIntervals.Interval envelope(int gap) {
            long a = Math.max(0L, (long)start + LIMIT - gap);
            long b = (long)end + LIMIT + 2 + gap;
            return new GenomicIntervals.Interval(seq, a, b, Integer.toString(index), ".");
        }

        void write(BufferedWriter out, boolean genomic) throws IOException {
            out.write(id);
            if (genomic) out.write("\t" + seq);
            out.write("\t" + start + "\t" + end);
            if (genomic) out.write("\t" + strand);
            out.write('\n');
        }
    }

    private record Table(boolean genomic, List<Range> rows) {
        String header() { return genomic ? GENOMIC : PLAIN; }
    }

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("--help") || args[0].equals("-h")) { out.print(HELP); return 0; }
        String op = args[0];
        if (Set.of("resize-original","overlaps-original","promoters-original").contains(op))
            return IRangesOriginal.run(args, out, err);
        Set<String> keys = switch (op) {
            case "resize" -> Set.of("input","width","fix","ignore-strand","out");
            case "promoters" -> Set.of("input","upstream","downstream","seqlengths","out");
            case "overlaps" -> Set.of("query","subject","type","maxgap","minoverlap","ignore-strand","out");
            default -> Set.of();
        };
        if (keys.isEmpty()) { err.println("FAIL2. Unknown IRanges operation. See iranges --help."); return 2; }
        if (args.length == 1 || Arrays.asList(args).contains("--help") || Arrays.asList(args).contains("-h")) {
            out.print(HELP); return args.length == 1 ? 2 : 0;
        }
        try {
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), keys);
            return VariantScoreAnalysis.execute("IRanges", op, opts, out, err, (work, manifest, warnings) -> {
                boolean ignore = "true".equals(choice(opts.getOrDefault("ignore-strand","false"), "ignore-strand","true","false"));
                if (op.equals("overlaps")) overlaps(opts, work, manifest, warnings, ignore);
                else transform(op, opts, work, manifest, warnings, ignore);
                manifest.put("coordinates", "1-based closed integer ranges; end=start-1 denotes zero width");
            });
        } catch (Exception e) {
            err.println("FAIL2. " + e.getMessage() + ". See iranges " + op + " --help.");
            return 2;
        }
    }

    private static String choice(String value, String key, String... allowed) throws IOException {
        if (!Arrays.asList(allowed).contains(value)) throw new IOException("Expected --" + key + " " + String.join("|", allowed));
        return value;
    }

    private static void checkBounds(long start, long end) throws IOException {
        long width = end - start + 1;
        if (start < -LIMIT || start > LIMIT || end < -LIMIT || end > LIMIT || width < 0 || width > LIMIT)
            throw new IOException("Coordinates or width outside the supported R integer range: " + start + ".." + end);
    }

    private static Table input(Map<String,String> opts, String key, Map<String,Object> manifest) throws IOException {
        Path path = Path.of(FollowupSupport.required(opts, key));
        var rows = new ArrayList<Range>();
        boolean genomic;
        try (var in = FollowupSupport.textReader(path)) {
            String header = in.readLine();
            genomic = GENOMIC.equals(header);
            if (!genomic && !PLAIN.equals(header)) throw new IOException("Expected " + PLAIN + " or " + GENOMIC + " in --" + key);
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t",-1);
                if (f.length != (genomic ? 5 : 3) || f[0].isBlank()) throw new IOException("Invalid --" + key + " row " + (rows.size()+1));
                String seq = genomic ? f[1] : ".", strand = genomic ? f[4] : "*";
                if (seq.isBlank() || !Set.of("+","-","*").contains(strand)) throw new IOException("Missing sequence or invalid strand in --" + key);
                int start = Integer.parseInt(f[genomic ? 2 : 1]), end = Integer.parseInt(f[genomic ? 3 : 2]);
                checkBounds(start,end);
                rows.add(new Range(f[0],seq,start,end,strand,rows.size()+1));
            }
        }
        manifest.put(key + "_sha256", FollowupSupport.hash(path));
        manifest.put(key + "_rows", rows.size());
        return new Table(genomic, rows);
    }

    private static int requiredDistance(Map<String,String> o, String key) throws IOException {
        int value = Integer.parseInt(FollowupSupport.required(o, key));
        if (value < 0) throw new IOException("--" + key + " must be nonnegative");
        return value;
    }

    private static Map<String,Integer> lengths(Path path) throws IOException {
        var sizes = new HashMap<String,Integer>();
        try (var in = FollowupSupport.textReader(path)) {
            if (!"seqnames\tlength".equals(in.readLine())) throw new IOException("Expected seqnames and length columns in --seqlengths");
            for (String line; (line = in.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] f = line.split("\t",-1);
                if (f.length != 2 || f[0].isBlank()) throw new IOException("Invalid sequence-length row");
                int n = Integer.parseInt(f[1]);
                if (n <= 0 || sizes.put(f[0],n) != null) throw new IOException("Nonpositive or duplicate length for " + f[0]);
            }
        }
        return sizes;
    }

    private static void transform(String op, Map<String,String> o, Path work, Map<String,Object> manifest,
                                  List<String> warnings, boolean ignore) throws IOException {
        Table input = input(o,"input",manifest);
        boolean resize = op.equals("resize");
        int width = resize ? requiredDistance(o,"width") : 0;
        int upstream = resize ? 0 : requiredDistance(o,"upstream"), downstream = resize ? 0 : requiredDistance(o,"downstream");
        if ((long)upstream + downstream > LIMIT) throw new IOException("Promoter width exceeds the R integer limit");
        String fix = choice(o.getOrDefault("fix","start"),"fix","start","end","center");
        Map<String,Integer> sizes = null;
        if (o.containsKey("seqlengths")) {
            if (!input.genomic) throw new IOException("--seqlengths requires genomic input");
            Path path = Path.of(o.get("seqlengths"));
            sizes = lengths(path);
            manifest.put("seqlengths_sha256", FollowupSupport.hash(path));
        }
        int dropped = 0;
        try (var out = Files.newBufferedWriter(work.resolve("ranges.tsv"))) {
            out.write(input.header() + "\n");
            for (Range r : input.rows) {
                Range mapped;
                if (resize) {
                    long delta = r.width() - width;
                    long shift = fix.equals("center") ? Math.floorDiv(delta,2L) :
                            (fix.equals("end") != (r.minus() && !ignore) ? delta : 0);
                    long start = r.start + shift;
                    mapped = r.at(start, start + width - 1);
                } else {
                    long start = r.minus() ? (long)r.end - downstream + 1 : (long)r.start - upstream;
                    mapped = r.at(start, start + upstream + downstream - 1);
                }
                if (sizes != null) {
                    Integer size = sizes.get(r.seq);
                    if (size == null) throw new IOException("Missing --seqlengths entry for " + r.seq);
                    if (mapped.start < 1 || mapped.end > size) { dropped++; continue; }
                }
                mapped.write(out,input.genomic);
            }
        }
        int retained = input.rows.size() - dropped;
        if (dropped > 0) warnings.add("Dropped " + dropped + " out-of-bounds ranges using --seqlengths. Check coordinates and assembly if unexpected.");
        if (retained == 0) warnings.add("No range rows retained. Check input size and coordinate bounds.");
        manifest.put("output_rows",retained);
        manifest.put("dropped_out_of_bounds",dropped);
    }

    private record Criteria(String type, int maxgap, int minimum, boolean ignore) {
        // NCList constructs search bounds in C int arithmetic. Reject overflow regardless of which
        // input the installed release chooses to index, rather than admitting platform-dependent hits.
        void checkSearchBounds(Range r) throws IOException {
            long g = Math.max(0, maxgap);
            if (minimum > 0 && r.width() < minimum) return;
            if (type.equals("any") && minimum == 0) {
                long slack = (long)maxgap + 1;
                bound(slack); bound(r.start - slack); bound(r.end + slack);
            } else if (type.equals("start") || type.equals("end") || type.equals("equal")) {
                if (!type.equals("end")) bound(r.start + g);
                if (!type.equals("start")) bound(r.end - g);
                if (minimum == 0 && type.equals("start")) bound(r.start - g - 1);
                if (minimum == 0 && type.equals("end")) bound(r.end + g + 1);
            }
        }

        private static void bound(long value) throws IOException {
            if (value < Integer.MIN_VALUE || value > LIMIT)
                throw new IOException("NCList search bounds exceed signed integer arithmetic. Reduce maxgap or restrict the coordinate range");
        }

        boolean accepts(Range q, Range s) {
            if (!ignore && !q.strand.equals("*") && !s.strand.equals("*") && !q.strand.equals(s.strand)) return false;
            long overlap = Math.min(q.end,s.end) - (long)Math.max(q.start,s.start) + 1;
            if (minimum > 0 && overlap < minimum) return false;
            int gap = Math.max(0,maxgap);
            return switch (type) {
                // Empty insertions hit only when the opposing interval straddles the insertion (unless maxgap permits adjacency).
                case "any" -> (long)s.end + maxgap + 1 >= q.start && (long)q.end + maxgap + 1 >= s.start;
                case "start" -> Math.abs((long)q.start - s.start) <= gap;
                case "end" -> Math.abs((long)q.end - s.end) <= gap;
                case "equal" -> Math.abs((long)q.start - s.start) <= gap && Math.abs((long)q.end - s.end) <= gap;
                case "within" -> q.start >= s.start && q.end <= s.end && (gap == 0 || s.width() - q.width() <= gap);
                default -> throw new AssertionError(type);
            };
        }
    }

    private static void overlaps(Map<String,String> o, Path work, Map<String,Object> manifest,
                                 List<String> warnings, boolean ignore) throws IOException {
        Table q = input(o,"query",manifest), s = input(o,"subject",manifest);
        if (q.genomic != s.genomic) throw new IOException("Query and subject must both be plain or both genomic ranges");
        String type = choice(o.getOrDefault("type","any"),"type","any","start","end","within","equal");
        int gap = FollowupSupport.integer(o, "maxgap", -1, -1, LIMIT);
        int min = FollowupSupport.integer(o, "minoverlap", 0, 0, LIMIT);
        if (type.equals("any") && gap != -1 && min != 0) throw new IOException("For type any, use default --maxgap -1 or --minoverlap 0");
        Criteria criteria = new Criteria(type, gap, min, ignore);
        if (!q.rows.isEmpty() && !s.rows.isEmpty()) {
            for (Range r : q.rows) criteria.checkSearchBounds(r);
            for (Range r : s.rows) criteria.checkSearchBounds(r);
        }
        var indexed = new ArrayList<GenomicIntervals.Interval>(s.rows.size());
        for (Range r : s.rows) indexed.add(r.envelope(0));
        var index = new GenomicIntervals.Index(indexed);
        long pairs = 0;
        int selected = 0;
        try (var hits = Files.newBufferedWriter(work.resolve("hits.tsv"));
             var counts = Files.newBufferedWriter(work.resolve("counts.tsv"));
             var subset = Files.newBufferedWriter(work.resolve("subset.tsv"))) {
            hits.write("query_index\tsubject_index\tquery_id\tsubject_id\toverlap_width\n");
            counts.write("query_index\tquery_id\thits\n");
            subset.write(q.header() + "\n");
            for (Range a : q.rows) {
                var matches = new ArrayList<Range>();
                for (var hit : index.overlaps(a.envelope(Math.max(0,gap)),false)) {
                    Range b = s.rows.get(Integer.parseInt(hit.id()) - 1);
                    if (criteria.accepts(a,b)) matches.add(b);
                }
                matches.sort(Comparator.comparingInt(Range::index));
                for (Range b : matches) {
                    long width = Math.max(0L, (long)Math.min(a.end,b.end) - Math.max(a.start,b.start) + 1);
                    hits.write(a.index + "\t" + b.index + "\t" + a.id + "\t" + b.id + "\t" + width + "\n");
                }
                counts.write(a.index + "\t" + a.id + "\t" + matches.size() + "\n");
                if (!matches.isEmpty()) { selected++; a.write(subset,q.genomic); }
                pairs += matches.size();
            }
        }
        manifest.put("hit_pairs",pairs);
        manifest.put("subset_rows",selected);
        if (pairs == 0) warnings.add("No overlapping pairs under the selected criteria. Check assembly, sequence labels, strand and coordinate convention.");
    }
}
