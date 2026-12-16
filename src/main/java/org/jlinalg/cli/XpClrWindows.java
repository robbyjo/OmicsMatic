/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.math.BigDecimal;
import java.math.RoundingMode;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.FollowupSupport.*;

/** The released cucumber workflow ranks raw Harding scores before merging intervals with BEDTools. */
final class XpClrWindows {
    private XpClrWindows() {}
    private static final String HEADER = String.join("\t","id","chrom","start","stop","pos_start","pos_stop",
            "modelL","nullL","sel_coef","nSNPs","nSNPs_avail","xpclr","xpclr_norm");
    private static final String HELP = """
            xpclr select-windows (--input SCORES.tsv | --list FILES.txt) --out NEW_DIRECTORY
              (--count N | --fraction F --rounding floor|ceiling|nearest) [--min-snps N]
            Supply one population contrast with the Harding 13-column header. Files in a list are relative to the list.
            The cucumber author script filters nSNPs >= 5, ranks raw xpclr in descending order, then merges
            overlapping and book-ended intervals. It leaves the head count unspecified. Select a count or an
            explicit fractional rounding rule. Coordinates pass through as supplied. Exact score ties use
            reverse whole-line order in the C locale. Each merged score is the arithmetic mean of window scores.
            Outputs in the output directory are selected.tsv (rank order), selected.bed and regions.bed.
            """;
    private record Window(String line, String chrom, long start, long stop, String printedScore, double score) {
        long mergeStart() { return start == stop ? start-1 : start; }
        long mergeStop() { return start == stop ? stop+1 : stop; }
    }
    private static final Comparator<String> BYTE_ORDER = (a,b) -> Arrays.compareUnsigned(
            a.getBytes(StandardCharsets.UTF_8),b.getBytes(StandardCharsets.UTF_8));
    private static final Comparator<Window> BY_RANK = Comparator.comparingDouble(Window::score).reversed()
            .thenComparing(Window::line,BYTE_ORDER.reversed());
    private static final Comparator<Window> BY_COORDINATE = Comparator.comparing(Window::chrom,BYTE_ORDER)
            .thenComparingLong(Window::start).thenComparing(Window::line,BYTE_ORDER);

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            var opts = options(args,Set.of("input","list","count","fraction","rounding","min-snps","out"));
            return VariantScoreAnalysis.execute("XPCLR","select-windows",opts,out,err,
                    (dir,manifest,warnings) -> select(opts,dir,manifest,warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See xpclr select-windows --help.");
            return 2;
        }
    }

    private static void select(Map<String,String> opts, Path dir, Map<String,Object> manifest, List<String> warnings) throws IOException {
        if (opts.containsKey("input") == opts.containsKey("list")) throw new IOException("Supply one input or one list of chromosome tables");
        int min = integer(opts,"min-snps",5,0,Integer.MAX_VALUE);
        var sources = new ArrayList<Path>();
        if (opts.containsKey("input")) sources.add(Path.of(required(opts,"input")));
        else {
            Path list = Path.of(required(opts,"list")).toAbsolutePath();
            try (var in = textReader(list)) {
                for (String line; (line = in.readLine()) != null;)
                    if (!line.isBlank()) sources.add(list.getParent().resolve(line.strip()).normalize());
            }
            if (sources.isEmpty()) throw new IOException("Supply at least one chromosome table in --list");
        }
        var eligible = new ArrayList<Window>();
        long total = 0, sparse = 0;
        var hashes = new ArrayList<String>();
        for (Path file : sources) {
            hashes.add(hash(file));
            try (var in = textReader(file)) {
                if (!HEADER.equals(in.readLine())) throw new IOException("Expected the 13-column Harding XP-CLR header in " + file);
                int lineNumber = 1;
                for (String line; (line = in.readLine()) != null;) {
                    lineNumber++;
                    if (line.isBlank() || line.equals(HEADER)) continue;
                    String[] f = line.split("\t",-1);
                    if (f.length != 13 || f[1].isBlank()) throw new IOException("Invalid XP-CLR table at " + file + " row " + lineNumber);
                    total++;
                    // In a sparse Harding row the three empty model fields collapse under awk's default FS.
                    // There is then no tenth whitespace-delimited field to pass the authors' filter.
                    if (f[6].isBlank() && f[7].isBlank() && f[8].isBlank() && f[11].isBlank() && f[12].isBlank()) {
                        sparse++;
                        continue;
                    }
                    if (f[9].isBlank() || f[9].equalsIgnoreCase("NaN")) continue;
                    double n = Double.parseDouble(f[9]);
                    if (!Double.isFinite(n) || n < 0 || n != Math.rint(n)) throw new IOException("Invalid nSNPs at " + f[0]);
                    if (n < min) continue;
                    if (f[11].isBlank()) throw new IOException("Missing raw XP-CLR for an eligible row at " + f[0] + ". Check the source fit.");
                    double score = Double.parseDouble(f[11]);
                    long start = Long.parseLong(f[2]), stop = Long.parseLong(f[3]);
                    if (!Double.isFinite(score) || start < 0 || stop < start || stop == Long.MAX_VALUE)
                        throw new IOException("Invalid eligible score or interval at " + f[0] + ". Check the source fit and coordinates.");
                    eligible.add(new Window(line,f[1],start,stop,f[11],score == 0 ? 0 : score));
                }
            }
        }
        if (sparse > 0) warnings.add("Skipped " + sparse + " sparse Harding windows without a fitted raw score. The released filtering command also skips these rows at its five-SNP threshold.");
        int requested = count(opts,eligible.size());
        int take = Math.min(requested,eligible.size());
        eligible.sort(BY_RANK);
        var top = new ArrayList<>(eligible.subList(0,take));
        if (requested > take) warnings.add("Requested " + requested + " windows. Only " + take + " met the SNP filter, so all eligible windows were selected.");
        if (take == 0) warnings.add("No windows were selected. Review the input coverage, count and SNP filter.");
        if (take > 0 && take < eligible.size() && eligible.get(take-1).score == eligible.get(take).score)
            warnings.add("The cutoff splits an exact score tie. Selection used reverse whole-line byte order under the C locale.");
        try (var w = Files.newBufferedWriter(dir.resolve("selected.tsv"))) {
            w.write(HEADER); w.write('\n');
            for (var row : top) { w.write(row.line); w.write('\n'); }
        }
        top.sort(BY_COORDINATE);
        try (var w = Files.newBufferedWriter(dir.resolve("selected.bed"))) {
            for (var row : top) w.write(row.chrom+"\t"+row.start+"\t"+row.stop+"\t"+row.printedScore+"\n");
        }
        int regions = 0;
        try (var w = Files.newBufferedWriter(dir.resolve("regions.bed"))) {
            for (int i=0; i<top.size();) {
                Window first = top.get(i);
                long start = first.mergeStart(), stop = first.mergeStop();
                double sum = first.score;
                int end = i+1;
                while (end < top.size()) {
                    Window next = top.get(end);
                    if (!next.chrom.equals(first.chrom) || next.mergeStart() > stop) break;
                    start = Math.min(start,next.mergeStart());
                    stop = Math.max(stop,next.mergeStop());
                    sum += next.score;
                    end++;
                }
                if (end == i+1) { start = first.start; stop = first.stop; }
                double mean = sum/(end-i);
                if (!Double.isFinite(mean)) throw new IOException("Merged scores overflowed on chromosome " + first.chrom);
                w.write(first.chrom+"\t"+start+"\t"+stop+"\t"+mean+"\n");
                regions++;
                i=end;
            }
        }
        manifest.put("source_table_sha256",hashes); manifest.put("input_windows",total);
        manifest.put("minimum_used_snps",min); manifest.put("eligible_windows",eligible.size()); manifest.put("unscored_sparse_windows",sparse);
        manifest.put("selected_windows",take); manifest.put("merged_regions",regions);
        if (opts.containsKey("fraction")) {
            manifest.put("fraction",opts.get("fraction")); manifest.put("rounding",opts.get("rounding"));
        } else manifest.put("requested_count",requested);
    }

    private static int count(Map<String,String> opts, int n) throws IOException {
        if (opts.containsKey("count") == opts.containsKey("fraction"))
            throw new IOException("The published head count is unspecified. Supply --count or --fraction with --rounding.");
        if (opts.containsKey("count")) {
            if (opts.containsKey("rounding")) throw new IOException("--rounding requires --fraction");
            return integer(opts,"count",0,0,Integer.MAX_VALUE);
        }
        BigDecimal fraction = new BigDecimal(required(opts,"fraction"));
        if (fraction.signum() <= 0 || fraction.compareTo(BigDecimal.ONE) > 0) throw new IOException("Fraction must be in (0,1]");
        RoundingMode mode = switch (required(opts,"rounding")) {
            case "floor" -> RoundingMode.FLOOR;
            case "ceiling" -> RoundingMode.CEILING;
            case "nearest" -> RoundingMode.HALF_UP;
            default -> throw new IOException("Choose floor, ceiling or nearest rounding");
        };
        return fraction.multiply(BigDecimal.valueOf(n)).setScale(0,mode).intValueExact();
    }
}
