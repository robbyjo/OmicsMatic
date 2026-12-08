/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** Complete-case native metilene region and CpG statistics. */
final class MetileneStats {
    static final String HELP = """
              region-stats --matrix MATRIX --regions BED --group-a A --group-b B --out NEW
              cpg-stats    --matrix MATRIX --group-a A --group-b B --out NEW
                [--min-diff 0.1] [--adjust bonferroni|bh] [--missing error|drop-site]
              Group names match column prefixes. Matrix positions are 1-based, BED intervals are
              0-based, half-open. Output calls.tsv uses metilene's headerless ten-column order.
              All eligible nonempty tests enter correction before the effect-size filter.
              For release-specific missing-value imputation, use original-regions or original-cpg.
            """;

    private record Region(String chr, int start, int end, int ordinal) {}
    private record Call(Region region, int sites, MetileneTests.Statistics stats) {}
    private static final class Data {
        final List<Call> calls = new ArrayList<>();
        long rows, missing;
        int empty, large;
    }

    static int run(String op, String[] args, PrintStream out, PrintStream err) {
        try {
            boolean region = op.equals("region-stats");
            Set<String> allowed = new HashSet<>(List.of("--matrix","--group-a","--group-b","--out",
                "--min-diff","--adjust","--missing"));
            if (region) allowed.add("--regions");
            Map<String,String> options = new HashMap<>();
            for (int i=0; i<args.length; i+=2) {
                String key = args[i];
                if (!allowed.contains(key) || i+1 == args.length || args[i+1].startsWith("--"))
                    throw new IllegalArgumentException("unrecognized option or missing value: " + key);
                if (options.put(key,args[i+1]) != null) throw new IllegalArgumentException("repeated option: " + key);
            }
            Path matrix = Path.of(required(options,"--matrix"));
            Path dest = Path.of(required(options,"--out")).toAbsolutePath().normalize();
            String a = required(options,"--group-a"), b = required(options,"--group-b");
            if (a.startsWith(b) || b.startsWith(a)) throw new IllegalArgumentException("group prefixes overlap");
            double cutoff = Double.parseDouble(options.getOrDefault("--min-diff","0.1"));
            if (!(cutoff >= 0 && cutoff <= 1)) throw new IllegalArgumentException("--min-diff must be between 0 and 1");
            String adjustment = choice(options,"--adjust","bonferroni","bh");
            String missing = choice(options,"--missing","error","drop-site");
            if (Files.exists(dest, LinkOption.NOFOLLOW_LINKS)) throw new IOException("--out must name a new directory: " + dest);
            Path bed = region ? Path.of(required(options,"--regions")) : null;
            return VariantScoreAnalysis.execute("metilene", op, Map.of("out",dest.toString()), out, err,
                (work,manifest,warnings) -> {
                    manifest.put("matrix_sha256",FollowupSupport.hash(matrix));
                    manifest.put("group_a",a);
                    manifest.put("group_b",b);
                    manifest.put("missing",missing);
                    manifest.put("adjustment",adjustment);
                    manifest.put("min_diff",cutoff);
                    if (bed != null) manifest.put("bed_sha256",FollowupSupport.hash(bed));
                    Map<String,List<Region>> regions = region ? readBed(bed) : Map.of();
                    Data data = analyse(matrix, a, b, missing, region, regions);
                    if (region) data.calls.sort(Comparator.comparingInt(c -> c.region.ordinal));
                    double[] adjusted = correct(data.calls, region, adjustment);
                    long count = publish(work, data, adjusted, cutoff, missing, adjustment, region);
                    if (data.missing > 0) warnings.add("WARNING: dropped " + data.missing + " incomplete candidate sites (--missing drop-site).");
                    if (data.empty > 0) warnings.add("WARNING: skipped " + data.empty + " BED intervals without complete CpGs. See summary.tsv.");
                    if (data.large > 0) warnings.add("WARNING: " + data.large + " tests exceed the unsigned 32-bit variance calculation of metilene 0.2-8. The native MWU column uses the overflow-free normal approximation for these tests. Record this difference when comparing releases.");
                    if (count == 0) warnings.add("WARNING: no calls passed the selected filters. Inspect summary.tsv and --min-diff.");
                });
        } catch (IOException | IllegalArgumentException | ArithmeticException e) {
            err.println("ERROR: " + e.getMessage());
            return 2;
        }
    }

    private static String required(Map<String,String> options, String key) {
        String v = options.get(key);
        if (v == null || v.isBlank()) throw new IllegalArgumentException("required option: " + key);
        return v;
    }
    private static String choice(Map<String,String> options, String option, String first, String second) {
        String value = options.getOrDefault(option, first);
        if (!(first.equals(value) || second.equals(value)))
            throw new IllegalArgumentException(option + " must be " + first + " or " + second);
        return value;
    }

    private static BufferedReader open(Path path) throws IOException {
        InputStream stream = Files.newInputStream(path);
        try {
            if (path.toString().endsWith(".gz")) stream = new GZIPInputStream(stream);
            return new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8));
        } catch (IOException e) {
            stream.close();
            throw e;
        }
    }

    private static Map<String,List<Region>> readBed(Path source) throws IOException {
        Map<String,List<Region>> result = new LinkedHashMap<>();
        int ordinal = 0;
        try (BufferedReader in = open(source)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t",-1);
                if (f.length < 3 || f[0].isBlank()) throw new IOException("expected chromosome, start and end in BED row " + (ordinal+1));
                int start = Integer.parseInt(f[1]), end = Integer.parseInt(f[2]);
                if (start < 0 || end <= start) throw new IOException("invalid BED interval on row " + (ordinal+1));
                result.computeIfAbsent(f[0], unused -> new ArrayList<>()).add(new Region(f[0],start,end,ordinal++));
            }
        }
        if (result.isEmpty()) throw new IOException("empty regions BED: " + source);
        for (List<Region> rs : result.values()) rs.sort(Comparator.comparingInt(Region::start));
        return result;
    }

    private static final class Sweep {
        final List<Region> sorted;
        final Map<Region,List<MetileneTests.Site>> active = new LinkedHashMap<>();
        final Data data;
        int cursor;
        Sweep(List<Region> sorted, Data data) { this.sorted = sorted; this.data = data; }

        void advance(int pos) {
            Iterator<Map.Entry<Region,List<MetileneTests.Site>>> it = active.entrySet().iterator();
            while (it.hasNext()) {
                var entry = it.next();
                if (entry.getKey().end < pos) {
                    finish(entry.getKey(), entry.getValue());
                    it.remove();
                }
            }
            while (cursor < sorted.size() && sorted.get(cursor).start < pos) {
                Region r = sorted.get(cursor++);
                if (r.end >= pos) active.put(r, new ArrayList<>());
                else data.empty++;
            }
        }
        void finish(Region r, List<MetileneTests.Site> sites) {
            if (sites.isEmpty()) data.empty++;
            else {
                var values = sites.get(0).values();
                if (MetileneTests.largeVariance((long)sites.size()*values[0].length,(long)sites.size()*values[1].length)) data.large++;
                data.calls.add(new Call(r, sites.size(), MetileneTests.calculate(sites,true)));
            }
        }
        void close() {
            active.forEach(this::finish);
            data.empty += sorted.size() - cursor;
        }
    }

    private static int[] columns(String[] header, String group) throws IOException {
        int[] all = new int[header.length];
        int n = 0;
        for (int i = 2; i < header.length; i++) if (header[i].startsWith(group)) all[n++] = i;
        if (n == 0) throw new IOException("no sample column matches group prefix " + group);
        return Arrays.copyOf(all,n);
    }

    private static Data analyse(Path matrix, String a, String b, String missing, boolean region,
                                Map<String,List<Region>> bed) throws IOException {
        Data data = new Data();
        try (BufferedReader in = open(matrix)) {
            String line = in.readLine();
            if (line == null) throw new IOException("empty matrix: " + matrix);
            String[] header = line.split("\t",-1);
            int[][] cols = {columns(header,a),columns(header,b)};
            Set<String> visited = new HashSet<>();
            String chr = "";
            int last = 0;
            Sweep sweep = null;
            while ((line = in.readLine()) != null) {
                data.rows++;
                String[] f = line.split("\t",-1);
                if (f.length != header.length || f[0].isBlank())
                    throw new IOException("invalid chromosome or column count on matrix line " + (data.rows+1));
                if (!chr.equals(f[0])) {
                    if (sweep != null) sweep.close();
                    chr = f[0];
                    if (!visited.add(chr)) throw new IOException("chromosome " + chr + " occurs in multiple matrix blocks");
                    last = 0;
                    if (region) sweep = new Sweep(bed.getOrDefault(chr,List.of()),data);
                }
                int pos = Integer.parseInt(f[1]);
                if (pos <= last) throw new IOException("expected increasing 1-based positions at " + chr + " " + pos);
                last = pos;
                if (sweep != null) {
                    sweep.advance(pos);
                    if (sweep.active.isEmpty()) continue;
                }
                double[][] values = {new double[cols[0].length], new double[cols[1].length]};
                boolean complete = true;
                for (int g = 0; g < 2; g++) {
                    for (int j = 0; j < cols[g].length; j++) {
                        String field = f[cols[g][j]];
                        if (field.isEmpty()) throw new IOException("empty sample cell at " + chr + ":" + pos + ". Use an explicit NA for missing fractions.");
                        if (field.equalsIgnoreCase("NA") || field.equalsIgnoreCase("NaN") || field.equals(".") || field.equals("-")) {
                            complete = false;
                            continue;
                        }
                        double value = Double.parseDouble(field);
                        if (!(value >= 0 && value <= 1))
                            throw new IOException("fraction outside [0,1] on matrix line " + (data.rows+1));
                        values[g][j] = value == 0 ? 0 : value;
                    }
                }
                if (!complete) {
                    if (missing.equals("error"))
                        throw new IOException("missing sample at " + chr + ":" + pos +
                            ". Use --missing drop-site or original-regions/original-cpg for upstream imputation.");
                    data.missing++;
                    continue;
                }
                var site = new MetileneTests.Site(pos,values);
                if (sweep != null) {
                    for (var bucket : sweep.active.values()) bucket.add(site);
                } else {
                    if (MetileneTests.largeVariance(values[0].length,values[1].length)) data.large++;
                    data.calls.add(new Call(new Region(chr,pos-1,pos,0),1,MetileneTests.calculate(List.of(site),false)));
                }
            }
            if (sweep != null) sweep.close();
            if (region) bed.forEach((name, rows) -> { if (!visited.contains(name)) data.empty += rows.size(); });
        }
        return data;
    }

    private static double[] correct(List<Call> calls, boolean region, String adjustment) {
        int n = calls.size();
        double[] p = new double[n], q = new double[n];
        for (int i = 0; i < n; i++) {
            var stats = calls.get(i).stats;
            p[i] = region ? stats.ks() : stats.mw();
            q[i] = Math.min(1,n*p[i]);
        }
        if (adjustment.equals("bh")) {
            Integer[] order = new Integer[n];
            for (int i = 0; i < n; i++) order[i] = i;
            Arrays.sort(order,Comparator.comparingDouble(i -> p[i]));
            double best = 1;
            for (int i = n-1; i >= 0; i--) {
                int k = order[i];
                best = Math.min(best,p[k]*n/(i+1.0));
                q[k] = best;
            }
        }
        return q;
    }

    private static long publish(Path dest, Data data, double[] q, double cutoff, String missing,
                                String adjustment, boolean region) throws IOException {
        Path calls = dest.resolve("calls.tsv"), summary = dest.resolve("summary.tsv");
        long kept = 0;
        try (BufferedWriter writer = Files.newBufferedWriter(calls,StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW)) {
            for (int i=0; i<data.calls.size(); i++) {
                Call call = data.calls.get(i);
                Region r = call.region;
                var s = call.stats;
                double delta = s.meanA()-s.meanB();
                if (Math.abs(delta) < cutoff) continue;
                writer.write(String.join("\t",r.chr,String.valueOf(r.start),String.valueOf(r.end),
                    String.valueOf(q[i]),String.valueOf(delta),String.valueOf(call.sites),String.valueOf(s.mw()),
                    region ? String.valueOf(s.ks()) : ".",String.valueOf(s.meanA()),String.valueOf(s.meanB())));
                writer.newLine();
                kept++;
            }
        }
        Files.writeString(summary, "metric\tvalue\nmatrix_rows\t" + data.rows + "\nincomplete_candidate_sites\t" +
            data.missing + "\nempty_regions\t" + data.empty + "\noverflow_free_mwu_tests\t" + data.large + "\ntests\t" + data.calls.size() +
            "\nreported\t" + kept + "\nmissing_policy\t" + missing + "\nadjustment\t" + adjustment +
            "\nmin_diff\t" + cutoff + "\n",StandardCharsets.UTF_8,StandardOpenOption.CREATE_NEW);
        return kept;
    }
}
