/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

import org.jlinalg.cli.PlinkLdInputs.Marker;
import org.jlinalg.cli.VariantScoreAnalysis.TableWriter;
import static org.jlinalg.cli.AnalysisFileSupport.*;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Regional founder LD. Each panel keeps its own SNP set, sample frame and missingness. */
final class PlinkLdRegions {
    private PlinkLdRegions() {}

    private static final Set<String> FLAGS = Set.of("task","format","bfile","keep","extract","regions",
            "ld-panels","maf-gt","stat","encoding","allele-order","out","options-file");

    private record Region(String name, int chr, int start, int end) {}

    /** An index into the union of intervals, independent of their requested output order. */
    static final class Selection {
        private final Map<Integer,TreeMap<Integer,Integer>> ends = new HashMap<>();
        private final Set<Long> shared = new HashSet<>();
        private long previous = -1;

        Selection(List<Region> regions) {
            for (Region r : regions)
                ends.computeIfAbsent(r.chr, k -> new TreeMap<>()).merge(r.start, r.end, Math::max);
            // Prefix maxima find long intervals spanning several shorter nested intervals.
            for (var positions : ends.values()) {
                int max = 0;
                for (var e : positions.entrySet()) {
                    max = Math.max(max, e.getValue());
                    e.setValue(max);
                }
            }
        }

        private static long key(int chr, int bp) { return ((long)chr << 32) | bp; }

        boolean visit(int chr, int bp) {
            var index = ends.get(chr);
            if (index == null) return false;
            var entry = index.floorEntry(bp);
            if (entry == null || entry.getValue() < bp) return false;
            long site = key(chr, bp);
            if (site == previous) shared.add(site);
            previous = site;
            return true;
        }

        boolean shared(Marker m) { return shared.contains(key(m.chr(), m.bp())); }
    }

    private static List<Region> read(Map<String,String> opts, Map<String,Object> manifest) throws IOException {
        var pin = input(opts, "regions");
        manifest.put("regions_sha256", pin.sha256());
        var regions = new ArrayList<Region>();
        var names = new HashSet<String>();
        String[] header = {"region","chr","start","end"};
        try (var table = open(pin.path(), header)) {
            if (!table.getHeaderNames().equals(List.of(header)))
                throw new IOException("Expected tab-separated region, chr, start and end columns in that order");
            for (var row : table) {
                String name = field(row, "region");
                if (!names.add(name)) throw new IOException("Duplicate region name " + name);
                int chr = positive(field(row, "chr"), "chr");
                int start = positive(field(row, "start"), "start");
                int end = positive(field(row, "end"), "end");
                if (chr > 22 || end < start)
                    throw new IOException("Use autosomes 1-22 and inclusive start <= end in region " + name);
                regions.add(new Region(name, chr, start, end));
            }
        }
        pin.check();
        if (regions.isEmpty()) throw new IOException("Supply at least one interval in --regions");
        return regions;
    }

    private static boolean base(String allele) {
        return allele.length() == 1 && "ACGTacgt".indexOf(allele.charAt(0)) >= 0;
    }

    private static void align(Map<String,Marker> anchors, Marker m) throws IOException {
        Marker ref = anchors.putIfAbsent(m.id(), m);
        if (ref == null) return;
        boolean match = ref.a1().equalsIgnoreCase(m.a1()) && ref.a2().equalsIgnoreCase(m.a2());
        boolean swap = ref.a1().equalsIgnoreCase(m.a2()) && ref.a2().equalsIgnoreCase(m.a1());
        if (ref.chr() != m.chr() || ref.bp() != m.bp() || !(match || swap))
            throw new IOException("Inconsistent coordinates or alleles for " + m.id()
                    + ". Harmonize builds, strands and IDs before --allele-order first");
    }

    private static final class Catalog {
        final Map<Integer,List<Marker>> candidates = new HashMap<>();
        final Map<Integer,List<Marker>> retained = new HashMap<>();

        void filter(PlinkLdInputs input, Selection selection, String label, BigDecimal cutoff,
                    Map<String,Marker> anchors, TableWriter audit) throws IOException {
            for (Marker m : input.markers()) {
                candidates.computeIfAbsent(m.chr(), k -> new ArrayList<>()).add(m);
                var f = input.encoded(m).frequencies();
                long mac = Math.min(f.allele1Count(), f.allele2Count());
                long total = 2L * f.called();
                // Do not round MAF at a strict boundary, especially with missing genotypes.
                String status;
                if (selection.shared(m)) status = "SHARED_POSITION";
                else if (!base(m.a1()) || !base(m.a2())) status = "NOT_SNP";
                else if (total == 0) status = "NO_CALLS";
                else if (BigDecimal.valueOf(mac).compareTo(cutoff.multiply(BigDecimal.valueOf(total))) <= 0)
                    status = "MAF";
                else {
                    status = "PASS";
                    if (anchors != null) align(anchors, m);
                    retained.computeIfAbsent(m.chr(), k -> new ArrayList<>()).add(m);
                }
                audit.printRecord(label, m.chr(), m.bp(), m.id(), f.called(), mac,
                        total == 0 ? "NA" : Double.toString((double) mac / total), status);
            }
        }

        static List<Marker> slice(Map<Integer,List<Marker>> data, Region r) {
            var markers = data.getOrDefault(r.chr, List.of());
            return markers.subList(lower(markers, r.start), lower(markers, (long) r.end + 1));
        }

        private static int lower(List<Marker> rows, long bp) {
            int lo = 0, hi = rows.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (rows.get(mid).bp() < bp) lo = mid + 1;
                else hi = mid;
            }
            return lo;
        }
    }

    static void run(Path dir, Map<String,String> opts, Map<String,Object> manifest, List<String> warnings)
            throws IOException {
        PlinkToolsCli.validateOptions(opts, FLAGS);
        if (!opts.containsKey("regions") || !opts.containsKey("maf-gt"))
            throw new IOException("Supply --regions and a strict --maf-gt cutoff, e.g. 0.05");
        BigDecimal cutoff = PlinkLdCli.decimal(opts, "maf-gt", "");
        if (cutoff.signum() < 0 || cutoff.compareTo(new BigDecimal("0.5")) >= 0)
            throw new IOException("Choose a --maf-gt fraction at least 0 and less than 0.5");
        String stat = opts.getOrDefault("stat", "r");
        String encoding = opts.getOrDefault("encoding", "text");
        String order = opts.getOrDefault("allele-order", "bim");
        if (!Set.of("r","r2").contains(stat) || !Set.of("text","bin").contains(encoding)
                || !Set.of("bim","minor","first").contains(order))
            throw new IOException("Choose --stat r|r2, --encoding text|bin and --allele-order bim|minor|first");
        var config = new PlinkLdCli.Config(true, encoding.equals("bin"), stat.equals("r"),
                order.equals("minor"), 0, 0, BigDecimal.ZERO, false);
        var panels = PlinkLdDecay.panels(opts, manifest, "ld-panels");
        var regions = read(opts, manifest);
        Map<String,Marker> anchors = order.equals("first") ? new HashMap<>() : null;
        manifest.put("format", "regions");
        manifest.put("statistic", stat);
        manifest.put("encoding", config.binary() ? "float64 little endian" : "text");
        manifest.put("counted_allele", order);
        manifest.put("maf_gt", cutoff.toString());
        manifest.put("region_count", regions.size());
        var sources = new LinkedHashMap<String,Object>();
        manifest.put("panels", sources);
        int panelNo = 0;
        warnings.add("Check filters.tsv for omitted sites and regions.tsv for marker counts. "
                + "Match every matrix to its own markers.tsv and COUNTED_ALLELE, including after swaps. "
                + "Verify strand and original biallelic status in the source data. No strand inference is performed.");
        try (var table = output(dir, "regions.tsv", "PANEL","REGION","CHR","START","END","FOUNDERS",
                    "CANDIDATES","RETAINED","UNDEFINED","MATRIX_DIR");
             var audit = output(dir, "filters.tsv", "PANEL","CHR","BP","SNP","CALLED","MAC","MAF","STATUS")) {
            for (var panel : panels) {
                ++panelNo;
                var source = new LinkedHashMap<String,Object>();
                var selection = new Selection(regions);
                var notes = new ArrayList<String>();
                var data = new Catalog();
                try (var input = PlinkLdInputs.regional(panel.input(), source, notes, selection)) {
                    data.filter(input, selection, panel.label(), cutoff, anchors, audit);
                    int regionNo = 0;
                    for (Region r : regions) {
                        ++regionNo;
                        var subset = Catalog.slice(data.retained, r);
                        String path = "NA";
                        long undefined = 0;
                        if (subset.isEmpty()) {
                            notes.add(r.name + " is empty. Review region coordinates, alleles, MAF and founder calls.");
                        } else {
                            // Never use a caller-supplied label as a filesystem path.
                            path = "p" + panelNo + "-r" + regionNo;
                            var dest = Files.createDirectory(dir.resolve(path));
                            var meta = new LinkedHashMap<String,Object>();
                            var alerts = new ArrayList<String>();
                            new PlinkLdReport(dest, input, config, subset, anchors == null ? Map.of() : anchors)
                                    .write(opts, meta, alerts);
                            undefined = (Long) meta.get("undefined");
                            for (String message : alerts) notes.add(r.name + ". " + message);
                        }
                        table.printRecord(panel.label(), r.name, r.chr, r.start, r.end, input.founders(),
                                Catalog.slice(data.candidates, r).size(), subset.size(), undefined, path);
                    }
                    input.check();
                } catch (VariantScoreAnalysis.Unavailable | java.nio.file.NoSuchFileException e) {
                    throw new VariantScoreAnalysis.Unavailable("Panel " + panel.label() + ". " + e.getMessage());
                } catch (IOException e) {
                    throw new IOException("Panel " + panel.label() + ". " + e.getMessage(), e);
                }
                sources.put(panel.label(), source);
                for (String note : notes) warnings.add(panel.label() + ". " + note);
            }
        }
    }
}
