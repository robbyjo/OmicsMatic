/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;

/** GREAT computational regulatory domains and left-median region associations. */
final class GreatDomains {
    record Tss(String chr, int position, String strand, String gene) {}
    record Domain(Tss tss, int start, int end) {}
    record Region(String chr, int start, int end, String name, String fields) {
        int midpoint() { return start + (end - start - 1) / 2; }
    }

    static BufferedReader reader(Path file) throws IOException {
        InputStream stream = Files.newInputStream(file);
        try {
            if (file.toString().endsWith(".gz")) stream = new GZIPInputStream(stream);
            return new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8));
        } catch (IOException failure) {
            stream.close();
            throw failure;
        }
    }

    static void check(boolean ok, String message) throws IOException {
        if (!ok) throw new IOException(message);
    }

    interface Fields { void accept(String[] fields) throws IOException; }

    static void read(Path file, Fields consumer) throws IOException {
        try (var in = reader(file)) {
            int lineNumber = 0;
            for (String line; (line = in.readLine()) != null;) {
                lineNumber++;
                if (line.isBlank() || line.startsWith("#")) continue;
                try {
                    consumer.accept(line.strip().split("\\s+"));
                } catch (IllegalArgumentException | IOException ex) {
                    throw new IOException(file + " line " + lineNumber + ": " + ex.getMessage(), ex);
                }
            }
        }
    }

    static Map<String,Integer> sizes(Path file) throws IOException {
        Map<String,Integer> sizes = new HashMap<>();
        read(file, f -> {
            check(f.length == 2, "Expected chromosome and size");
            int size = Integer.parseInt(f[1]);
            check(size > 0 && sizes.putIfAbsent(f[0], size) == null, "Invalid or repeated chromosome");
        });
        check(!sizes.isEmpty(), "Empty chromosome sizes");
        return sizes;
    }

    private static Tss site(String chr, String pos, String strand, String gene, Map<String,Integer> sizes) throws IOException {
        int x = Integer.parseInt(pos);
        check(x >= 0 && x <= sizes.getOrDefault(chr, -1), "TSS outside chromosome: " + chr + " " + pos);
        check(strand.equals("+") || strand.equals("-"), "Invalid TSS strand");
        return new Tss(chr, x, strand, gene);
    }

    static List<Domain> compute(Path file, Map<String,Integer> sizes, String rule, int extension,
                                int upstream, int downstream) throws IOException {
        List<Tss> sites = new ArrayList<>();
        read(file, f -> {
            check(f.length == 4, "Expected chromosome, TSS, strand and gene");
            sites.add(site(f[0], f[1], f[2], f[3], sizes));
        });
        check(!sites.isEmpty(), "Empty TSS table");
        sites.sort(Comparator.comparing(Tss::chr).thenComparingInt(Tss::position)
                .thenComparing(Tss::strand).thenComparing(Tss::gene));
        if (rule.equals("twoClosest")) { upstream = 0; downstream = 0; }
        List<Domain> domains = new ArrayList<>(sites.size());
        for (int i = 0; i < sites.size(); i++) {
            Tss t = sites.get(i);
            Tss prev = i > 0 && sites.get(i-1).chr.equals(t.chr) ? sites.get(i-1) : null;
            Tss next = i+1 < sites.size() && sites.get(i+1).chr.equals(t.chr) ? sites.get(i+1) : null;
            long start = (long)t.position - extension, end = (long)t.position + extension;
            if (rule.equals("oneClosest")) {
                if (prev != null) start = Math.max(start, ((long)t.position + prev.position) / 2);
                if (next != null) end = Math.min(end, ((long)t.position + next.position) / 2);
            } else {
                if (prev != null) start = Math.max(start, basalEnd(prev, upstream, downstream));
                if (next != null) end = Math.min(end, basalStart(next, upstream, downstream));
                start = Math.min(start, basalStart(t, upstream, downstream));
                end = Math.max(end, basalEnd(t, upstream, downstream));
            }
            domains.add(new Domain(t, (int)Math.max(0, start), (int)Math.min(sizes.get(t.chr), end)));
        }
        return domains;
    }

    private static long basalStart(Tss t, int up, int down) {
        return (long)t.position - (t.strand.equals("+") ? up : down);
    }

    private static long basalEnd(Tss t, int up, int down) {
        return (long)t.position + (t.strand.equals("+") ? down : up);
    }

    static List<Domain> domains(Path file, Map<String,Integer> sizes) throws IOException {
        List<Domain> domains = new ArrayList<>();
        read(file, f -> {
            check(f.length == 6, "Expected original GREAT six-field domain format");
            int start = Integer.parseInt(f[1]), end = Integer.parseInt(f[2]);
            Tss site = site(f[0], f[4], f[5], f[3], sizes);
            check(start >= 0 && end >= start && end <= sizes.get(f[0]), "Invalid domain bounds");
            domains.add(new Domain(site, start, end));
        });
        check(!domains.isEmpty(), "Empty regulatory domains");
        return domains;
    }

    static List<Region> regions(Path file, Map<String,Integer> sizes) throws IOException {
        List<Region> regions = new ArrayList<>();
        Set<String> records = new HashSet<>();
        read(file, f -> {
            check(f.length >= 3, "Expected BED3 or more fields");
            int start = Integer.parseInt(f[1]), end = Integer.parseInt(f[2]);
            check(start >= 0 && end > start && end <= sizes.getOrDefault(f[0], -1), "BED interval outside assembly");
            String fields = String.join("\t", f);
            check(records.add(fields), "Duplicate BED record: " + fields);
            regions.add(new Region(f[0], start, end, f.length >= 4 ? f[3] : f[0]+":"+start+"-"+end, fields));
        });
        check(!regions.isEmpty(), "Empty BED input");
        return regions;
    }

    interface Visit { void accept(Region region, List<Domain> hits) throws IOException; }

    static void associate(List<Region> regions, List<Domain> domains, Visit visitor) throws IOException {
        Map<String,List<Domain>> perChrom = new HashMap<>();
        for (Domain d : domains) perChrom.computeIfAbsent(d.tss.chr, k -> new ArrayList<>()).add(d);
        for (var list : perChrom.values()) list.sort(Comparator.comparingInt(Domain::start));
        regions.sort(Comparator.comparing(Region::chr).thenComparingInt(Region::midpoint));
        List<Domain> current = new ArrayList<>();
        List<Domain> ordered = List.of();
        String chr = "";
        int index = 0;
        for (Region r : regions) {
            if (!r.chr.equals(chr)) {
                chr = r.chr;
                ordered = perChrom.getOrDefault(chr, List.of());
                current.clear();
                index = 0;
            }
            int point = r.midpoint();
            current.removeIf(d -> d.end <= point);
            while (index < ordered.size() && ordered.get(index).start <= point) {
                Domain d = ordered.get(index++);
                if (d.end > point) current.add(d);
            }
            visitor.accept(r, current);
        }
    }

    private GreatDomains() {}
}
