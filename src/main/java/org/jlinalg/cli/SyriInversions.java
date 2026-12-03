/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.nio.charset.StandardCharsets;

/** Source coordinates are 1-based inclusive in syri.out and 0-based half-open in BED. */
final class SyriInversions {
    private SyriInversions() { }
    private record Span(long start, long end) { }

    private static BufferedReader reader(Path p) throws IOException {
        InputStream in = Files.newInputStream(p);
        try {
            if (p.getFileName().toString().endsWith(".gz")) in = new GZIPInputStream(in);
            return new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8));
        } catch (IOException e) {
            in.close();
            throw e;
        }
    }

    private static Map<String,List<Span>> readBed(Path bed) throws IOException {
        Map<String,List<Span>> groups = new HashMap<>();
        if (bed == null) return groups;
        try (var in = reader(bed)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ")) continue;
                String[] f = line.split("\t", 4);
                if (f.length < 3 || f[0].isBlank()) throw new IOException("Expected chromosome, start and end in L1 BED.");
                long start = Long.parseLong(f[1]), end = Long.parseLong(f[2]);
                if (start < 0 || end <= start) throw new IOException("Invalid half-open L1 interval: " + line);
                groups.computeIfAbsent(f[0], key -> new ArrayList<>()).add(new Span(start,end));
            }
        }
        groups.replaceAll((key, spans) -> {
            spans.sort(Comparator.comparingLong(Span::start));
            var merged = new ArrayList<Span>();
            for (var s : spans) {
                int last = merged.size() - 1;
                if (last >= 0 && s.start <= merged.get(last).end) {
                    var prev = merged.get(last);
                    merged.set(last, new Span(prev.start, Math.max(prev.end, s.end)));
                } else merged.add(s);
            }
            return merged;
        });
        return groups;
    }

    private static long overlap(List<Span> spans, long start, long end) {
        int low = 0, high = spans.size();
        while (low < high) {
            int mid = (low + high) >>> 1;
            if (spans.get(mid).end <= start) low = mid + 1;
            else high = mid;
        }
        long sum = 0;
        for (int i = low; i < spans.size() && spans.get(i).start < end; i++) {
            var s = spans.get(i);
            sum += Math.min(end, s.end) - Math.max(start, s.start);
        }
        return sum;
    }

    static void filter(Path calls, Path bed, Path decisions, int minExclusive, Path out, Path warnings, Map<String,Object> manifest) throws IOException {
        var spans = readBed(bed);
        Set<String> exclude = new HashSet<>();
        if (decisions != null) try (var in = reader(decisions)) {
            String id;
            while ((id = in.readLine()) != null) {
                if (id.isBlank() || id.startsWith("#")) continue;
                if (id.contains("\t") || !exclude.add(id)) throw new IOException("Expected one unique reviewed inversion ID per line.");
            }
        }
        var seen = new HashSet<String>();
        Set<String> unannotated = new TreeSet<>();
        int kept = 0, rows = 0;
        try (var in = reader(calls); var audit = Files.newBufferedWriter(out.resolve("inversions.tsv"));
             var retained = Files.newBufferedWriter(out.resolve("retained.bed"))) {
            audit.write("reference\tstart0\tend0\tid\tquery\tquery_start1\tquery_end1\tlength_bp\tl1_covered_bp\tdecision\n");
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                rows++;
                String[] f = line.split("\t", -1);
                if (f.length != 12) throw new IOException("Expected 12 syri.out fields at data row " + rows);
                if (!f[10].equals("INV")) continue;
                long pos = Long.parseLong(f[1]), end = Long.parseLong(f[2]);
                if (pos < 1 || end < pos || f[0].isBlank() || f[8].isBlank() || !seen.add(f[8]))
                    throw new IOException("Invalid reference coordinates or duplicate inversion ID at row " + rows);
                long start = pos - 1, length = end - start;
                if (bed != null && !spans.containsKey(f[0])) unannotated.add(f[0]);
                long covered = overlap(spans.getOrDefault(f[0], List.of()), start, end);
                var reasons = new ArrayList<String>();
                if (length <= minExclusive) reasons.add("length");
                // ceil(19 * length / 20), expressed without multiplication overflow.
                if (bed != null && covered >= length - length / 20) reasons.add("L1");
                if (exclude.remove(f[8])) reasons.add("reviewed-exclusion");
                String id = f[0] + "\t" + start + "\t" + end + "\t" + f[8];
                audit.write(id + "\t" + f[5] + "\t" + f[6] + "\t" + f[7] + "\t" + length + "\t"
                        + (bed == null ? "NA" : Long.toString(covered)) + "\t" + (reasons.isEmpty() ? "keep" : String.join(",",reasons)) + "\n");
                if (reasons.isEmpty()) {
                    retained.write(id + "\n");
                    kept++;
                }
            }
        }
        if (rows == 0) throw new IOException("Empty syri.out. Check whether the upstream caller completed.");
        if (!exclude.isEmpty()) throw new IOException("Review IDs absent from the INV records: " + exclude.iterator().next());
        manifest.put("source_rows", rows);
        manifest.put("inversions", seen.size());
        manifest.put("retained_inversions", kept);
        manifest.put("minimum_length_exclusive", minExclusive);
        manifest.put("l1_filter_applied", bed != null);
        manifest.put("reviewed_exclusions_supplied", decisions != null);
        if (bed == null) {
            Files.writeString(warnings,"# L1 coverage filter skipped\n\nSupply a reference-coordinate BED of L1 models to apply the 95% union-coverage exclusion.\n");
        } else if (!unannotated.isEmpty()) {
            Files.writeString(warnings,"# Reference chromosomes absent from the L1 BED\n\nTheir inversion coverage was counted as zero. Verify that the annotation is complete and uses the same reference and chromosome names.\n\n"+String.join(", ",unannotated)+"\n");
        }
    }
}
