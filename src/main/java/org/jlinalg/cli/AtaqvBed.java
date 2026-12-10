/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Positive-width BED features used for the ataqv 1.0.0 peak and TSS inputs. */
final class AtaqvBed {
    private AtaqvBed() {}

    record Region(String chrom, long start, long end, String name, String strand) {}

    static List<Region> read(Path file) throws IOException {
        var features = new ArrayList<Region>();
        try (BufferedReader input = CellectGeneMap.open(file)) {
            int lineNumber = 0;
            String line;
            while ((line = input.readLine()) != null) {
                lineNumber++;
                line = line.strip();
                if (line.isEmpty() || line.startsWith("#")) continue;
                String[] fields = line.split("\\s+", 7);
                try {
                    if (fields.length < 3) throw new IllegalArgumentException();
                    long start = Long.parseLong(fields[1]);
                    long end = Long.parseLong(fields[2]);
                    if (start < 0 || end <= start) throw new IllegalArgumentException();
                    String name = fields.length > 3 ? fields[3] : "";
                    String strand = fields.length > 5 ? fields[5] : ".";
                    features.add(new Region(fields[0], start, end, name, strand));
                } catch (IllegalArgumentException e) {
                    throw new IOException(file + " line " + lineNumber
                            + ": supply BED chromosome, nonnegative start and end greater than start.", e);
                }
            }
        }
        return features;
    }

    static final class Exclusions {
        private final Map<String, List<Region>> byChrom;

        private Exclusions(Map<String, List<Region>> byChrom) {
            this.byChrom = byChrom;
        }

        boolean overlaps(String chrom, long start, long end) {
            var regions = byChrom.get(chrom);
            if (regions == null) return false;
            int lo = 0;
            int hi = regions.size();
            while (lo < hi) {
                int mid = (lo + hi) >>> 1;
                if (regions.get(mid).end() <= start) lo = mid + 1;
                else hi = mid;
            }
            return lo < regions.size() && regions.get(lo).start() < end;
        }
    }

    static Exclusions exclusions(List<Path> files) throws IOException {
        var byChrom = new HashMap<String, List<Region>>();
        for (Path file : files) {
            for (Region region : read(file)) {
                byChrom.computeIfAbsent(region.chrom(), k -> new ArrayList<>()).add(region);
            }
        }
        byChrom.replaceAll((chrom, rows) -> {
            rows.sort(Comparator.comparingLong(Region::start));
            var union = new ArrayList<Region>();
            for (Region r : rows) {
                int last = union.size() - 1;
                if (last < 0 || union.get(last).end() < r.start()) {
                    union.add(r);
                } else if (r.end() > union.get(last).end()) {
                    union.set(last, new Region(chrom, union.get(last).start(), r.end(), "", "."));
                }
            }
            return union;
        });
        return new Exclusions(byChrom);
    }
}
