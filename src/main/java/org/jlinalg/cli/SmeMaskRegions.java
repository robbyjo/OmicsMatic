/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Comparator;
import java.util.HashMap;
import java.util.List;
import java.util.Map;

/** Chromosome-exact, zero-based half-open intervals for SME mask construction. */
final class SmeMaskRegions {
    record Region(String chromosome, long start, long end) {}

    private final Map<String,List<Region>> byChromosome;

    private SmeMaskRegions(Map<String,List<Region>> byChromosome) {
        this.byChromosome = byChromosome;
    }

    static SmeMaskRegions read(Path path, boolean mergeAnnotations) throws IOException {
        Map<String,List<Region>> beds = new HashMap<>();
        try (var in = FollowupSupport.textReader(path)) {
            String line;
            int number = 0;
            while ((line = in.readLine()) != null) {
                number++;
                String text = line.strip();
                if (text.isEmpty() || text.startsWith("#") || text.startsWith("track ") || text.startsWith("browser ")) continue;
                String[] fields = text.split("\\s+", 4);
                if (fields.length < 3) throw new IOException("Expected chromosome, BED start and end at " + path + " line " + number);
                long start, end;
                try {
                    start = Long.parseLong(fields[1]);
                    end = Long.parseLong(fields[2]);
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid BED coordinates at " + path + " line " + number, ex);
                }
                if (start < 0 || end <= start) throw new IOException("Invalid half-open BED interval at " + path + " line " + number);
                beds.computeIfAbsent(fields[0], unused -> new ArrayList<>()).add(new Region(fields[0], start, end));
            }
        }
        if (beds.isEmpty()) throw new IOException("Empty BED file: " + path);
        for (var entry : beds.entrySet()) {
            var rows = entry.getValue();
            rows.sort(Comparator.comparingLong(Region::start).thenComparingLong(Region::end));
            var normalized = new ArrayList<Region>();
            for (Region next : rows) {
                if (normalized.isEmpty() || next.start() >= normalized.get(normalized.size()-1).end()) {
                    normalized.add(next);
                    continue;
                }
                Region previous = normalized.get(normalized.size()-1);
                if (!mergeAnnotations) throw new IOException("Overlapping LD blocks on " + entry.getKey() + " at BED start " + next.start());
                normalized.set(normalized.size()-1, new Region(entry.getKey(), previous.start(), Math.max(previous.end(), next.end())));
            }
            entry.setValue(normalized);
        }
        return new SmeMaskRegions(beds);
    }

    Region at(String chromosome, long position) {
        List<Region> rows = byChromosome.get(chromosome);
        if (rows == null) return null;
        int lo = 0, hi = rows.size();
        while (lo < hi) {
            int mid = (lo + hi) >>> 1;
            if (rows.get(mid).end() <= position) lo = mid + 1;
            else hi = mid;
        }
        return lo < rows.size() && rows.get(lo).start() <= position ? rows.get(lo) : null;
    }
}
