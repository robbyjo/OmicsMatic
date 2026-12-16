/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.cli.ArchrSummitConsensus.Peak;
import java.io.*;
import java.nio.file.*;
import java.util.*;

final class ArchrSummitInputs {
    private ArchrSummitInputs() {}

    static final class FilesUsed {
        final Map<Path, String> hashes = new LinkedHashMap<>();
        Path add(Path file) throws IOException {
            if (!Files.isRegularFile(file)) throw new VariantScoreAnalysis.Unavailable("Restore the required file " + file);
            Path real = file.toRealPath();
            if (!hashes.containsKey(real)) hashes.put(real, FollowupSupport.hash(real));
            return real;
        }
        void check() throws IOException {
            for (var input : hashes.entrySet())
                if (!FollowupSupport.hash(input.getKey()).equals(input.getValue()))
                    throw new IOException("Input changed during analysis: " + input.getKey());
        }
    }

    static final class Group {
        final int cells;
        final SortedMap<String,List<Peak>> replicates = new TreeMap<>();
        long input, excluded, blacklisted;
        Group(int cells) { this.cells = cells; }
    }

    private record Range(long start, long end) {}
    static final class Blacklist {
        private final Map<String,NavigableMap<Long,Long>> regions = new HashMap<>();
        static Blacklist read(Path path) throws IOException {
            var blacklist = new Blacklist();
            if (path == null) return blacklist;
            var raw = new HashMap<String,List<Range>>();
            try (var reader = IntogenTables.reader(path)) {
                for (String row; (row=reader.readLine()) != null;) {
                    if (header(row)) continue;
                    String[] f = row.split("\t",-1);
                    if (f.length < 3 || f[0].isBlank()) throw new IOException("Expected BED3 blacklist in " + path);
                    long start = position(f[1]), end = position(f[2]);
                    if (end <= start) throw new IOException("Invalid blacklist interval at " + f[0] + ":" + start);
                    raw.computeIfAbsent(f[0], k -> new ArrayList<>()).add(new Range(start,end));
                }
            }
            for (var entry : raw.entrySet()) {
                var ranges = entry.getValue();
                ranges.sort(Comparator.comparingLong(Range::start));
                var merged = new TreeMap<Long,Long>();
                for (Range r : ranges) {
                    var last = merged.lastEntry();
                    if (last != null && r.start <= last.getValue())
                        merged.put(last.getKey(), Math.max(last.getValue(), r.end));
                    else merged.put(r.start,r.end);
                }
                blacklist.regions.put(entry.getKey(),merged);
            }
            return blacklist;
        }

        boolean contains(String chrom, long position) {
            var regionsForChrom = regions.get(chrom);
            if (regionsForChrom == null) return false;
            var floor = regionsForChrom.floorEntry(position);
            return floor != null && position < floor.getValue();
        }
    }

    static int integer(String value, String field, int minimum) throws IOException {
        try {
            int n = Integer.parseInt(value);
            if (n >= minimum) return n;
        } catch (NumberFormatException ignored) {}
        throw new IOException("Expected an integer >= " + minimum + " for " + field);
    }

    private static boolean header(String line) {
        return line.isBlank() || line.startsWith("#") || line.startsWith("track ") || line.startsWith("browser ");
    }

    private static long position(String s) throws IOException { return integer(s,"BED coordinate",0); }

    static SortedMap<String,Group> readRoster(Path roster, Blacklist blacklist, Set<String> excluded,
                                               FilesUsed used) throws IOException {
        var groups = new TreeMap<String,Group>();
        var seen = new HashSet<Path>();
        try (var table = PhmTables.open(roster,"group","replicate","cells","summits")) {
            for (var row : table) {
                String label = PhmTables.field(row,"group"), replicate = PhmTables.field(row,"replicate");
                int cells = integer(PhmTables.field(row,"cells"),"distinct cells in group",1);
                Path p = used.add(roster.getParent().resolve(PhmTables.field(row,"summits")));
                if (!seen.add(p)) throw new IOException("The same summit file is listed more than once: " + p);
                Group group = groups.computeIfAbsent(label,k -> new Group(cells));
                if (group.cells != cells) throw new IOException("Inconsistent cell count for group " + label);
                if (group.replicates.containsKey(replicate))
                    throw new IOException("Duplicate group/replicate combination: " + label + "/" + replicate);
                var peaks = new ArrayList<Peak>();
                group.replicates.put(replicate,peaks);
                try (var reader = IntogenTables.reader(p)) {
                    for (String line; (line = reader.readLine()) != null;) {
                        if (header(line)) continue;
                        String[] f = line.split("\t",-1);
                        if (f.length < 5 || f[0].isBlank() || f[3].isBlank())
                            throw new IOException("Expected a one-base MACS summit BED5 in " + p);
                        long start = position(f[1]), end = position(f[2]);
                        if (end != start + 1)
                            throw new IOException("Expected a one-base summit in " + p + " at " + f[0] + ":" + start);
                        double score = PhmTables.number(f[4],"summit score");
                        group.input++;
                        if (excluded.contains(f[0])) group.excluded++;
                        else if (blacklist.contains(f[0],start)) group.blacklisted++;
                        else peaks.add(new Peak(f[0],start,label,replicate,f[3],score == 0 ? 0 : score));
                    }
                }
            }
        }
        if (groups.isEmpty()) throw new IOException("The roster has no replicates");
        return groups;
    }
}
