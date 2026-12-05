/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;

/** Exact chromosome names, ordered reference bins and the two oriented transcript-TSS indexes. */
final class SnapAtac2NativeGenome {
    static final class Chromosome {
        final String name;
        final boolean mitochondrial;
        long length, baseOffset, firstTile = -1, nTiles;
        long[] forward = {}, reverse = {};
        Chromosome(String name) { this.name = name; mitochondrial = name.equals("M") || name.equals("chrM"); }

        void countPromoters(long position, long[] profile) {
            countSites(forward, position, true, profile);
            countSites(reverse, position, false, profile);
        }
        private static void countSites(long[] sites, long position, boolean forward, long[] profile) {
            int index = Arrays.binarySearch(sites, position - 2000);
            if (index < 0) index = -index - 1;
            for (; index < sites.length && sites[index] <= position + 2000; index++) {
                long tss = sites[index];
                // The original forward promoter's left boundary is clipped at coordinate zero.
                long offset = forward ? position - Math.max(0, tss - 2000) : position - tss + 2000;
                profile[(int) offset]++;
            }
        }
    }

    final List<Chromosome> chromosomes = new ArrayList<>();
    private final Map<String,Integer> ids = new HashMap<>();
    long tileCount, transcripts;

    int chromosomeId(String name) {
        Integer id = ids.get(name);
        if (id == null) {
            id = chromosomes.size(); ids.put(name, id); chromosomes.add(new Chromosome(name));
        }
        return id;
    }

    static SnapAtac2NativeGenome read(Path sizes, Path annotation, int bin, Set<String> excluded) throws IOException {
        var genome = new SnapAtac2NativeGenome();
        var lengths = new TreeMap<String,Long>(SnapAtac2Native::compareLabels);
        try (var reader = FollowupSupport.textReader(sizes)) {
            String line;
            while ((line = reader.readLine()) != null) {
                if (line.isBlank() || line.startsWith("#")) continue;
                var f = line.split("\t", -1);
                if (f.length < 2 || f[0].isBlank()) throw new IOException("Supply chromosome name and positive size on each chromosome-size row.");
                long len = positive(f[1], "chromosome length");
                if (lengths.put(f[0], len) != null) throw new IOException("Duplicate chromosome size for " + f[0]);
            }
        }
        if (lengths.isEmpty()) throw new IOException("Supply a nonempty chromosome-size file.");
        long bases = 0;
        for (var entry : lengths.entrySet()) {
            int id = genome.chromosomeId(entry.getKey());
            var c = genome.chromosomes.get(id);
            c.length = entry.getValue();
            c.baseOffset = bases;
            try { bases = Math.addExact(bases, c.length); }
            catch (ArithmeticException e) { throw new IOException("Total reference length exceeds the supported coordinate range.", e); }
            if (bin > 0 && !excluded.contains(c.name)) {
                c.firstTile = genome.tileCount;
                c.nTiles = 1 + (c.length - 1) / bin;
                genome.tileCount += c.nTiles;
            }
        }
        var fwd = new HashMap<Integer,TreeSet<Long>>();
        var rev = new HashMap<Integer,TreeSet<Long>>();
        try (var reader = FollowupSupport.textReader(annotation)) {
            String line;
            long row = 0;
            while ((line = reader.readLine()) != null) {
                row++;
                if (line.isBlank() || line.startsWith("#")) continue;
                String[] f = line.split("\t", 9);
                if (f.length < 3) throw new IOException("Malformed GTF/GFF row " + row);
                if (!f[2].equals("transcript")) continue;
                if (f.length < 7 || f[0].isBlank()) throw new IOException("Missing transcript coordinates/strand at annotation row " + row);
                boolean forward = !f[6].equals("-");
                long tss = positive(forward ? f[3] : f[4], "one-based transcript coordinate") - 1;
                var target = forward ? fwd : rev;
                int id = genome.chromosomeId(f[0]);
                if (target.computeIfAbsent(id, ignored -> new TreeSet<>()).add(tss)) genome.transcripts++;
            }
        }
        fwd.forEach((id, s) -> genome.chromosomes.get(id).forward = s.stream().mapToLong(Long::longValue).toArray());
        rev.forEach((id, s) -> genome.chromosomes.get(id).reverse = s.stream().mapToLong(Long::longValue).toArray());
        return genome;
    }

    private static long positive(String value, String label) throws IOException {
        try {
            long parsed = Long.parseLong(value);
            if (parsed > 0 && parsed <= Long.MAX_VALUE - 4001) return parsed;
        } catch (NumberFormatException ignored) { /* Report the field and required range below. */ }
        throw new IOException("Invalid " + label + ". Supply a positive integer in the supported coordinate range.");
    }
}
