/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.Closeable;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.StringTokenizer;

/** Reads a single chromosome from the phased Oxford HAPS inputs accepted by g2 v1.0. */
final class Germline2Input implements Closeable {
    record Knot(long bp, double cm) {}
    record Word(int number, long firstBp, long lastBp, double firstCm, double lastCm, long[] haplotypes) {}
    final List<String> sampleIds;
    private final BufferedReader haps;
    private final List<Knot> map;
    private final int haplotypes;
    private int cursor, words;
    private long previousBp = -1;
    private String chromosome;
    long rows, retained;
    int trailing;

    Germline2Input(Path hapFile, Path sample, Path mapFile) throws IOException {
        sampleIds = readSamples(sample);
        haplotypes = Math.multiplyExact(2, sampleIds.size());
        map = readMap(mapFile);
        haps = FollowupSupport.textReader(hapFile);
    }

    static void validate(Path haps, Path sample, Path map) throws IOException {
        try (var data = new Germline2Input(haps, sample, map)) {
            while (data.nextWord(0) != null) { /* Validate every marker, including the final partial word. */ }
        }
    }

    private static List<String> readSamples(Path path) throws IOException {
        List<String> ids = new ArrayList<>();
        try (var in = FollowupSupport.textReader(path)) {
            if (in.readLine() == null || in.readLine() == null)
                throw new IOException("Supply the two Oxford sample header rows followed by sample identifiers.");
            String row;
            while ((row = in.readLine()) != null) {
                var fields = new StringTokenizer(row);
                if (fields.countTokens() < 2) throw new IOException("Expected two identifiers at sample row " + (ids.size()+3));
                fields.nextToken();
                ids.add(fields.nextToken());
            }
        }
        if (ids.isEmpty()) throw new IOException("The sample file contains no individual identifiers.");
        return ids;
    }

    private static List<Knot> readMap(Path path) throws IOException {
        List<Knot> points = new ArrayList<>();
        try (var in = FollowupSupport.textReader(path)) {
            String row;
            int line = 0;
            while ((row = in.readLine()) != null) {
                line++;
                var fields = new StringTokenizer(row);
                if (!fields.hasMoreTokens()) continue;
                String position = fields.nextToken();
                if (position.equals("position")) continue;
                if (fields.countTokens() < 2) throw new IOException("Expected position, rate and centimorgans at map line " + line);
                fields.nextToken(); // g2 reads cM from field 3. The rate is not used.
                Knot point;
                try { point = new Knot(Long.parseLong(position), Double.parseDouble(fields.nextToken())); }
                catch (NumberFormatException ex) { throw new IOException("Invalid position or cM at map line " + line); }
                if (point.bp < 0 || !Double.isFinite(point.cm))
                    throw new IOException("Supply finite genetic distances and nonnegative map positions at line " + line);
                if (!points.isEmpty()) {
                    Knot previous = points.get(points.size()-1);
                    if (point.bp < previous.bp || point.cm < previous.cm)
                        throw new IOException("Sort the genetic map by increasing physical and genetic position (line " + line + ").");
                }
                points.add(point);
            }
        }
        if (points.size() < 2) throw new IOException("Supply at least two sorted genetic map points.");
        return points;
    }

    private double centimorgans(long bp) {
        while (cursor < map.size()-1 && bp > map.get(cursor).bp) cursor++;
        Knot hi = map.get(cursor);
        if (bp >= hi.bp || cursor == 0) return hi.cm;
        Knot lo = map.get(cursor-1);
        return lo.cm + (bp-lo.bp) * (hi.cm-lo.cm) / (hi.bp-lo.bp);
    }

    Word nextWord(float minimumMaf) throws IOException {
        long[] code = new long[haplotypes];
        boolean[] alleles = new boolean[haplotypes];
        long firstBp = 0;
        double firstCm = 0;
        int count = 0;
        String row;
        while ((row = haps.readLine()) != null) {
            rows++;
            var fields = new StringTokenizer(row);
            if (fields.countTokens() < 6) throw new IOException("Incomplete HAPS row " + rows + ". Supply chromosome, ID, position, two alleles and 0/1 haplotypes.");
            String chrom = fields.nextToken();
            fields.nextToken();
            long bp;
            try { bp = Long.parseLong(fields.nextToken()); }
            catch (NumberFormatException ex) { throw new IOException("Invalid physical position at HAPS row " + rows); }
            if (chromosome == null) chromosome = chrom;
            if (!chromosome.equals(chrom) || bp < 0 || bp < previousBp)
                throw new IOException("Supply one chromosome sorted by nondecreasing physical position. Check HAPS row " + rows);
            previousBp = bp;
            if (fields.nextToken().length() != 1 || fields.nextToken().length() != 1)
                throw new IOException("g2 reads two single-character allele labels. Recode the labels while preserving the phased 0/1 calls at HAPS row " + rows);
            int n = 0, ones = 0;
            while (fields.hasMoreTokens()) {
                String entry = fields.nextToken();
                for (int i = 0; i < entry.length(); i++) {
                    char a = entry.charAt(i);
                    if (a != '0' && a != '1') throw new IOException("Only phased 0 and 1 alleles are supported at HAPS row " + rows);
                    if (n == haplotypes) throw new IOException("Too many haplotypes for the sample file at HAPS row " + rows);
                    alleles[n++] = a == '1';
                    if (a == '1') ones++;
                }
            }
            if (n != haplotypes) throw new IOException("Haplotype count differs from twice the sample count at HAPS row " + rows);
            double cm = centimorgans(bp);
            float frequency = (float) ones / haplotypes;
            if (frequency < minimumMaf || frequency > 1f-minimumMaf) continue;
            if (count == 0) { firstBp = bp; firstCm = cm; }
            long bit = 1L << count;
            for (int i=0; i<n; i++) if (alleles[i]) code[i] |= bit;
            retained++;
            if (++count == Long.SIZE) return new Word(words++,firstBp,bp,firstCm,cm,code);
        }
        if (count > 0) trailing = count;
        return null;
    }

    @Override public void close() throws IOException { haps.close(); }
}
