/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

/** Keeps selected-pair dosages and uses the full sample panel for allele counts and LD. */
final class IbdseqPanel {
    record Pair(String first, String second) {}
    record SamplePair(String first, String second, int left, int right) {}
    record Region(String chrom, int start, int end) {
        static Region parse(String text) {
            if (text == null) return new Region(null, 0, Integer.MAX_VALUE);
            text = text.strip();
            if (text.isEmpty()) throw new IllegalArgumentException("Empty chromosome interval");
            int colon = text.lastIndexOf(':');
            if (colon < 0) return new Region(text, 0, Integer.MAX_VALUE);
            String contig = text.substring(0, colon);
            if (!contig.isEmpty() && colon == text.length() - 1) return new Region(contig, 0, Integer.MAX_VALUE);
            String[] limits = text.substring(colon + 1).split("-", -1);
            if (contig.isEmpty() || limits.length != 2 || (limits[0].isEmpty() && limits[1].isEmpty())
                    || !limits[0].matches("[0-9]*") || !limits[1].matches("[0-9]*"))
                throw new IllegalArgumentException("Expected --chrom CHR or CHR:START-END");
            int start = limits[0].isEmpty() ? 0 : Integer.parseInt(limits[0]);
            int end = limits[1].isEmpty() ? Integer.MAX_VALUE : Integer.parseInt(limits[1]);
            if (end < start) throw new IllegalArgumentException("Invalid chromosome interval");
            return new Region(contig, start, end);
        }
    }
    static final class Marker {
        final String chrom, id, ref, alt, allele;
        final int position, minorIndex, copies, calledAlleles;
        final float frequency;
        final byte[] doses;
        boolean correlated;
        Marker(String[] fields, int position, String[] alleles, int minor, int copies, int called, byte[] doses) {
            this.chrom = fields[0];
            this.id = fields[2];
            this.ref = fields[3];
            this.alt = fields[4];
            this.position = position;
            this.minorIndex = minor;
            this.allele = alleles[minor];
            this.copies = copies;
            this.calledAlleles = called;
            this.frequency = copies / (float) called;
            this.doses = doses;
        }
    }
    record Data(List<Marker> markers, List<SamplePair> pairs, int panelSamples, int belowFrequency,
                String chromosome, int correlated) {}
    private record WindowMarker(Marker marker, float majorFrequency, byte[] majorDoses) {}
    private record Layout(int[] columns, int[] selected, List<SamplePair> pairs) {}
    private IbdseqPanel() {}

    static List<Pair> pairs(Path file) throws IOException {
        var pairs = new ArrayList<Pair>();
        var seen = new HashSet<Pair>();
        try (var table = new GwasE2gTsv(file, "sample1", "sample2")) {
            while (table.next()) {
                String a = table.get("sample1"), b = table.get("sample2");
                if (a.isBlank() || b.isBlank()) throw new IOException("Blank sample identifier in --pairs");
                var key = a.compareTo(b) <= 0 ? new Pair(a,b) : new Pair(b,a);
                if (!seen.add(key)) throw new IOException("Repeated unordered sample pair " + a + " / " + b);
                pairs.add(new Pair(a,b));
            }
        }
        if (pairs.isEmpty()) throw new IOException("--pairs contains no sample pairs");
        return pairs;
    }

    private static Layout layout(String header, Set<String> excluded, List<Pair> requested) throws IOException {
        String[] columns = header.split("\t", -1);
        if (columns.length < 10 || !columns[8].equals("FORMAT")) throw new IOException("Expected a genotyped VCF with FORMAT and sample columns");
        var panel = new LinkedHashMap<String,Integer>();
        var sourceColumns = new ArrayList<Integer>();
        for (int i = 9; i < columns.length; i++) {
            if (excluded.contains(columns[i])) continue;
            if (columns[i].isBlank() || panel.putIfAbsent(columns[i], panel.size()) != null)
                throw new IOException("Empty or duplicated VCF sample name");
            sourceColumns.add(i);
        }
        var selected = new LinkedHashMap<String,Integer>();
        var pairs = new ArrayList<SamplePair>();
        for (var pair : requested) {
            if (!panel.containsKey(pair.first) || !panel.containsKey(pair.second))
                throw new IOException("A sample in --pairs is absent from the retained VCF panel: " + pair.first + " / " + pair.second);
            int a = selected.computeIfAbsent(pair.first, k -> selected.size());
            int b = selected.computeIfAbsent(pair.second, k -> selected.size());
            pairs.add(new SamplePair(pair.first, pair.second, a, b));
        }
        return new Layout(sourceColumns.stream().mapToInt(i -> i).toArray(),
                selected.keySet().stream().mapToInt(panel::get).toArray(), pairs);
    }

    private static int allele(String gt, int start, int end, int count) throws IOException {
        if (end == start + 1 && gt.charAt(start) == '.') return -1;
        int value;
        try { value = Integer.parseInt(gt, start, end, 10); }
        catch (NumberFormatException ex) { throw new IOException("Invalid diploid GT allele", ex); }
        if (value < 0 || value >= count) throw new IOException("GT allele index outside REF/ALT list");
        return value;
    }

    private static void decode(String sample, int i, byte[] left, byte[] right, int[] counts) throws IOException {
        if (sample.equals(".")) { left[i] = -1; right[i] = -1; return; }
        int end = sample.indexOf(':');
        if (end < 0) end = sample.length();
        int split = 0;
        while (split < end && sample.charAt(split) != '|' && sample.charAt(split) != '/') split++;
        if (split == end) throw new IOException("IBDseq requires diploid genotypes (GT)");
        int a = allele(sample, 0, split, counts.length), b = allele(sample, split + 1, end, counts.length);
        if (a >= 0) counts[a]++;
        if (b >= 0) counts[b]++;
        left[i] = (byte)a;
        right[i] = (byte)b;
    }

    private static int mostFrequent(int[] counts, int skip) {
        int best = -1;
        for (int i = 0; i < counts.length; i++)
            if (i != skip && (best == -1 || counts[i] > counts[best])) best = i;
        return best;
    }

    private static byte dose(byte[] left, byte[] right, int sample, int allele) {
        int a = left[sample], b = right[sample];
        return (byte)(a < 0 || b < 0 ? -1 : (a == allele ? 1 : 0) + (b == allele ? 1 : 0));
    }

    private static WindowMarker marker(String[] fields, int pos, Layout layout, int minCopies) throws IOException {
        if (!fields[8].equals("GT") && !fields[8].startsWith("GT:"))
            throw new IOException("IBDseq requires GT as the first FORMAT field at " + fields[0] + ":" + pos);
        String[] alts = fields[4].equals(".") ? new String[0] : fields[4].split(",", -1);
        String[] alleles = new String[alts.length + 1];
        alleles[0] = fields[3];
        System.arraycopy(alts, 0, alleles, 1, alts.length);
        if (alleles.length > 127) throw new IOException("Allele count exceeds the legacy caller's signed-byte range");
        int[] counts = new int[alleles.length];
        int n = layout.columns.length;
        byte[] left = new byte[n], right = new byte[n];
        for (int i = 0; i < n; i++) decode(fields[layout.columns[i]], i, left, right, counts);
        int major = mostFrequent(counts, -1), minor = mostFrequent(counts, major);
        if (minor == -1 || counts[minor] < minCopies) return null;
        int called = Arrays.stream(counts).sum();
        byte[] observed = new byte[layout.selected.length];
        for (int i = 0; i < observed.length; i++) observed[i] = dose(left, right, layout.selected[i], minor);
        byte[] majorDoses = new byte[n];
        for (int i = 0; i < n; i++) majorDoses[i] = dose(left, right, i, major);
        return new WindowMarker(new Marker(fields, pos, alleles, minor, counts[minor], called, observed),
                counts[major] / (float) called, majorDoses);
    }

    private static double rSquared(byte[] a, byte[] b) {
        int n = 0, sa = 0, sb = 0, saa = 0, sbb = 0, sab = 0;
        for (int i = 0; i < a.length; i++) {
            int x = a[i], y = b[i];
            if (x < 0 || y < 0) continue;
            n++; sa += x; sb += y; saa += x*x; sbb += y*y; sab += x*y;
        }
        double count = n;
        double meanA = sa / count, meanB = sb / count, cov = sab / count - meanA * meanB;
        return cov * cov / ((saa / count - meanA * meanA) * (sbb / count - meanB * meanB));
    }

    private static void prune(Deque<WindowMarker> recent, WindowMarker candidate, int radius, float threshold) {
        if (radius == 0) return;
        for (var it = recent.descendingIterator(); it.hasNext();) {
            var old = it.next();
            if (old.marker.correlated || !(rSquared(old.majorDoses, candidate.majorDoses) > threshold)) continue;
            if (candidate.majorFrequency > old.majorFrequency) old.marker.correlated = true;
            else { candidate.marker.correlated = true; break; }
        }
        recent.addLast(candidate);
        if (recent.size() > radius) recent.removeFirst();
    }

    private static boolean excluded(Set<String> exclude, String[] fields, int pos) {
        if (exclude.isEmpty()) return false;
        if (exclude.contains(fields[0] + ":" + pos)) return true;
        for (String id : fields[2].split(";")) if (!id.equals(".") && exclude.contains(id)) return true;
        return false;
    }

    static Data read(Path path, List<Pair> pairs, Region region, Set<String> excludedSamples,
                     Set<String> excludedMarkers, int minCopies, int window, float maxR2) throws IOException {
        var markers = new ArrayList<Marker>();
        var recent = new ArrayDeque<WindowMarker>();
        String chrom = region.chrom;
        int low = 0, prev = 0;
        boolean entered = false;
        try (var in = GwasE2gTsv.open(path)) {
            String line;
            while ((line = in.readLine()) != null && line.startsWith("##")) { /* skip VCF metadata */ }
            if (line == null || !line.startsWith("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\t"))
                throw new IOException("Missing VCF column header");
            int width = line.split("\t", -1).length;
            var layout = layout(line, excludedSamples, pairs);
            while ((line = in.readLine()) != null) {
                String[] fields = line.split("\t", -1);
                if (fields.length != width) throw new IOException("Wrong number of VCF columns");
                if (chrom != null && !chrom.equals(fields[0])) {
                    if (entered) break;
                    continue;
                }
                int pos = Integer.parseInt(fields[1]);
                if (pos < 1) throw new IOException("Invalid VCF position");
                if (pos < region.start || pos > region.end || excluded(excludedMarkers, fields, pos)) continue;
                if (pos < prev) throw new IOException("Unsorted VCF positions on chromosome " + fields[0]);
                prev = pos;
                if (chrom == null) chrom = fields[0];
                entered = true;
                WindowMarker next = marker(fields, pos, layout, minCopies);
                if (next == null) { low++; continue; }
                prune(recent, next, window / 2, maxR2);
                markers.add(next.marker);
            }
            return new Data(markers, layout.pairs, layout.columns.length, low, chrom,
                    (int)markers.stream().filter(m -> m.correlated).count());
        }
    }
}
