/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;

/** Autosomal hard calls with the unextended PLINK 1.9 window rules. */
final class PlinkRohScan {
    record Settings(int window, int windowHet, int windowMissing, double threshold,
                    int minSnps, int minBp, int maxBpPerSnp, int gapBp, int maxHet, double maf) {}
    record Counts(long segments, long retained, long filtered, int shortChromosomes,
                  int partialTails, long noFounderCalls) {}

    private static final class Marker {
        final int position;
        final String name;
        int delta;
        Marker(int position, String name) {
            this.position = position;
            this.name = name;
        }
    }

    private final Settings settings;
    private final List<PlinkBedDataset.Sample> samples;
    private final int n, width;
    private final byte[][] genotypes;
    private final BitSet[] passing;
    private final int[] windowHet, windowMissing, hits, start, het, missing, segmentCounts;
    private final long[] lengths;
    private final ArrayList<Marker> markers = new ArrayList<>();
    private final BufferedWriter segments, coverage;
    private int chromosome, shortChromosomes, partialTails;
    private long retained, noFounderCalls;

    private PlinkRohScan(Settings settings, PlinkBedDataset data,
                         BufferedWriter segments, BufferedWriter coverage) throws IOException {
        this.settings = settings;
        this.samples = data.samples();
        this.segments = segments;
        this.coverage = coverage;
        n = samples.size();
        width = settings.window();
        // One packed call and one hit bit per sample and window slot, plus row objects.
        long estimate = width * (96L + (n + 3) / 4 + 8L * ((n + 63) / 64)) + 40L * n;
        if (estimate > Math.min(1L << 30, Runtime.getRuntime().maxMemory() / 2))
            throw new IOException("Window storage exceeds the scan memory budget. Check sample and window sizes or Java heap");
        genotypes = new byte[width][];
        passing = new BitSet[width];
        for (int i = 0; i < width; ++i) passing[i] = new BitSet(n);
        windowHet = new int[n];
        windowMissing = new int[n];
        hits = new int[n];
        start = new int[n];
        Arrays.fill(start, -1);
        het = new int[n];
        missing = new int[n];
        segmentCounts = new int[n];
        lengths = new long[n];
    }

    static Counts run(Path prefix, Path out, Settings settings) throws IOException {
        try (var dataset = PlinkBedDataset.open(prefix, Set.of());
             var bim = Files.newBufferedReader(Path.of(prefix + ".bim"));
             var segments = Files.newBufferedWriter(out.resolve("segments.tsv"));
             var coverage = Files.newBufferedWriter(out.resolve("markers.tsv"));
             var totals = Files.newBufferedWriter(out.resolve("samples.tsv"))) {
            var scan = new PlinkRohScan(settings, dataset, segments, coverage);
            segments.write("FID\tIID\tCHR\tSNP1\tSNP2\tPOS1\tPOS2\tBP\tKB\tNSNP\tDENSITY\tHOM\tHET\tMISSING\tPHOM\tPHET\n");
            coverage.write("CHR\tSNP\tBP\tNSEG\n");
            totals.write("FID\tIID\tNSEG\tTOTAL_KB\tMEAN_KB\tTOTAL_MB\n");
            scan.read(dataset, bim);
            return scan.totals(dataset.variantCount(), totals);
        }
    }

    private void read(PlinkBedDataset dataset, BufferedReader bim) throws IOException {
        int previous = 0;
        long ordinal = 0;
        for (String line; (line = bim.readLine()) != null;) {
            if (line.isBlank()) continue;
            String[] fields = line.strip().split("\\s+");
            if (fields.length != 6 || !fields[0].matches("(?:[1-9]|1[0-9]|2[0-2])"))
                throw new IOException("Require six BIM fields with autosomes 1 through 22 at marker " + (ordinal + 1));
            int chr = Integer.parseInt(fields[0]);
            long bp = Long.parseLong(fields[3]);
            if (chr < chromosome || bp < 1 || bp > Integer.MAX_VALUE || chr == chromosome && bp <= previous)
                throw new IOException("Require sorted autosomes and strictly increasing positive 32-bit BIM positions at marker " + (ordinal + 1));
            if (chr != chromosome) {
                finishChromosome();
                chromosome = chr;
            }
            previous = (int) bp;
            byte[] row = dataset.readPackedRow(ordinal++);
            if (settings.maf() > 0 && !passesMaf(row)) continue;
            markers.add(new Marker(previous, fields[1]));
            retained++;
            push(row);
        }
        if (ordinal != dataset.variantCount()) throw new IOException("BIM changed during scan");
        finishChromosome();
        if (retained == 0) throw new IOException("All variants were removed by --maf. Check founder genotypes and the frequency threshold");
    }

    private static int call(byte[] row, int sample) {
        return (row[sample >>> 2] >>> ((sample & 3) * 2)) & 3;
    }

    private boolean passesMaf(byte[] row) {
        int copies = 0, chromosomes = 0;
        for (int i = 0; i < n; i++) {
            if (!samples.get(i).founder()) continue;
            int code = call(row, i);
            if (code == 1) continue;
            chromosomes += 2;
            copies += code == 0 ? 2 : code == 2 ? 1 : 0;
        }
        // PLINK retains these rows under --maf. Never turn an absent call into a genotype.
        if (chromosomes == 0) {
            noFounderCalls++;
            return true;
        }
        // The PLINK filter applies a relative tolerance to the cutoff. An
        // absolute tolerance here could admit a monomorphic marker.
        return Math.min(copies, chromosomes - copies) / (double) chromosomes
                >= settings.maf() * (1.0 - 0x1.0p-44);
    }

    // Once the right edge arrives, no future window can change the left marker's eligibility.
    private void push(byte[] row) throws IOException {
        int index = markers.size() - 1;
        genotypes[index % width] = row;
        for (int i = 0; i < n; i++) {
            int code = call(row, i);
            if (code == 2) windowHet[i]++;
            if (code == 1) windowMissing[i]++;
        }
        int left = index + 1 - width;
        if (left >= 0) evaluate(left, true);
    }

    private void evaluate(int index, boolean fullWindow) throws IOException {
        int slot = index % width;
        BitSet previous = passing[slot];
        byte[] row = genotypes[slot];
        // PLINK counts down remaining markers in its tail loop, even on short chromosomes.
        int denominator = fullWindow ? Math.min(index + 1, width) : markers.size() - index;
        int required = (int) (denominator * settings.threshold() + 1.0 - 0x1.0p-30);
        boolean gap = index > 0 && markers.get(index).position - markers.get(index - 1).position > settings.gapBp();
        for (int i = 0; i < n; i++) {
            if (previous.get(i)) hits[i]--;
            boolean pass = fullWindow && windowHet[i] <= settings.windowHet()
                    && windowMissing[i] <= settings.windowMissing();
            previous.set(i, pass);
            if (pass) hits[i]++;
            int code = call(row, i);
            if (code == 2) windowHet[i]--;
            if (code == 1) windowMissing[i]--;
            boolean eligible = hits[i] >= required;
            if (start[i] >= 0 && (gap || !eligible || code == 2 && het[i] == settings.maxHet()))
                finishRun(i, index);
            if (!eligible || code == 2 && settings.maxHet() == 0) continue;
            if (start[i] < 0) start[i] = index;
            if (code == 2) het[i]++;
            if (code == 1) missing[i]++;
        }
    }

    private void finishRun(int i, int stop) throws IOException {
        int first = start[i], count = stop - first;
        Marker left = markers.get(first), right = markers.get(stop - 1);
        int bp = right.position - left.position + 1;
        if (count >= settings.minSnps() && bp >= settings.minBp()
                && bp <= (long) count * settings.maxBpPerSnp()) {
            int hom = count - het[i] - missing[i];
            double kb = bp / 1000.0;
            var sample = samples.get(i);
            segments.write(sample.familyId() + "\t" + sample.individualId() + "\t" + chromosome
                    + "\t" + left.name + "\t" + right.name + "\t" + left.position + "\t" + right.position
                    + "\t" + bp + "\t" + kb + "\t" + count + "\t" + (kb / count) + "\t" + hom
                    + "\t" + het[i] + "\t" + missing[i] + "\t" + ((double) hom / count)
                    + "\t" + ((double) het[i] / count) + "\n");
            lengths[i] += bp;
            segmentCounts[i]++;
            // The prefix sum of endpoint changes gives the number of runs covering each marker.
            left.delta++;
            if (stop < markers.size()) markers.get(stop).delta--;
        }
        start[i] = -1;
        het[i] = missing[i] = 0;
    }

    private void finishChromosome() throws IOException {
        int size = markers.size();
        if (size == 0) return;
        if (size < width) {
            shortChromosomes++;
        } else {
            if (size < 2L * width - 1) partialTails++;
            for (int j = size - width + 1; j < size; j++) evaluate(j, false);
            for (int i = 0; i < n; i++) if (start[i] >= 0) finishRun(i, size);
        }
        int active = 0;
        for (Marker m : markers) {
            active += m.delta;
            coverage.write(chromosome + "\t" + m.name + "\t" + m.position + "\t" + active + "\n");
        }
        markers.clear();
        Arrays.fill(windowHet, 0);
        Arrays.fill(windowMissing, 0);
        Arrays.fill(hits, 0);
        for (BitSet bitset : passing) bitset.clear();
    }

    private Counts totals(long total, BufferedWriter totals) throws IOException {
        long runs = 0;
        for (int i = 0; i < n; i++) {
            var s = samples.get(i);
            runs += segmentCounts[i];
            double kb = lengths[i] / 1000.0;
            String mean = segmentCounts[i] == 0 ? "NA" : Double.toString(kb / segmentCounts[i]);
            totals.write(s.familyId() + "\t" + s.individualId() + "\t" + segmentCounts[i]
                    + "\t" + kb + "\t" + mean + "\t" + (lengths[i] / 1_000_000.0) + "\n");
        }
        return new Counts(runs, retained, total - retained, shortChromosomes, partialTails, noFounderCalls);
    }
}
