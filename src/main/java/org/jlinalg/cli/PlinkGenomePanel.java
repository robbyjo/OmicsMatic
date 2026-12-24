/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.genetics.PlinkBedDataset;
import static org.jlinalg.cli.FollowupSupport.textReader;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Transpose a marker-major BED once. Each sample uses two bits per input marker. */
final class PlinkGenomePanel {
    private final long[][] low, high;
    private final int[] next;
    private final PlinkGenomeIbd frequencies = new PlinkGenomeIbd();
    final PlinkGenomeIbd.Moments moments;

    PlinkGenomePanel(PlinkBedDataset bed, Path bim, int[] index, PlinkGenome.Options settings,
                     Map<String,Object> manifest, List<String> warnings) throws IOException {
        int size = Math.toIntExact(bed.variantCount());
        int words = (size + 63) >>> 6;
        long bytes = (16L * words + 64L) * index.length + 4L * size;
        Runtime vm = Runtime.getRuntime();
        if (bytes > (vm.maxMemory() - vm.totalMemory() + vm.freeMemory()) * 0.75)
            throw new IOException("Need about " + ((bytes + 1048575) >>> 20)
                    + " MiB for the packed panel plus working space. Increase java -Xmx or LD-prune the panel");
        manifest.put("estimated_panel_bytes", bytes);
        next = new int[size];
        low = new long[index.length][words];
        high = new long[index.length][words];
        boolean[] eligible = new boolean[index.length];
        int contributors = 0;
        for (int i = 0; i < index.length; i++) {
            eligible[i] = settings.nonfounders() || bed.samples().get(index[i]).founder();
            if (eligible[i]) contributors++;
        }
        manifest.put("frequency_samples", contributors);
        manifest.put("samples", index.length);
        manifest.put("markers", size);
        int row = 0, chromosome = 0, previous = 0, pending = 0;
        int unlabeled = 0;
        try (var reader = textReader(bim)) {
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                var fields = PlinkProfileInputs.SPACE.split(line.strip());
                if (fields.length != 6 || row >= size) throw new IOException("Check BIM rows and columns");
                int chr = Integer.parseInt(fields[0]), bp = Integer.parseInt(fields[3]);
                if (chr < 1 || chr > 22 || !fields[0].equals(Integer.toString(chr)) || bp < 0
                        || chr < chromosome || (chr == chromosome && bp < previous))
                    throw new IOException("Supply sorted human autosomes 1..22 at BIM row " + (row + 1));
                if (unknown(fields[4]) || unknown(fields[5])) unlabeled++;
                else if (fields[4].equalsIgnoreCase(fields[5]))
                    throw new IOException("Same nonmissing allele twice at BIM row " + (row + 1));
                // Store BP until the first eligible later site is known, then replace it with that index.
                while (pending < row && (chr != chromosome || (long)bp - next[pending] > settings.gap()))
                    next[pending++] = row;
                next[row] = bp;
                chromosome = chr;
                previous = bp;
                transpose(row, bed.readPackedRow(row), index, eligible);
                row++;
            }
        }
        if (row != size) throw new IOException("BIM row count changed");
        Arrays.fill(next, pending, size, size);
        if (unlabeled > 0) warnings.add(unlabeled + " BIM rows have missing allele labels. "
                + "Verify the original calls. IBS compares genotype codes within each marker.");
        manifest.put("unlabeled", unlabeled);
        moments = frequencies.mean();
    }

    private static boolean unknown(String allele) { return allele.equals("0") || allele.equals("."); }

    private void transpose(int row, byte[] packed, int[] index, boolean[] eligible) {
        int copies = 0, a2 = 0;
        int w = row >>> 6;
        long bit = 1L << (row & 63);
        for (int i = 0; i < index.length; i++) {
            int s = index[i];
            int raw = (packed[s >>> 2] >>> ((s & 3) * 2)) & 3;
            if (raw == 1) continue;
            // (low,high) = (1,0) for A1/A1, (1,1) for HET, (0,1) for A2/A2.
            // Missing genotypes and final word padding both remain (0,0).
            if (raw != 3) low[i][w] |= bit;
            if (raw != 0) high[i][w] |= bit;
            if (eligible[i]) {
                copies += 2;
                if (raw != 0) a2 += raw - 1;
            }
        }
        frequencies.add(copies, a2);
    }

    void summary(Path dir, List<String> warnings) throws IOException {
        try (var table = output(dir, "expectations.tsv", "INFORMATIVE", "FIXED", "TOO_FEW_COPIES",
                "E00", "E01", "E02", "E11", "E12")) {
            table.printRecord(frequencies.informative, frequencies.fixed, frequencies.tooFew,
                    moments.e00(), moments.e01(), moments.e02(), moments.e11(), moments.e12());
        }
        if (frequencies.fixed + frequencies.tooFew > 0)
            warnings.add(frequencies.fixed + " fixed markers and " + frequencies.tooFew
                    + " with fewer than four frequency-cohort alleles were omitted from expectations. "
                    + "Like PLINK they still count toward pairwise IBS when jointly called. Check marker QC.");
    }

    record Counts(int n, int zero, int one) {
        int two() { return n - zero - one; }
    }

    Counts counts(int i, int j) {
        long[] a = low[i], b = high[i], c = low[j], d = high[j];
        int n = 0, zero = 0, one = 0;
        for (int k = 0; k < a.length; k++) {
            long joint = (a[k] | b[k]) & (c[k] | d[k]);
            n += Long.bitCount(joint);
            zero += Long.bitCount(joint & (a[k] ^ c[k]) & (b[k] ^ d[k]));
            one += Long.bitCount(joint & ((a[k] & b[k]) ^ (c[k] & d[k])));
        }
        return new Counts(n, zero, one);
    }

    record Concordance(int opposite, int sharedHet) {}

    /** Count retained PPC events. The physical gap resets at each chromosome. */
    Concordance thin(int i, int j) {
        long[] a = low[i], b = high[i], c = low[j], d = high[j];
        int hom = 0, het = 0;
        for (int cursor = 0; cursor < next.length;) {
            int k = cursor >>> 6;
            long bothHet = a[k] & b[k] & c[k] & d[k];
            long opposite = (a[k] | b[k]) & (c[k] | d[k]) & (a[k] ^ c[k]) & (b[k] ^ d[k]);
            long events = (bothHet | opposite) & (-1L << (cursor & 63));
            if (events == 0) {
                cursor = (k + 1) << 6;
            } else {
                int bit = Long.numberOfTrailingZeros(events);
                if ((bothHet & (1L << bit)) == 0) hom++; else het++;
                cursor = next[(k << 6) + bit];
            }
        }
        return new Concordance(hom, het);
    }
}
