/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.jlinalg.genetics.PlinkBedDataset.Sample;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** The low bit of each two-bit BED sample stores membership in the corresponding mask. */
final class PlinkMissingCalls {
    private static final long EVEN = 0x5555555555555555L;
    private final long[] cases, controls, males;
    private int caseCount, controlCount, maleCases, maleControls;

    private PlinkMissingCalls(int n) {
        int words = (n + 31) >>> 5;
        cases = new long[words];
        controls = new long[words];
        males = new long[words];
    }

    static PlinkMissingCalls read(List<Sample> samples, Path fam, Path dir, boolean zeroOne,
                                  boolean allowNoSex, List<String> warnings) throws IOException {
        var panel = new PlinkMissingCalls(samples.size());
        int index = 0, noSex = 0, noPhenotype = 0;
        try (var in = Files.newBufferedReader(fam);
             var ledger = output(dir,"samples.tsv","FAM_ROW","FID","IID","SEX","FOUNDER","STATUS")) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] f = line.strip().split("[ \\t]+");
                Sample sample = samples.get(index);
                if (f.length != 6 || !sample.familyId().equals(f[0]) || !sample.individualId().equals(f[1]))
                    throw new IOException("Changed FAM identity at row " + (index + 1));
                boolean absent = f[5].equals("-9") || f[5].equals("NA") || (!zeroOne && f[5].equals("0"));
                boolean affected = f[5].equals(zeroOne ? "1" : "2");
                if (!absent && !affected && !f[5].equals(zeroOne ? "0" : "1"))
                    throw new IOException("Check --binary-coding and FAM phenotype at row " + (index + 1));
                String status;
                if (absent) {
                    noPhenotype++;
                    status = "NO_PHENOTYPE";
                } else if (sample.sex() == 0 && !allowNoSex) {
                    noSex++;
                    status = "UNKNOWN_SEX";
                } else {
                    panel.include(index, affected, sample.sex() == 1);
                    status = affected ? "CASE" : "CONTROL";
                }
                ledger.printRecord(++index, f[0], f[1], sample.sex(), sample.founder(), status);
            }
        }
        if (index != samples.size()) throw new IOException("FAM size changed during the scan");
        if (noSex + noPhenotype > 0)
            warnings.add("WARNING. Excluded " + noPhenotype + " missing phenotypes and " + noSex
                    + " additional unknown-sex samples from the test. Check samples.tsv and the FAM coding.");
        if (panel.caseCount == 0 || panel.controlCount == 0)
            throw new VariantScoreAnalysis.Unavailable("Supply both eligible cases and controls. Check FAM sex and --binary-coding");
        return panel;
    }

    private void include(int index, boolean affected, boolean male) {
        long bit = 1L << (2 * (index & 31));
        int word = index >>> 5;
        if (affected) {
            cases[word] |= bit;
            caseCount++;
            if (male) maleCases++;
        } else {
            controls[word] |= bit;
            controlCount++;
            if (male) maleControls++;
        }
        if (male) males[word] |= bit;
    }

    record Counts(int a, int b, int nCase, int nControl) {
        String status() {
            if (nCase == 0 || nControl == 0) return "NO_GROUP";
            if (a + b == 0) return "NO_MISSING";
            return a + b == nCase + nControl ? "ALL_MISSING" : "OK";
        }
    }

    Counts count(byte[] row, int chr) {
        boolean y = chr == 24;
        int a = 0, b = 0;
        ByteBuffer input = ByteBuffer.wrap(row).order(ByteOrder.LITTLE_ENDIAN);
        for (int i = 0; i < cases.length; i++) {
            long word;
            if (input.remaining() >= Long.BYTES) word = input.getLong();
            else {
                word = 0;
                for (int shift = 0; input.hasRemaining(); shift += 8)
                    word |= (input.get() & 255L) << shift;
            }
            // BED 01 is missing. A male 10 (heterozygote) on X or Y is also missing.
            long lo = word & EVEN, hi = (word >>> 1) & EVEN;
            long missing = lo & ~hi;
            if (chr == 23 || y) missing |= hi & ~lo & males[i];
            if (y) missing &= males[i];
            a += Long.bitCount(missing & cases[i]);
            b += Long.bitCount(missing & controls[i]);
        }
        return new Counts(a, b, y ? maleCases : caseCount, y ? maleControls : controlCount);
    }
}
