/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.List;
import org.jlinalg.genetics.GctaHardcallGrm.SampleId;

/** PLINK --recode12 --transpose text, in literal TFAM row order. */
final class EmmaxTped {
    static final byte MISSING = 3;

    private EmmaxTped() {}

    static List<SampleId> samples(Path tfam) throws IOException {
        var samples = new ArrayList<SampleId>();
        var seen = new HashSet<SampleId>();
        try (var reader = FollowupSupport.textReader(tfam)) {
            String line;
            while ((line = reader.readLine()) != null) {
                String[] fields = line.strip().split("[ \\t]+");
                int lineNumber = samples.size() + 1;
                if (fields.length != 6)
                    throw new IOException("TFAM row " + lineNumber + " needs six pedigree fields");
                var sample = new SampleId(fields[0], fields[1]);
                if (!seen.add(sample))
                    throw new IOException("Duplicate FID/IID at TFAM row " + lineNumber + ": "
                            + sample.familyId() + " " + sample.individualId());
                samples.add(sample);
            }
        }
        if (samples.isEmpty()) throw new IOException("Empty TFAM: supply the ordered sample roster");
        return List.copyOf(samples);
    }

    static Reader markers(Path tped, int sampleCount) throws IOException {
        return new Reader(tped, sampleCount, false);
    }

    static Reader quantitativeMarkers(Path tped, int sampleCount) throws IOException {
        return new Reader(tped, sampleCount, true);
    }

    /** Reuses its dosage buffer between rows. Values 0..2 count allele 2 and 3 means 0/0. */
    static final class Reader implements AutoCloseable {
        private final BufferedReader input;
        private final byte[] dosages;
        private final int sampleCount;
        private double[] values;
        private String line;
        private int offset;
        private long lineNumber;
        private String chromosome;
        private String markerId;

        private Reader(Path file, int sampleCount, boolean quantitative) throws IOException {
            if (sampleCount < 1) throw new IllegalArgumentException("A nonempty TFAM roster is required");
            this.sampleCount = sampleCount;
            dosages = quantitative ? null : new byte[sampleCount];
            if (quantitative) values = new double[sampleCount];
            input = FollowupSupport.textReader(file);
        }

        boolean next() throws IOException {
            line = input.readLine();
            if (line == null) return false;
            lineNumber++;
            offset = 0;
            chromosome = header();
            markerId = header();
            header(); // genetic distance
            header(); // base-pair position
            if (dosages == null) {
                for (int i = 0; i < sampleCount; i++) values[i] = quantitative(i);
            } else {
                for (int i = 0; i < sampleCount; i++) {
                    int first = allele(i), second = allele(i);
                    if ((first == 0) != (second == 0))
                        throw invalid("partial diploid call for sample " + (i + 1) + "; encode missing as 0 0");
                    dosages[i] = first == 0 ? MISSING : (byte) (first + second - 2);
                }
            }
            if (start() < line.length())
                throw invalid("more fields than expected for the " + sampleCount + " TFAM samples");
            return true;
        }

        private String header() throws IOException {
            int start = start();
            if (start == line.length()) throw invalid("expected four TPED marker fields before diploid genotypes");
            while (offset < line.length() && !separator(line.charAt(offset))) offset++;
            return line.substring(start, offset);
        }

        private int allele(int sample) throws IOException {
            int start = start();
            if (start == line.length())
                throw invalid("missing allele field for sample " + (sample + 1) + "; check TPED/TFAM dimensions");
            int value = line.charAt(offset++) - '0';
            if (value < 0 || value > 2 || (offset < line.length() && !separator(line.charAt(offset))))
                throw invalid("expected a single 0, 1 or 2 allele at sample " + (sample + 1)
                        + "; supply PLINK --recode12 --transpose diploid genotypes");
            return value;
        }

        private double quantitative(int sample) throws IOException {
            int start = start();
            if (start == line.length()) throw invalid("missing quantitative field for sample " + (sample + 1));
            while (offset < line.length() && !separator(line.charAt(offset))) offset++;
            String token = line.substring(start,offset);
            if (token.equals("NA") || token.equals("N") || token.equals("?")) return Double.NaN;
            char last = token.charAt(token.length() - 1);
            try {
                // Accept complete numeric fields. Reject the Java-only f/d suffixes and nonfinite values.
                if (last != '.' && (last < '0' || last > '9')) throw new NumberFormatException();
                double value = Double.parseDouble(token);
                if (!Double.isFinite(value)) throw new NumberFormatException();
                if (value == -1e99) throw invalid("sample " + (sample + 1)
                        + " uses EMMAX's reserved -1e99 sentinel; use NA for a missing measurement");
                return value;
            } catch (NumberFormatException failure) {
                throw invalid("expected a finite quantitative value or NA, N, ? for sample " + (sample + 1));
            }
        }

        private static boolean separator(char value) { return value == ' ' || value == '\t'; }

        private int start() {
            while (offset < line.length() && separator(line.charAt(offset))) offset++;
            return offset;
        }

        private IOException invalid(String detail) { return new IOException("TPED row " + lineNumber + ": " + detail); }
        String chromosome() { return chromosome; }
        String markerId() { return markerId; }
        long lineNumber() { return lineNumber; }
        byte[] dosages() {
            if (dosages == null) throw new IllegalStateException("Quantitative markers have no hardcall dosages");
            return dosages;
        }
        /** Complete association predictor row, with Double.NaN for missing. Reused on the next read. */
        double[] values() {
            if (dosages != null) {
                if (values == null) values = new double[sampleCount];
                for (int i = 0; i < sampleCount; i++)
                    values[i] = dosages[i] == MISSING ? Double.NaN : dosages[i];
            }
            return values;
        }
        @Override public void close() throws IOException { input.close(); }
    }
}
