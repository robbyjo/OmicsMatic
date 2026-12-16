/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

final class PopLdPlotInput {
    final Map<String,PopLdCurve> curves = new LinkedHashMap<>();
    int sampleSize;
    long rows, crossChromosome, missing;
    private final String version;

    PopLdPlotInput(PopLdCurve.Options options, String measure, int sampleSize, String version) {
        this.sampleSize = sampleSize;
        this.version = version;
        if (!measure.equals("dprime")) curves.put("r2", new PopLdCurve(options));
        if (!measure.equals("r2")) curves.put("dprime", new PopLdCurve(options));
    }

    void read(Path file, boolean plink) throws IOException {
        try (BufferedReader in = FollowupSupport.textReader(file)) {
            String header = in.readLine();
            if (header == null) throw new IOException("Empty LD table " + file.getFileName());
            if (plink) readPlink(in, file, header);
            else readStat(in, file, header);
        }
    }

    private void readStat(BufferedReader in, Path file, String header) throws IOException {
        String[] fields = header.strip().split("\\s+");
        int format = fields.length;
        if (!fields[0].equals("#Dist") || (format != 3 && format != 5 && format != 6))
            throw new IOException("Expected a 3-, 5- or 6-column #Dist table in " + file.getFileName());
        if (version.equals("3.26") && format != 6)
            throw new IOException("PopLDdecay 3.26 plotting expects six-column mean statistics. Select a later profile for histogram data");
        if (curves.containsKey("dprime") && format == 3)
            throw new IOException("This file contains r² only. Select --measure r2 or supply D′ statistics");
        String line;
        int row = 1;
        while ((line = in.readLine()) != null) {
            row++;
            String cleaned = line.strip();
            if (cleaned.isEmpty()) continue;
            if (cleaned.startsWith("#")) {
                if (cleaned.startsWith("#2SampleSize")) {
                    String[] meta = cleaned.split("\\s+");
                    long value = nonnegative(meta[meta.length - 1]);
                    if (value == 0 || value > Integer.MAX_VALUE || (sampleSize != 0 && sampleSize != value))
                        throw new IOException("Inconsistent #2SampleSize in " + file.getFileName());
                    sampleSize = (int)value;
                }
                continue;
            }
            try {
                String[] a = cleaned.split("\\s+");
                if (a.length != format) throw new IllegalArgumentException("wrong number of fields");
                long bp = nonnegative(a[0]);
                PopLdCurve r2 = curves.get("r2"), d = curves.get("dprime");
                if (format == 6) {
                    long count = nonnegative(a[5]);
                    if (r2 != null) r2.addSummary(bp, sum(a[3], count), count);
                    if (d != null) {
                        boolean absent = a[4].equals("NA");
                        d.addSummary(bp, absent ? 0 : sum(a[4], count), absent ? 0 : count);
                    }
                } else {
                    if (r2 != null) r2.addValue(bp, unit(a[1]), nonnegative(a[2]));
                    if (d != null) d.addValue(bp, unit(a[3]), nonnegative(a[4]));
                }
                rows++;
            } catch (IllegalArgumentException | ArithmeticException e) {
                throw new IOException("Invalid LD statistics at " + file.getFileName() + " row " + row + ": " + e.getMessage(), e);
            }
        }
    }

    private void readPlink(BufferedReader in, Path file, String header) throws IOException {
        if (curves.containsKey("dprime")) throw new IOException("PLINK pair-table import supports --measure r2");
        List<String> names = Arrays.asList(header.strip().replaceFirst("^#", "").split("\\s+"));
        int ca = column(names, "CHR_A", "CHROM_A"), cb = column(names, "CHR_B", "CHROM_B");
        int pa = column(names, "BP_A", "POS_A"), pb = column(names, "BP_B", "POS_B");
        int r = column(names, "R2", "UNPHASED_R2", "PHASED_R2");
        String line;
        int row = 1;
        while ((line = in.readLine()) != null) {
            row++;
            if (line.isBlank()) continue;
            String[] a = line.strip().split("\\s+");
            if (a.length != names.size()) throw new IOException("PLINK column count differs at " + file.getFileName() + " row " + row);
            if (!a[ca].equals(a[cb])) { crossChromosome++; continue; }
            if (a[r].equals(".") || a[r].equals("NA") || a[r].equalsIgnoreCase("nan")) { missing++; continue; }
            try {
                long bp = Math.abs(nonnegative(a[pa]) - nonnegative(a[pb]));
                curves.get("r2").addValue(bp, unit(a[r]), 1);
                rows++;
            } catch (IllegalArgumentException | ArithmeticException e) {
                throw new IOException("Invalid PLINK pair in " + file.getFileName() + " at row " + row + ": " + e.getMessage(), e);
            }
        }
    }

    private static int column(List<String> names, String... accepted) throws IOException {
        int found = -1;
        for (String candidate : accepted) {
            if (!names.contains(candidate)) continue;
            if (found >= 0 || names.indexOf(candidate) != names.lastIndexOf(candidate))
                throw new IOException("Ambiguous PLINK column for " + accepted[0]);
            found = names.indexOf(candidate);
        }
        if (found < 0) throw new IOException("Missing PLINK column " + String.join(" or ", accepted));
        return found;
    }

    private static long nonnegative(String s) {
        long v = Long.parseLong(s);
        if (v < 0) throw new IllegalArgumentException("negative position or count");
        return v;
    }

    private static double unit(String s) {
        double v = Double.parseDouble(s);
        if (!Double.isFinite(v) || v < 0 || v > 1) throw new IllegalArgumentException("LD value outside [0,1]");
        return v;
    }

    private static double sum(String s, long n) {
        double v = Double.parseDouble(s);
        if (!Double.isFinite(v) || v < 0 || v > n + 1e-6) throw new IllegalArgumentException("LD sum outside [0, pair count]");
        return v;
    }
}
