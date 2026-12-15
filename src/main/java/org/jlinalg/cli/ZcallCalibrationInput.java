/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.Map;
import org.apache.commons.csv.CSVRecord;

/** Per-marker statistics for the report and EGT branches of zCall. */
final class ZcallCalibrationInput {
    record Homo(int n, double x, double y, double sx, double sy) {}
    record Site(String id, int ab, Homo aa, Homo bb) {
        int called() { return Math.addExact(Math.addExact(aa.n, ab), bb.n); }
    }
    interface Consumer { void accept(Site site, ZcallReport report) throws IOException; }

    private ZcallCalibrationInput() {}

    static void reports(Path path, Consumer consumer) throws IOException {
        try (ZcallReport in = new ZcallReport(path)) {
            int size = in.samples().size();
            while (in.next()) {
                double[][] sums = new double[2][2];
                int[] n = new int[2];
                int ab = 0;
                for (int i = 0; i < size; i++) {
                    String gt = in.genotype(i);
                    if (gt.equals("AB")) ab++;
                    int group = homozygote(gt);
                    if (group < 0) continue;
                    double x = in.x(i), y = in.y(i);
                    if (!Double.isFinite(x) || !Double.isFinite(y))
                        throw new IOException("Provide finite normalized X and Y for called homozygote at " + in.marker()
                                + ", sample " + in.samples().get(i));
                    n[group]++;
                    sums[group][0] += x;
                    sums[group][1] += y;
                }
                for (int g = 0; g < 2; g++) for (int k = 0; k < 2; k++) sums[g][k] /= n[g];
                double[][] ss = new double[2][2];
                for (int i = 0; i < size; i++) {
                    int g = homozygote(in.genotype(i));
                    if (g < 0) continue;
                    double dx = in.x(i) - sums[g][0], dy = in.y(i) - sums[g][1];
                    ss[g][0] += dx * dx;
                    ss[g][1] += dy * dy;
                }
                Homo[] h = new Homo[2];
                for (int g = 0; g < 2; g++) h[g] = new Homo(n[g], sums[g][0], sums[g][1],
                        n[g] < 2 ? Double.NaN : Math.sqrt(ss[g][0] / (n[g] - 1)),
                        n[g] < 2 ? Double.NaN : Math.sqrt(ss[g][1] / (n[g] - 1)));
                consumer.accept(new Site(in.marker(), ab, h[0], h[1]), in);
            }
        }
    }

    private static int homozygote(String gt) {
        return switch (gt) { case "AA" -> 0; case "BB" -> 1; default -> -1; };
    }

    private static int[] indices(Map<String,Integer> names, String group) throws IOException {
        String[] fields = {"n", "r_mean", "theta_mean", "r_dev", "theta_dev"};
        int[] idx = new int[fields.length];
        for (int i = 0; i < idx.length; i++) idx[i] = GenomeStudioInputs.require(names, group + "_" + fields[i]);
        return idx;
    }

    static void clusters(Path path, Consumer consumer) throws IOException {
        try (var reader = GwasE2gTsv.open(path)) {
            var header = GenomeStudioInputs.header(reader, path);
            int id = GenomeStudioInputs.require(header.names(), "marker");
            int ab = GenomeStudioInputs.require(header.names(), "ab_n");
            int[] aaFields = indices(header.names(), "aa");
            int[] bbFields = indices(header.names(), "bb");
            try (var csv = header.format().parse(reader)) {
                for (var row : csv) {
                    if (row.size() != header.names().size()) throw new IOException("Wrong EGT column count at record " + row.getRecordNumber());
                    try {
                        var site = new Site(row.get(id), count(row.get(ab)), polar(row, aaFields), polar(row, bbFields));
                        consumer.accept(site, null);
                    } catch (IllegalArgumentException | ArithmeticException e) {
                        throw new IOException("Invalid EGT cluster parameters at " + row.get(id) + ": " + e.getMessage(), e);
                    }
                }
            }
        }
    }

    private static int count(String raw) {
        int n = Integer.parseInt(raw);
        if (n < 0) throw new IllegalArgumentException("negative training count");
        return n;
    }

    private static Homo polar(CSVRecord row, int[] idx) {
        return polar(count(row.get(idx[0])), Double.parseDouble(row.get(idx[1])), Double.parseDouble(row.get(idx[2])),
                Double.parseDouble(row.get(idx[3])), Double.parseDouble(row.get(idx[4])));
    }

    /** The original EGT model propagates independent R and theta variances to the Cartesian axes. */
    static Homo polar(int n, double r, double theta, double sdR, double sdTheta) {
        double halfPi = Math.PI / 2, angle = halfPi * theta;
        double ratio = 1 + Math.tan(angle), cos = Math.cos(angle);
        double dr = 1 / ratio;
        double dt = -(halfPi * r) * Math.pow(ratio, -2) / (cos * cos);
        double vx = dt * dt * (sdTheta * sdTheta) + dr * dr * (sdR * sdR);
        double vy = dt * dt * (sdTheta * sdTheta) + (1 - dr) * (1 - dr) * (sdR * sdR);
        double x = r / ratio;
        return new Homo(n, x, r - x, Math.sqrt(vx), Math.sqrt(vy));
    }
}
