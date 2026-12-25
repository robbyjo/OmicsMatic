/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import static org.jlinalg.cli.FollowupSupport.textReader;
import org.jlinalg.cli.PredixcanBgen.Sample;

/** Stream dosage rows or VCF calls aligned to an explicit sample axis. */
final class PredixcanInput {
    private PredixcanInput() {}
    private static final Pattern SPACE = Pattern.compile("\\s+");
    private static final Pattern GT = Pattern.compile("[01.][/|][01.]");
    private static final String VCF = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";

    static List<Sample> pairs(Path path) throws IOException {
        var samples = new ArrayList<Sample>();
        try (var in = textReader(path)) {
            for (String s; (s = in.readLine()) != null;) {
                String[] f = s.split("\t", -1);
                if (f.length != 2 || f[0].isBlank() || f[1].isBlank() || s.equals("FID\tIID"))
                    throw new IOException("Expected a headerless, tab-separated FID and IID file");
                samples.add(new Sample(f[0], f[1]));
            }
        }
        return samples;
    }

    private static List<Sample> header(BufferedReader in) throws IOException {
        String s;
        while ((s = in.readLine()) != null && s.startsWith("##")) { /* skip metadata */ }
        if (s == null || !s.startsWith(VCF)) throw new IOException("Expected a VCF header with sample names");
        var samples = new ArrayList<Sample>();
        for (var id : s.substring(VCF.length()).split("\t", -1)) {
            if (id.isBlank() || id.equals(".")) throw new IOException("Missing VCF sample ID");
            samples.add(new Sample(id, id));
        }
        return samples;
    }

    static List<Sample> samples(Path vcf) throws IOException {
        try (var input = textReader(vcf)) { return header(input); }
    }

    private static double dosage(String s) throws IOException {
        if (s.equalsIgnoreCase("NaN")) return Double.NaN;
        double x = Double.parseDouble(s);
        if (!(x >= 0 && x <= 2)) throw new IOException("Expected diploid dosage in [0,2] or NaN");
        return x;
    }

    static void text(Path path, int samples, PredixcanScore score) throws IOException {
        try (var in = textReader(path)) {
            for (String line; (line = in.readLine()) != null;) {
                String[] f = SPACE.split(line.strip(), 7);
                if (f.length != 7) throw new IOException("Expected CHR ID POS A0 A1 FREQ and dosages without a header");
                if (!score.identifiers().contains(f[1])) continue;
                double frequency = Double.parseDouble(f[5]);
                if (Long.parseLong(f[2]) <= 0 || !(frequency >= 0 && frequency <= 1))
                    throw new IOException("Check position and frequency for " + f[1]);
                String[] calls = SPACE.split(f[6]);
                if (calls.length != samples) throw new IOException("Expected " + samples + " dosages for " + f[1]);
                double[] d = new double[samples];
                for (int i = 0; i < samples; i++) d[i] = dosage(calls[i]);
                score.accept(f[1], f[3], f[4], d);
            }
        }
    }

    private static String coordinate(String[] f, Set<String> ids) throws IOException {
        String a = f[3], b = f[4];
        if (!a.matches("[ACGT]+") || !b.matches("[ACGT]+")) return null;
        String chromosome = f[0].startsWith("chr") ? f[0] : "chr" + f[0];
        String prefix = chromosome + "_" + Long.parseLong(f[1]) + "_";
        for (int i = 0; i < 2; i++) {
            String direct = prefix + a + "_" + b + "_b38";
            String swapped = prefix + b + "_" + a + "_b38";
            if (ids.contains(direct)) return direct;
            if (ids.contains(swapped)) return swapped;
            a = new StringBuilder(PredixcanScore.complement(a)).reverse().toString();
            b = new StringBuilder(PredixcanScore.complement(b)).reverse().toString();
        }
        return null;
    }

    static void vcf(Path file, boolean imputed, boolean coordinate, List<Sample> samples,
                    PredixcanScore score, List<String> warnings) throws IOException {
        long incomplete = 0, multi = 0;
        String key = imputed ? "DS" : "GT";
        Set<String> ids = score.identifiers();
        try (var in = textReader(file)) {
            if (!samples.equals(header(in))) throw new IOException("VCF files differ in sample IDs or order");
            for (String line; (line = in.readLine()) != null;) {
                String[] f = line.split("\t", 10);
                if (f.length != 10) throw new IOException("Malformed VCF row");
                if (!coordinate && f[2].equals(".")) continue;
                if (f[4].contains(",")) {
                    if (coordinate) {
                        for (String alt : f[4].split(",", -1)) {
                            String[] single = f.clone();
                            single[4] = alt;
                            if (coordinate(single, ids) != null)
                                throw new IOException("Split multiallelic VCF record at " + f[0] + ":" + f[1]
                                        + " before prediction and check the allele-specific calls");
                        }
                    } else if (ids.contains(f[2])) {
                        throw new IOException("Split multiallelic VCF record " + f[2] + " and resolve its model ID");
                    }
                    multi++;
                    continue;
                }
                String id = coordinate ? coordinate(f, ids) : f[2];
                if (id == null || !ids.contains(id)) continue;
                if (Long.parseLong(f[1]) < 1) throw new IOException("Expected one-based VCF position");
                var fields = List.of(f[8].split(":", -1));
                int column = fields.indexOf(key);
                if (column < 0 || column != fields.lastIndexOf(key))
                    throw new IOException("Require a single FORMAT/" + key + " for " + id);
                String[] calls = f[9].split("\t", -1);
                if (calls.length != samples.size()) throw new IOException("Ragged VCF samples at " + id);
                double[] d = new double[calls.length];
                for (int i = 0; i < calls.length; i++) {
                    String[] values = calls[i].split(":", -1);
                    if (column >= values.length || values[column].isEmpty()) throw new IOException("Absent " + key + " value for " + id);
                    String value = values[column];
                    if (imputed) d[i] = value.equals(".") ? Double.NaN : dosage(value);
                    else {
                        if (!GT.matcher(value).matches()) throw new IOException("Expected diploid, biallelic GT at " + id);
                        if (value.contains(".")) incomplete++;
                        d[i] = (value.charAt(0) == '1' ? 1 : 0) + (value.charAt(2) == '1' ? 1 : 0);
                    }
                }
                score.accept(id, f[3], f[4], d);
            }
        }
        if (incomplete > 0) warnings.add("INCOMPLETE GT. " + incomplete + " selected calls in " + file.getFileName()
                + " have missing alleles. Predict.py counts only ALT copies, including zero for ./. calls. "
                + "Review or use DS with explicit missing dosages.");
        if (multi > 0) warnings.add("Skipped " + multi + " multiallelic rows in " + file.getFileName()
                + ". Use normalized biallelic records and verify the model keys.");
    }
}
