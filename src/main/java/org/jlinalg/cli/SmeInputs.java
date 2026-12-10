/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.math.BigDecimal;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.PlinkBedDataset;

final class SmeInputs {
    private SmeInputs() {}

    record Panel(List<PlinkBedDataset.Variant> variants, List<PlinkBedDataset.Sample> samples,
                 double[][] x, double[] y, int[] included, long missingGenotypes, int zeroPhenotypes) {}
    record Matrix(double[][] rows, String[] valueNames, int matchedAliasCount) {}

    static Panel read(Path prefix, Path traitPath, String traitName, String sampleKey) throws IOException {
        if (!Set.of("fid", "fid-iid").contains(sampleKey)) throw new IOException("Choose --sample-key fid or fid-iid");
        Set<String> all = new HashSet<>();
        try (var file = Files.newBufferedReader(Path.of(prefix + ".bim"))) {
            for (String line; (line = file.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] row = fields(line);
                if (row.length != 6 || !all.add(row[1])) throw new IOException("Expected six BIM fields and unique variant IDs");
            }
        }
        try (var data = PlinkBedDataset.open(prefix, all, PlinkBedDataset.Limits.defaults(),
                PlinkBedDataset.AllelePolicy.QC_ALLOW_MISSING)) {
            var samples = data.samples();
            var table = readSamples(traitPath, samples, sampleKey, false, traitName);
            double[] raw = table.rows[0];
            int[] included = java.util.stream.IntStream.range(0,raw.length)
                    .filter(i -> Double.isFinite(raw[i])).toArray();
            if (included.length < 3) throw new IOException("At least three nonmissing phenotype observations are required");
            double first = raw[included[0]];
            if (Arrays.stream(included).allMatch(i -> raw[i] == first))
                throw new IOException("A variable phenotype is required. Check trait coding and missing values");
            double mean = 0;
            int zeroes = 0;
            for (int i : included) {
                mean += raw[i] / included.length;
                if (raw[i] == 0) zeroes++;
            }
            double[] y = new double[included.length];
            for (int i = 0; i < y.length; i++) {
                double value = raw[included[i]];
                y[i] = value == 0 ? 0 : value - mean;
            }
            var variants = data.selectedVariants();
            if (variants.size() < 2) throw new IOException("Provide at least two background variants");
            long available = Runtime.getRuntime().maxMemory() -
                    (Runtime.getRuntime().totalMemory() - Runtime.getRuntime().freeMemory());
            if (8.0 * y.length * variants.size() >= available)
                throw new IOException("Genotype matrix exceeds JVM heap; increase -Xmx or use the blocked original implementation");
            double[][] x = new double[variants.size()][y.length];
            long missing = 0;
            for (int j = 0; j < variants.size(); j++) {
                byte[] packed = data.readPackedRow(variants.get(j));
                int[] calls = new int[samples.size()];
                double sum = 0;
                for (int i = 0; i < calls.length; i++) {
                    int code = (packed[i >>> 2] >>> (2 * (i & 3))) & 3;
                    // SME counts BIM allele 2 and replaces missing genotype 01 with zero.
                    calls[i] = code == 3 ? 2 : code == 2 ? 1 : 0;
                    if (code == 1) missing++;
                    sum += calls[i];
                }
                double dosage = sum / calls.length;
                double sd = Math.sqrt(dosage * (1 - dosage / 2));
                if (!(sd > 0))
                    throw new IOException("Zero HWE dosage scale at " + variants.get(j).id() +
                            ". Remove fixed homozygous variants explicitly from the BED and remap all mask indices");
                for (int i = 0; i < included.length; i++) x[j][i] = (calls[included[i]] - dosage) / sd;
            }
            return new Panel(variants, samples, x, y, included, missing, zeroes);
        }
    }

    static double[][] traces(Path source, Panel panel, String sampleKey) throws IOException {
        var t = readSamples(source, panel.samples, sampleKey, true, null).rows;
        double[][] z = new double[t.length][panel.included.length];
        for (int b = 0; b < z.length; b++)
            for (int i = 0; i < panel.included.length; i++) z[b][i] = t[b][panel.included[i]];
        return z;
    }

    static List<Integer> focalIds(Path path, List<PlinkBedDataset.Variant> variants) throws IOException {
        if (path == null) return java.util.stream.IntStream.range(0,variants.size()).boxed().toList();
        Map<String,Integer> byId = new HashMap<>();
        for (int i = 0; i < variants.size(); i++) byId.put(variants.get(i).id(), i);
        var seen = new HashSet<Integer>();
        var result = new ArrayList<Integer>();
        for (String id : Files.readAllLines(path)) {
            Integer index = byId.get(id);
            if (index == null || !seen.add(index)) throw new IOException("Unknown or duplicate focal ID: " + id);
            result.add(index);
        }
        if (result.isEmpty()) throw new IOException("--variants requires at least one focal ID");
        return result;
    }

    /** Match FID/IID before reading the chosen numeric columns. FID aliases require a unique FAM match. */
    static Matrix readSamples(Path path, List<PlinkBedDataset.Sample> samples, String sampleKey,
                                      boolean traces, String trait) throws IOException {
        Map<String,Integer> index = new HashMap<>();
        Map<String,Integer> aliases = new HashMap<>();
        boolean fidOnly = sampleKey.equals("fid");
        for (int i = 0; i < samples.size(); i++) {
            var sample = samples.get(i);
            String key = fidOnly ? sample.familyId() : sample.familyId() + "\t" + sample.individualId();
            if (index.put(key, i) != null) throw new IOException("Ambiguous FAM sample key: " + key);
            if (fidOnly) {
                String alias = numericId(key);
                if (alias != null) aliases.merge(alias, i, (left,right) -> -1);
            }
        }
        try (var f = Files.newBufferedReader(path)) {
            String header = f.readLine();
            if (header == null) throw new IOException("Empty sample table " + path);
            String[] names = fields(header);
            if (names.length < 3 || !names[0].equals("FID") || !names[1].equals("IID") ||
                    new HashSet<>(Arrays.asList(names)).size() != names.length)
                throw new IOException("Expected FID IID and unique numeric column names in " + path);
            int column = trait == null ? 2 : Arrays.asList(names).indexOf(trait);
            if (!traces && (column < 2 || (trait == null && names.length != 3)))
                throw new IOException("Name one phenotype column with --trait");
            String[] labels = traces ? Arrays.copyOfRange(names, 2, names.length) : new String[]{names[column]};
            double[][] values = new double[labels.length][samples.size()];
            boolean[] seen = new boolean[samples.size()];
            int found = 0;
            int matchedAliases = 0;
            for (String line; (line = f.readLine()) != null;) {
                String[] row = fields(line);
                if (row.length != names.length) throw new IOException("Unexpected sample table width in " + path);
                String key = fidOnly ? row[0] : row[0] + "\t" + row[1];
                Integer offset = index.get(key);
                boolean numericAlias = offset == null && fidOnly;
                if (numericAlias) offset = aliases.get(numericId(key));
                if (offset == null || offset < 0 || seen[offset])
                    throw new IOException("Unknown, ambiguous or duplicate sample " + key + " in " + path);
                if (numericAlias) matchedAliases++;
                seen[offset] = true;
                found++;
                for (int j = 0; j < values.length; j++) {
                    String text = row[traces ? 2 + j : column];
                    if (!traces && text.equals("NA")) values[j][offset] = Double.NaN;
                    else {
                        double val;
                        try { val = Double.parseDouble(text); }
                        catch (NumberFormatException ex) { throw new IOException("Invalid number for " + key + ": " + text); }
                        if (!Double.isFinite(val)) throw new IOException("Expected finite value for " + key + ": " + text);
                        values[j][offset] = !traces && val == -9 ? Double.NaN : val;
                    }
                }
            }
            if (found != samples.size()) throw new IOException("Supply exactly one sample record per FAM row in " + path);
            return new Matrix(values, labels, matchedAliases);
        }
    }

    private static String numericId(String id) {
        if (!id.matches("[+-]?[0-9]+(?:\\.0+)?")) return null;
        return new BigDecimal(id).toBigIntegerExact().toString();
    }

    private static String[] fields(String line) { return line.strip().split("\\s+"); }
}
