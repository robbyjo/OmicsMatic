/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.PlinkBedDataset;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Prepares a read-only PLINK view and one ID-aligned phenotype for the original row-order reader. */
final class SmeOriginalInputs {
    record Prepared(List<Integer> focal, int samples, int variants, int missing, int zero, String trait) {}
    private record Key(String fid, String iid) {}

    private SmeOriginalInputs() {}

    static Prepared write(Path prefix, Path phenotype, String trait, String keyMode, Path focalFile,
                          Path dir, List<String> warnings) throws IOException {
        if (!Set.of("fid", "fid-iid").contains(keyMode)) throw new IOException("Choose fid-iid or fid for --sample-key");
        Path bed = Path.of(prefix + ".bed"), bim = Path.of(prefix + ".bim");
        Path fam = Path.of(prefix + ".fam");
        List<PlinkBedDataset.Sample> samples;
        long variants;
        try (var source = PlinkBedDataset.open(prefix, Set.of())) {
            samples = source.samples();
            variants = source.variantCount();
        }
        if (samples.size() < 27) throw new IOException("The original Mailman algorithm needs at least 27 FAM samples");
        if (variants < 2 || variants > Integer.MAX_VALUE) throw new IOException("Supply 2 to 2147483647 background BIM rows");
        Map<String,Integer> ordinals = new LinkedHashMap<>();
        try (var rows = Files.newBufferedReader(bim); var normalized = Files.newBufferedWriter(dir.resolve("panel.bim"))) {
            String line;
            while ((line = rows.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.trim().split("\\s+");
                if (ordinals.putIfAbsent(fields[1], ordinals.size() + 1) != null)
                    throw new IOException("Duplicate BIM variant " + fields[1]);
                normalized.write(String.join("\t", fields));
                normalized.newLine();
            }
        }
        List<Integer> focal = new ArrayList<>();
        if (focalFile == null) focal.addAll(ordinals.values());
        else {
            var seen = new HashSet<String>();
            for (String id : Files.readAllLines(focalFile)) {
                if (!seen.add(id) || !ordinals.containsKey(id)) throw new IOException("Duplicate or missing focal ID: " + id);
                focal.add(ordinals.get(id));
            }
            if (focal.isEmpty()) throw new IOException("Supply at least one focal variant");
            focal.sort(Integer::compare);
        }
        try (var writer = Files.newBufferedWriter(dir.resolve("focal.txt"))) {
            for (int index : focal) { writer.write(Integer.toString(index)); writer.newLine(); }
        }
        // read.delim in the original release requires tab-delimited BIM, and its count routine counts FAM lines.
        try (var rows = Files.newBufferedReader(fam); var normalized = Files.newBufferedWriter(dir.resolve("panel.fam"))) {
            for (String line; (line = rows.readLine()) != null;) if (!line.isBlank()) {
                normalized.write(line); normalized.newLine();
            }
        }
        try { Files.createLink(dir.resolve("panel.bed"), bed); }
        catch (IOException | UnsupportedOperationException ex) {
            try { Files.createSymbolicLink(dir.resolve("panel.bed"), bed); }
            catch (IOException | UnsupportedOperationException unavailable) { Files.copy(bed, dir.resolve("panel.bed")); }
        }
        boolean fidOnly = keyMode.equals("fid");
        Map<Key,Integer> byId = new HashMap<>();
        for (int i = 0; i < samples.size(); i++) {
            var sample = samples.get(i);
            Key key = new Key(sample.familyId(), fidOnly ? "" : sample.individualId());
            if (byId.put(key, i) != null)
                throw new IOException("Nonunique FAM samples under --sample-key " + keyMode + ". Use unique FID/IID pairs");
        }
        if (fidOnly) warnings.add("Samples were matched by the explicitly selected unique family ID. Verify that each family ID denotes one participant.");
        String[] y = new String[samples.size()];
        int aliases = 0, missing = 0, zero = 0;
        boolean variable = false;
        double first = Double.NaN;
        try (var reader = Files.newBufferedReader(phenotype)) {
            String header = reader.readLine();
            if (header == null) throw new IOException("Empty phenotype file");
            List<String> cols = List.of(header.strip().split("\\s+"));
            if (cols.size() < 3 || !cols.get(0).equals("FID") || !cols.get(1).equals("IID") || new HashSet<>(cols).size() != cols.size())
                throw new IOException("Phenotype requires unique header FID IID and one or more numeric traits");
            if (trait == null && cols.size() != 3) throw new IOException("Use --trait NAME to select one phenotype column");
            if (trait == null) trait = cols.get(2);
            int column = cols.indexOf(trait);
            if (column < 2) throw new IOException("Named phenotype column is missing: " + trait);
            for (String line; (line = reader.readLine()) != null;) {
                if (line.isBlank()) continue;
                String[] row = line.trim().split("\\s+");
                if (row.length != cols.size()) throw new IOException("Inconsistent phenotype columns");
                Key key = new Key(row[0], fidOnly ? "" : row[1]);
                Integer index = byId.get(key);
                if (index == null && fidOnly && row[0].matches("(0|[1-9][0-9]*)\\.0+")) {
                    index = byId.get(new Key(row[0].substring(0, row[0].indexOf('.')), ""));
                    if (index != null) aliases++;
                }
                if (index == null || y[index] != null) throw new IOException("Unmatched or duplicate phenotype sample "
                        + row[0] + " " + row[1] + ". Verify FID/IID in both inputs; use --sample-key fid only for verified unique family IDs");
                String value = row[column];
                if (value.equals("NA")) { y[index] = "NA"; missing++; continue; }
                double numeric;
                try { numeric = Double.parseDouble(value); } catch (NumberFormatException ex) { numeric = Double.NaN; }
                if (!Double.isFinite(numeric)) throw new IOException("Nonfinite phenotype. Use NA or -9 for source-recognized missing values");
                y[index] = Double.toString(numeric);
                if (numeric == -9) { missing++; continue; }
                if (numeric == 0) zero++;
                if (Double.isNaN(first)) first = numeric;
                else if (numeric != first) variable = true;
            }
        }
        try (var writer = Files.newBufferedWriter(dir.resolve("phenotype.txt"))) {
            writer.write("FID IID trait\n");
            for (int i = 0; i < y.length; i++) {
                if (y[i] == null) throw new IOException("Phenotype file must include every FAM sample; encode missing phenotypes as NA or -9");
                writer.write(samples.get(i).familyId() + " " + samples.get(i).individualId() + " " + y[i] + "\n");
            }
        }
        if (!variable) throw new IOException("At least two different observed values are required for a quantitative trait");
        if (aliases > 0) warnings.add("Matched " + aliases + " unique decimal integer family IDs (for example 1.0 to 1) after literal lookup.");
        if (missing > 0) warnings.add("The source masks " + missing + " phenotypes coded NA or -9 while retaining all FAM rows.");
        if (zero > 0) warnings.add("The original phenotype-centering loop leaves " + zero + " observed zero values unchanged.");
        return new Prepared(List.copyOf(focal),samples.size(),Math.toIntExact(variants),missing,zero,trait);
    }
}
