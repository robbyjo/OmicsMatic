/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.jlinalg.genetics.PlinkBedDataset;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

/** Prepares a read-only PLINK view and one ID-aligned phenotype for the original row-order reader. */
final class SmeOriginalInputs {
    record Prepared(List<Integer> focal, int samples, int variants, int missing, int zero, String trait) {}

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
        if (trait == null) {
            try (var reader = Files.newBufferedReader(phenotype)) {
                String header = reader.readLine();
                if (header == null) throw new IOException("Empty phenotype file");
                String[] columns = header.strip().split("\\s+");
                if (columns.length != 3) throw new IOException("Use --trait NAME to select one phenotype column");
                trait = columns[2];
            }
        }
        var aligned = SmeInputs.readSamples(phenotype,samples,keyMode,false,trait);
        double[] y = aligned.rows()[0];
        int missing = 0, zero = 0;
        boolean variable = false;
        double first = Double.NaN;
        try (var writer = Files.newBufferedWriter(dir.resolve("phenotype.txt"))) {
            writer.write("FID IID trait\n");
            for (int i = 0; i < y.length; i++) {
                double value = y[i];
                if (Double.isNaN(value)) missing++;
                else {
                    if (value == 0) zero++;
                    if (Double.isNaN(first)) first = value;
                    else if (value != first) variable = true;
                }
                writer.write(samples.get(i).familyId() + " " + samples.get(i).individualId() + " "
                        + (Double.isNaN(value) ? "NA" : Double.toString(value)) + "\n");
            }
        }
        if (!variable) throw new IOException("At least two different observed values are required for a quantitative trait");
        if (keyMode.equals("fid")) warnings.add("Samples were matched by the explicitly selected unique family ID. Verify that each family ID denotes one participant.");
        if (aligned.matchedAliasCount() > 0) warnings.add("Matched " + aligned.matchedAliasCount()
                + " unique decimal integer family IDs (for example 1.0 to 1) after literal lookup.");
        if (missing > 0) warnings.add("The source masks " + missing + " phenotypes coded NA or -9 while retaining all FAM rows.");
        if (zero > 0) warnings.add("The original phenotype-centering loop leaves " + zero + " observed zero values unchanged.");
        return new Prepared(List.copyOf(focal),samples.size(),Math.toIntExact(variants),missing,zero,trait);
    }
}
