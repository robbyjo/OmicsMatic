/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.attribute.BasicFileAttributes;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.jlinalg.genetics.GeneticPrincipalComponents.Marker;
import org.jlinalg.genetics.GeneticPrincipalComponents.SampleId;
import org.jlinalg.genetics.PlinkBedDataset;

/** Complete autosomal PC-AiR inputs. The BED sample and marker orders are authoritative. */
final class PcairInput {
    private PcairInput() { }

    private static final int MAX_SAMPLES = 1_000;
    private static final int MAX_MARKERS = 100_000;
    private static final long MAX_CELLS = 25_000_000L;
    private static final long MAX_METADATA = 32L << 20;
    private static final int LINE_BYTES = 16_384;
    private static final int CELL_BYTES = 128;
    private static final Pattern AUTOSOME = Pattern.compile("[1-9]|1[0-9]|2[0-2]");
    private static final Pattern HEX = Pattern.compile(
            "[+-]?0[xX]([0-9a-fA-F]+(?:\\.[0-9a-fA-F]*)?|\\.[0-9a-fA-F]+)[pP][+-]?[0-9]+");

    record Data(List<SampleId> samples, List<Marker> markers, double[][] dosages, Map<String, String> hashes) { }

    static Data load(Path prefix) throws IOException {
        if (prefix == null) throw new IOException("Supply a PC-AiR BED prefix");
        Path bed = Path.of(prefix + ".bed"), bim = Path.of(prefix + ".bim"), fam = Path.of(prefix + ".fam");
        // Each variant can have up to three padding calls in its final byte.
        checkFile(bed, 3 + (MAX_CELLS + 3L * MAX_MARKERS) / 4);
        long famBytes = checkFile(fam, MAX_METADATA);
        checkFile(bim, MAX_METADATA - famBytes);
        var hashes = Map.of("bed", FollowupSupport.hash(bed), "bim", FollowupSupport.hash(bim),
                "fam", FollowupSupport.hash(fam));
        int n = sampleCount(fam);
        var ids = markerIds(bim, n);
        long bytes = 8L*n*ids.size()+1024L*(n+ids.size())+4L*(Files.size(fam)+Files.size(bim));
        if (bytes > Runtime.getRuntime().maxMemory()/2)
            throw new IOException("BED input exceeds half the Java heap. Review -Xmx or reduce the panel");
        var limits = new PlinkBedDataset.Limits(MAX_SAMPLES, MAX_MARKERS, MAX_MARKERS,
                MAX_METADATA, 128L << 20, LINE_BYTES);
        try (var data = PlinkBedDataset.open(prefix, ids, limits)) {
            if (data.samples().size() != n || data.variantCount() != ids.size())
                throw new IOException("PC-AiR input dimensions changed while reading the BED fileset");

            var samples = new ArrayList<SampleId>(n);
            for (var s : data.samples()) samples.add(new SampleId(s.familyId(), s.individualId()));
            var variants = data.selectedVariants();
            var markers = new ArrayList<Marker>(variants.size());
            for (var v : variants) {
                if (!AUTOSOME.matcher(v.chromosome()).matches())
                    throw new IOException("PC-AiR requires numeric BIM autosomes 1 through 22. Check " + v.id());
                markers.add(new Marker(v.id(), v.allele1(), v.allele2()));
            }
            double[][] dosages = new double[variants.size()][];
            for (int i = 0; i < variants.size(); i++)
                dosages[i] = data.readAllele1Dosages(variants.get(i));
            return new Data(List.copyOf(samples), List.copyOf(markers), dosages, hashes);
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid PC-AiR sample or variant identity", e);
        }
    }

    private static int sampleCount(Path fam) throws IOException {
        int n = 0;
        try (var input = PlinkGlmInputs.limited(fam, MAX_METADATA)) {
            for (String line; (line = PlinkGlmInputs.line(input, LINE_BYTES)) != null;) {
                if (line.isBlank()) throw new IOException("Blank PC-AiR FAM record");
                if (++n > MAX_SAMPLES) throw new IOException("PC-AiR exceeds 1,000 samples");
            }
        }
        if (n < 2) throw new IOException("PC-AiR requires at least two FAM samples");
        return n;
    }

    // PlinkBedDataset selects by ID. Request every BIM row and let it validate the full fileset.
    private static Set<String> markerIds(Path bim, int samples) throws IOException {
        var ids = new HashSet<String>();
        try (var input = PlinkGlmInputs.limited(bim, MAX_METADATA)) {
            for (String line; (line = PlinkGlmInputs.line(input, LINE_BYTES)) != null;) {
                if (ids.size() >= MAX_MARKERS) throw new IOException("PC-AiR exceeds 100,000 BIM variants");
                if ((ids.size() + 1L) * samples > MAX_CELLS)
                    throw new IOException("PC-AiR exceeds 25,000,000 genotype cells. Reduce the panel or cohort");
                String[] fields = line.strip().split("[ \t]+", 3);
                if (fields.length != 3 || !ids.add(fields[1]))
                    throw new IOException("Malformed BIM row or duplicate variant ID at row " + (ids.size() + 1));
            }
        }
        if (ids.isEmpty()) throw new IOException("PC-AiR requires a nonempty BIM panel");
        return ids;
    }

    /** Reorder both axes from the one-based GENESIS matrix roster to exact FAM tuples. */
    static double[][] matrix(Path roster, Path values, List<SampleId> samples) throws IOException {
        if (samples == null || samples.size() < 2 || samples.size() > MAX_SAMPLES)
            throw new IOException("PC-AiR matrices require 2 through 1,000 participants");
        int n = samples.size();
        long rosterLimit = (n + 1L) * (LINE_BYTES + 1L);
        long valuesLimit = (n * (long)n + 1) * (CELL_BYTES + 1L);
        checkFile(roster, rosterLimit);
        checkFile(values, valuesLimit);
        int[] order = permutation(roster, samples, rosterLimit);
        try (var input = PlinkGlmInputs.limited(values, valuesLimit)) {
            if (!"row\tcolumn\tvalue_hex".equals(PlinkGlmInputs.line(input, CELL_BYTES)))
                throw new IOException("Expected matrix TSV header row, column, value_hex");
            double[][] result = new double[n][n];
            for (double[] row : result) Arrays.fill(row, Double.NaN);
            int count = 0;
            for (String line; (line = PlinkGlmInputs.line(input, CELL_BYTES)) != null;) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 3) throw new IOException("Expected three fields per matrix cell");
                int i = order[GenesisInputs.index(fields[0], n)];
                int j = order[GenesisInputs.index(fields[1], n)];
                if (!Double.isNaN(result[i][j])) throw new IOException("Duplicate PC-AiR matrix cell");
                var number = HEX.matcher(fields[2]);
                if (!number.matches()) throw new IOException("Expected a finite hexadecimal value_hex matrix entry");
                double value = GenesisInputs.finite(fields[2]);
                if (value == 0 && !number.group(1).chars().allMatch(c -> c == '0' || c == '.'))
                    throw new IOException("PC-AiR matrix value underflows double precision");
                if (!Double.isNaN(result[j][i]) && result[j][i] != value)
                    throw new IOException("Asymmetric PC-AiR matrix. Supply matching values in both triangles");
                result[i][j] = value;
                count++;
            }
            if (count != n * n) throw new IOException("Incomplete PC-AiR matrix. Supply all cells including the diagonal");
            return result;
        }
    }

    static int[] matrixOrder(Path roster, List<SampleId> samples) throws IOException {
        return permutation(roster, samples, (samples.size()+1L)*(LINE_BYTES+1L));
    }

    private static int[] permutation(Path roster, List<SampleId> samples, long limit) throws IOException {
        var positions = new HashMap<SampleId, Integer>();
        for (int i = 0; i < samples.size(); i++) {
            SampleId id = samples.get(i);
            if (id == null || positions.put(id, i) != null) throw new IOException("Missing or duplicate FAM identity");
        }
        int[] order = new int[samples.size()];
        try (var input = PlinkGlmInputs.limited(roster, limit)) {
            if (!"FID\tIID".equals(PlinkGlmInputs.line(input, LINE_BYTES)))
                throw new IOException("Expected matrix sample TSV header FID, IID");
            int index = 0;
            for (String line; (line = PlinkGlmInputs.line(input, LINE_BYTES)) != null;) {
                String[] fields = line.split("\t", -1);
                if (fields.length != 2) throw new IOException("Expected a FID and IID per matrix sample");
                Integer position = positions.remove(new SampleId(fields[0], fields[1]));
                if (position == null) throw new IOException("Unknown or repeated FID/IID in matrix sample roster");
                order[index++] = position;
            }
            if (!positions.isEmpty()) throw new IOException("Matrix sample roster omits FAM participants");
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid FID/IID in matrix sample roster", e);
        }
        return order;
    }

    private static long checkFile(Path path, long limit) throws IOException {
        if (path == null) throw new IOException("Supply all required PC-AiR input paths");
        // readAttributes preserves NoSuchFileException for the CLI's missing-input status.
        var attributes = Files.readAttributes(path, BasicFileAttributes.class);
        if (!attributes.isRegularFile() || attributes.size() > limit)
            throw new IOException("PC-AiR input must be a regular file within " + limit + " bytes: " + path);
        return attributes.size();
    }
}
