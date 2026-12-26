/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.IntervalTree;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Path;
import java.util.*;
import org.apache.commons.csv.CSVRecord;

/** SMRegions load.py mapping rules. Coordinates are one-based and segment endpoints are inclusive. */
final class SmRegionsInputs {
    record Segment(String chromosome, int start, int end) {}
    record Region(String id, String symbol, int start, int end) {}
    record Element(String id, List<Segment> segments, List<Region> regions, List<Integer> positions) {}

    private static final class Gene {
        final String id, chromosome, symbol;
        final List<Segment> segments = new ArrayList<>();
        final Map<String,Region> regions = new LinkedHashMap<>();
        final List<Integer> positions = new ArrayList<>();

        Gene(String id, String chromosome, String symbol) {
            this.id = id;
            this.chromosome = chromosome;
            this.symbol = symbol;
        }

        Element result() {
            return new Element(id, List.copyOf(segments), List.copyOf(regions.values()), List.copyOf(positions));
        }
    }

    private final Map<String,Gene> genes = new TreeMap<>();
    private final Map<String,IntervalTree<List<Gene>>> trees = new HashMap<>();

    private SmRegionsInputs() {}

    static List<Element> read(Path mutations, Path elements, Path regions, SmRegionsReference reference,
                              List<String> warnings) throws IOException {
        var input = new SmRegionsInputs();
        try {
            input.intervals(elements, false, warnings);
            input.intervals(regions, true, warnings);
            input.mutations(mutations, reference, warnings);
        } catch (UncheckedIOException e) {
            throw e.getCause();
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid SMRegions table. Check for missing or duplicate headers. " + e.getMessage(), e);
        }
        return input.genes.values().stream().filter(g -> !g.positions.isEmpty()).map(Gene::result).toList();
    }

    private void intervals(Path file, boolean regions, List<String> warnings) throws IOException {
        long unmapped = 0, repeated = 0;
        try (var table = IntogenTables.open(file, List.of("CHROMOSOME", "START", "END", "SYMBOL"))) {
            var names = table.getHeaderNames();
            if (names.contains("ELEMENT") == names.contains("ELEMENT_ID"))
                throw new IOException(file.getFileName() + " requires exactly one of ELEMENT or ELEMENT_ID");
            String key = names.contains("ELEMENT") ? "ELEMENT" : "ELEMENT_ID";
            for (var row : table) {
                checkWidth(row, file);
                String chromosome = chromosome(row);
                int start = coordinate(row, "START"), end = coordinate(row, "END");
                String id = field(row, key), symbol = field(row, "SYMBOL");
                if (end < start || (regions && end == start))
                    throw invalid(row, regions ? "Region END must exceed START" : "Element END must be at least START");
                if (regions) {
                    if (id.contains(";") || symbol.contains(";"))
                        throw invalid(row, "Region ID and SYMBOL must not contain the upstream delimiter ';'");
                    if (!addRegion(row, chromosome, new Region(id, symbol, start, end))) unmapped++;
                } else {
                    var gene = genes.computeIfAbsent(id, ignored -> new Gene(id, chromosome, symbol));
                    if (!chromosome.equals(gene.chromosome))
                        throw invalid(row, "Multiple chromosomes for element " + id);
                    if (!symbol.equals(gene.symbol))
                        throw invalid(row, "Conflicting SYMBOL values for element " + id);
                    gene.segments.add(new Segment(gene.chromosome, start, end));
                    // Simulation walks every segment. Mapping uses a set of (start, end, element) triples.
                    var tree = trees.computeIfAbsent(chromosome, ignored -> new IntervalTree<>());
                    var node = tree.find(start, end);
                    if (node == null) tree.put(start, end, new ArrayList<>(List.of(gene)));
                    else if (!node.getValue().contains(gene)) node.getValue().add(gene);
                    else repeated++;
                }
            }
        }
        if (genes.isEmpty()) throw new IOException("No element segments. Supply a nonempty elements table.");
        if (repeated != 0) warnings.add("Duplicate element segments: " + repeated
                + ". Counted once for mapping and retained in input order for simulation.");
        if (unmapped != 0) warnings.add("Unmapped region starts: " + unmapped
                + ". Check chromosome names and the one-based START coordinates.");
    }

    private Iterator<IntervalTree.Node<List<Gene>>> overlaps(String chromosome, int position) {
        var tree = trees.get(chromosome);
        return tree == null ? Collections.emptyIterator() : tree.overlappers(position, position);
    }

    private boolean addRegion(CSVRecord row, String chromosome, Region region) throws IOException {
        // Assignment uses START alone, even when END extends outside the matched segment.
        var hits = overlaps(chromosome, region.start);
        if (!hits.hasNext()) return false;
        while (hits.hasNext()) {
            for (var gene : hits.next().getValue()) {
                Region previous = gene.regions.putIfAbsent(region.id, region);
                if (previous != null && !previous.equals(region))
                    throw invalid(row, "Conflicting region ID " + region.id + " for element " + gene.id
                            + ". Supply one unambiguous interval and symbol per mapped region ID.");
            }
        }
        return true;
    }

    private void mutations(Path file, SmRegionsReference reference, List<String> warnings) throws IOException {
        long total = 0, mitochondrial = 0, nonSnv = 0, unknown = 0, mismatch = 0, unmapped = 0;
        // Repeated cohort positions can share a reference lookup, never an observation.
        String lastChromosome = null, triplet = null;
        int lastPosition = 0;
        try (var table = IntogenTables.open(file, List.of("CHROMOSOME", "POSITION", "REF", "ALT"))) {
            boolean samples = table.getHeaderNames().contains("SAMPLE");
            for (var row : table) {
                checkWidth(row, file);
                total++;
                String chromosome = chromosome(row);
                int position = coordinate(row, "POSITION");
                String ref = field(row, "REF"), alt = field(row, "ALT");
                if (samples) field(row, "SAMPLE");
                if (chromosome.equals("M")) {
                    mitochondrial++;
                    continue;
                }
                if (ref.length() != 1 || alt.length() != 1 || ref.equals("-") || alt.equals("-")) {
                    nonSnv++;
                    continue;
                }
                if (!"ACGT".contains(ref) || !"ACGT".contains(alt) || ref.equals(alt))
                    throw invalid(row, "Supply distinct uppercase A, C, G or T alleles for an SNV");
                // Resolve unmapped rows first so unused contigs do not require a FASTA entry.
                var hits = overlaps(chromosome, position);
                if (!hits.hasNext()) {
                    unmapped++;
                    continue;
                }
                if (lastPosition != position || !chromosome.equals(lastChromosome)) {
                    triplet = reference.bases(chromosome, position - 1, position + 1);
                    lastPosition = position;
                    lastChromosome = chromosome;
                }
                if (triplet.indexOf('N') >= 0) {
                    unknown++;
                    continue;
                }
                if (triplet.charAt(1) != ref.charAt(0)) {
                    mismatch++;
                    continue;
                }
                // Do not collapse repeated rows, samples or distinct overlapping segments of the same gene.
                while (hits.hasNext())
                    for (var gene : hits.next().getValue()) gene.positions.add(position);
            }
        }
        if (total == 0) throw new IOException("No mutation rows. Supply a nonempty mutations table.");
        long discarded = mitochondrial + nonSnv + unknown + mismatch + unmapped;
        if (discarded != 0) warnings.add("Excluded " + discarded + " of " + total + " mutation rows. "
                + "Chromosome M: " + mitochondrial + ", non-SNV: " + nonSnv + ", unmapped: " + unmapped
                + ", N triplet: " + unknown + ", REF mismatch: " + mismatch
                + ". Check one-based coordinates, chromosome names and the reference assembly.");
    }

    private static String chromosome(CSVRecord row) throws IOException {
        // bgparsers 0.10 uses the same normalization for elements, regions and variants.
        String chromosome = field(row, "CHROMOSOME").toUpperCase(Locale.ROOT)
                .replace("CHR", "").replace("23", "X").replace("24", "Y");
        if (chromosome.isBlank() || chromosome.indexOf(' ') >= 0)
            throw invalid(row, "Invalid CHROMOSOME");
        return chromosome;
    }

    private static void checkWidth(CSVRecord row, Path file) throws IOException {
        if (!row.isConsistent())
            throw invalid(row, file.getFileName() + " row width differs from its header");
    }

    private static String field(CSVRecord row, String name) throws IOException {
        String text = row.get(name);
        if (text.isBlank() || !text.equals(text.strip()))
            throw invalid(row, "Missing or padded " + name);
        for (int i = 0; i < text.length(); i++)
            if (Character.isISOControl(text.charAt(i)) || text.charAt(i) == '\uFFFD')
                throw invalid(row, "Invalid character in " + name);
        return text;
    }

    private static int coordinate(CSVRecord row, String name) throws IOException {
        String text = field(row, name);
        try {
            int value = Integer.parseInt(text);
            if (value > 0 && value < Integer.MAX_VALUE) return value;
        } catch (NumberFormatException ignored) {
            // Report the same row-level error for overflow and malformed fields.
        }
        throw invalid(row, "Expected a positive one-based " + name + " with room for a flanking base");
    }

    private static IOException invalid(CSVRecord row, String reason) {
        return new IOException("SMRegions data row " + row.getRecordNumber() + ". " + reason);
    }
}
