/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.BlockCompressedInputStream;
import htsjdk.samtools.util.IntervalTree;
import htsjdk.tribble.readers.TabixReader;
import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.regex.Pattern;
import org.apache.commons.csv.CSVRecord;

/** OncodriveFML 2.4.0 mapping and IntOGen v2023 five-column substitution scores. */
final class OncodriveFmlInputs implements AutoCloseable {
    record Variant(int position, String ref, String alt, String sample) {}
    record Segment(int start, int end) {}
    record Gene(String id, String symbol, String chromosome, List<Segment> segments, List<Variant> mutations) {}
    record Score(char ref, char alt, double value, String change) {}

    private static final int MAX_INDEL = 20;
    private static final int MAX_ROWS = 250_000;
    private static final int MAX_BYTES = 16 * 1024 * 1024;
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static List<Gene> read(Path mutations, Path elements, List<String> warnings) throws IOException {
        var genes = new TreeMap<String,Gene>();
        var trees = new HashMap<String,IntervalTree<List<Gene>>>();
        long repeated = 0, tooLong = 0, unmapped = 0, total = 0;
        try (var table = IntogenTables.open(elements, List.of("CHROMOSOME", "START", "END", "SYMBOL"))) {
            var names = table.getHeaderNames();
            if (names.contains("ELEMENT") == names.contains("ELEMENT_ID"))
                throw new IOException("Supply exactly one of ELEMENT or ELEMENT_ID in the elements table");
            String key = names.contains("ELEMENT") ? "ELEMENT" : "ELEMENT_ID";
            for (var row : table) {
                String chromosome = chromosome(row);
                int start = coordinate(row, "START"), end = coordinate(row, "END");
                if (end < start) throw invalid(row, "END must be at least START");
                String id = field(row, key), symbol = field(row, "SYMBOL");
                var gene = genes.computeIfAbsent(id, ignored ->
                        new Gene(id, symbol, chromosome, new ArrayList<>(), new ArrayList<>()));
                if (!gene.chromosome.equals(chromosome) || !gene.symbol.equals(symbol))
                    throw invalid(row, "Conflicting CHROMOSOME or SYMBOL for element " + id);
                gene.segments.add(new Segment(start, end));
                // Tree membership is a set of (start, end, gene) triples. The score reader walks
                // every original segment, including exact duplicates, in file order.
                var tree = trees.computeIfAbsent(chromosome, ignored -> new IntervalTree<>());
                var interval = tree.find(start, end);
                if (interval == null) tree.put(start, end, new ArrayList<>(List.of(gene)));
                else if (interval.getValue().stream().noneMatch(existing -> existing == gene)) interval.getValue().add(gene);
                else repeated++;
            }
        } catch (UncheckedIOException e) {
            throw e.getCause();
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid elements table. Check for duplicate or missing column names.", e);
        }
        if (genes.isEmpty()) throw new IOException("Empty elements table. Supply one or more gene segments.");
        try (var table = IntogenTables.open(mutations, List.of("CHROMOSOME", "POSITION", "REF", "ALT", "SAMPLE"))) {
            for (var row : table) {
                total++;
                String chromosome = chromosome(row);
                int pos = coordinate(row, "POSITION");
                String ref = field(row, "REF"), alt = field(row, "ALT"), sample = field(row, "SAMPLE");
                boolean indel = ref.equals("-") || alt.equals("-");
                if (!allele(ref) || !allele(alt) || ref.equals(alt) || (!indel && ref.length() != alt.length()))
                    throw invalid(row, "Supply distinct equal-length uppercase ACGT alleles or a normalized indel with '-'");
                int size = Math.max(ref.length(), alt.length());
                if (indel && size > MAX_INDEL) {
                    tooLong++;
                    continue;
                }
                if ((long) pos + size - 1 > Integer.MAX_VALUE)
                    throw invalid(row, "Variant extends beyond the supported coordinate range");
                var tree = trees.get(chromosome);
                var hits = tree == null ? null : tree.overlappers(pos, pos);
                if (hits == null || !hits.hasNext()) {
                    unmapped++;
                    continue;
                }
                var variant = new Variant(pos, ref, alt, sample);
                while (hits.hasNext()) {
                    for (var gene : hits.next().getValue()) gene.mutations.add(variant);
                }
            }
        } catch (UncheckedIOException e) {
            throw e.getCause();
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid mutations table. Check for duplicate or missing column names.", e);
        }
        if (total == 0) throw new IOException("Empty mutations table. Supply variant rows with SAMPLE identifiers.");
        if (repeated > 0) warnings.add("Duplicate element segments: " + repeated
                + ". Mapped once per gene and interval, retained for background scores.");
        if (tooLong > 0) warnings.add("Skipped " + tooLong + " indels longer than the IntOGen limit of 20 bases.");
        if (unmapped > 0) warnings.add("Unmapped mutations: " + unmapped
                + ". Check chromosome names, assembly and one-based coordinates.");
        return genes.values().stream().filter(g -> !g.mutations.isEmpty()).toList();
    }

    private static boolean allele(String text) {
        if (text.equals("-")) return true;
        for (int i = 0; i < text.length(); i++) if ("ACGT".indexOf(text.charAt(i)) < 0) return false;
        return !text.isEmpty();
    }

    private static String chromosome(CSVRecord row) throws IOException {
        if (!row.isConsistent()) throw invalid(row, "Row width differs from the header");
        String name = field(row, "CHROMOSOME").toUpperCase(Locale.ROOT)
                .replace("CHR", "").replace("23", "X").replace("24", "Y");
        if (name.isBlank() || name.contains(" ")) throw invalid(row, "Invalid CHROMOSOME");
        return name;
    }

    private static String field(CSVRecord row, String key) throws IOException {
        String value = row.get(key);
        if (value.isBlank() || !value.equals(value.strip())) throw invalid(row, "Missing or padded " + key);
        for (int i = 0; i < value.length(); i++) {
            char c = value.charAt(i);
            if (Character.isISOControl(c) || c == '\uFFFD') throw invalid(row, "Invalid character in " + key);
        }
        return value;
    }

    private static int coordinate(CSVRecord row, String key) throws IOException {
        try {
            int value = Integer.parseInt(field(row, key));
            if (value > 0 && value < Integer.MAX_VALUE) return value;
        } catch (NumberFormatException ignored) {
            // Same validation for out-of-range and malformed coordinates.
        }
        throw invalid(row, "Expected a positive one-based " + key);
    }

    private static IOException invalid(CSVRecord row, String reason) {
        return new IOException("OncodriveFML data row " + row.getRecordNumber() + ". " + reason);
    }

    private record Row(String chromosome, int position, char ref, char alt, double value) {}
    private final TabixReader tabix;
    private final Map<String,NavigableMap<Integer,List<Row>>> memory = new HashMap<>();

    OncodriveFmlInputs(Path scores) throws IOException {
        Path index = scores.resolveSibling(scores.getFileName() + ".tbi");
        if (Files.notExists(index)) {
            tabix = null;
            loadSmallTable(scores);
        } else {
            try {
                checkIndex(index);
                tabix = new TabixReader(scores.toString(), index.toString());
            } catch (RuntimeException e) {
                throw new IOException("Cannot open the OncodriveFML score index. Check the BGZF table and its .tbi.", e);
            }
        }
    }

    private static void checkIndex(Path index) throws IOException {
        // Inspect the fixed TBI header without materializing a second copy of a genome-scale index.
        try (var in = new BlockCompressedInputStream(index.toFile())) {
            byte[] bytes = in.readNBytes(24);
            var header = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN);
            if (bytes.length != 24 || header.getInt() != 0x01494254 || header.getInt() <= 0
                    || header.getInt() != 0 || header.getInt() != 1 || header.getInt() != 2 || header.getInt() != 2)
                throw new IOException("Expected a one-based point index. Rebuild with tabix -s 1 -b 2 -e 2.");
        }
    }

    private static IOException needIndex() {
        return new IOException("Unindexed scores exceed 250000 rows or 16 MiB. BGZF-compress the sorted table "
                + "and supply a matching .tbi built with tabix -s 1 -b 2 -e 2.");
    }

    private void loadSmallTable(Path scores) throws IOException {
        if (Files.size(scores) > MAX_BYTES) throw needIndex();
        int count = 0, size = 0;
        try (var input = IntogenTables.reader(scores)) {
            // Bound both the decoded stream and each record, even for compressed inputs.
            var line = new StringBuilder();
            for (int c; ; ) {
                c = input.read();
                if (c == -1 && line.isEmpty()) break;
                if (c != -1 && ++size > MAX_BYTES) throw needIndex();
                if (c != -1 && c != '\n') {
                    if (line.length() >= 1024) throw new IOException("OncodriveFML score row exceeds 1024 characters");
                    line.append((char)c);
                    continue;
                }
                if (++count > MAX_ROWS) throw needIndex();
                if (!line.isEmpty() && line.charAt(line.length() - 1) == '\r') line.setLength(line.length() - 1);
                var row = parseScore(line.toString(), "line " + count);
                memory.computeIfAbsent(row.chromosome, ignored -> new TreeMap<>())
                        .computeIfAbsent(row.position, ignored -> new ArrayList<>()).add(row);
                line.setLength(0);
                if (c == -1) break;
            }
        }
        if (count == 0) throw new IOException("Empty OncodriveFML score table");
    }

    private static Row parseScore(String line, String location) throws IOException {
        String[] fields = line.split("\t", -1);
        if (fields.length == 5 && !fields[0].isBlank() && fields[0].chars().noneMatch(Character::isWhitespace)
                && fields[2].length() == 1 && "ACGT".contains(fields[2])
                && fields[3].length() == 1 && "ACGT.".contains(fields[3]) && !fields[2].equals(fields[3])
                && NUMBER.matcher(fields[4]).matches()) {
            try {
                int pos = Integer.parseInt(fields[1]);
                double score = Double.parseDouble(fields[4]);
                if (pos > 0 && pos < Integer.MAX_VALUE && Double.isFinite(score))
                    return new Row(fields[0], pos, fields[2].charAt(0), fields[3].charAt(0), score);
            } catch (NumberFormatException ignored) {
                // Report malformed and nonfinite scores alike, with the query or input line.
            }
        }
        throw new IOException("Malformed OncodriveFML score at " + location
                + ". Supply five headerless columns with chromosome, position, REF, ALT and finite score.");
    }

    Map<Integer,List<Score>> scores(Gene gene, SmRegionsReference fasta, List<String> warnings) throws IOException {
        Map<Integer,List<Score>> result = new LinkedHashMap<>();
        long mismatches = 0;
        var chromosome = memory.get(gene.chromosome);
        for (var segment : gene.segments) {
            if (tabix == null) {
                if (chromosome == null) break;
                for (var rows : chromosome.subMap(segment.start, true, segment.end, true).values())
                    for (var row : rows) mismatches += append(row, result, fasta);
            } else {
                if (!tabix.getChromosomes().contains(gene.chromosome)) break;
                String location = gene.chromosome + ":" + segment.start + "-" + segment.end;
                // pytabix 0.0.2 converts the one-based begin to zero-based inside query().
                // The HTSJDK numeric overload takes zero-based, half-open bounds directly.
                try {
                    var it = tabix.query(gene.chromosome, segment.start - 1, segment.end);
                    if (it == null) continue;
                    for (String line; (line = it.next()) != null;) {
                        var row = parseScore(line, location);
                        if (!gene.chromosome.equals(row.chromosome) || row.position < segment.start || row.position > segment.end)
                            throw new IOException("Score index does not match the requested interval " + location);
                        mismatches += append(row, result, fasta);
                    }
                } catch (RuntimeException e) {
                    throw new IOException("Failed score lookup at " + location + ". Check BGZF and matching .tbi.", e);
                }
            }
        }
        if (mismatches != 0) warnings.add(gene.id + " has " + mismatches + " background REF mismatches. "
                + "Retained the score REF and the FASTA triplet as in OncodriveFML. Check the assembly.");
        if (result.isEmpty()) warnings.add("No background scores for " + gene.id
                + ". Check the assembly, score index and unprefixed chromosome names.");
        return result;
    }

    private static int append(Row row, Map<Integer,List<Score>> result, SmRegionsReference fasta) throws IOException {
        var values = result.computeIfAbsent(row.position, ignored -> new ArrayList<>());
        String context = values.isEmpty() ? fasta.bases(row.chromosome, row.position - 1, row.position + 1)
                : values.get(0).change.substring(0, 3);
        if (row.alt == '.') {
            for (char alt : new char[]{'A', 'C', 'G', 'T'})
                if (alt != row.ref) values.add(new Score(row.ref, alt, row.value, context + ">" + alt));
        } else {
            values.add(new Score(row.ref, row.alt, row.value, context + ">" + row.alt));
        }
        return row.ref == context.charAt(1) ? 0 : 1;
    }

    @Override public void close() {
        if (tabix != null) tabix.close();
    }
}
