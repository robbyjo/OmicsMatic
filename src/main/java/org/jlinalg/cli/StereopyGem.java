/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.util.SortingCollection;
import java.io.*;
import java.nio.channels.Channels;
import java.nio.channels.FileChannel;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.GZIPInputStream;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.csv.CSVFormat;
import org.apache.commons.csv.CSVRecord;

/** Default sparse bin GEM reader in Stereopy 1.1.0. File-backed sorting bounds raw-row memory. */
final class StereopyGem {
    private record Entry(int gene, long bin, int count) {}
    private record Occurrence(long bin, long originalRow) {}
    private static final int SORT_RECORDS = 250_000;
    private static final long UINT32_MAX = 0xffff_ffffL;
    private static final Set<String> NA = Set.of("", "#N/A", "#N/A N/A", "#NA", "-1.#IND", "-1.#QNAN",
            "-NaN", "-nan", "1.#IND", "1.#QNAN", "<NA>", "N/A", "NA", "NULL", "NaN", "None", "n/a", "nan", "null");
    private static final Comparator<Entry> ORDER = (a,b) -> {
        int cmp = Integer.compare(a.gene(), b.gene());
        return cmp != 0 ? cmp : Long.compareUnsigned(a.bin(), b.bin());
    };
    private static final CSVFormat GEM = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false)
            .setIgnoreEmptyLines(true).setCommentMarker('#').setHeader().setSkipHeaderRecord(true).get();
    private static final CSVFormat TSV = CSVFormat.TDF.builder().setIgnoreSurroundingSpaces(false).get();

    private static final class Gene {
        final String id;
        final int originalIndex;
        final Map<String,Occurrence> names = new HashMap<>();
        long offset;
        int entries;
        Gene(String id, int originalIndex) { this.id = id; this.originalIndex = originalIndex; }
        void observeName(String name, long spot, long row) {
            Occurrence prior = names.get(name);
            if (prior == null || Long.compareUnsigned(spot, prior.bin()) < 0)
                names.put(name, new Occurrence(spot, row));
        }
    }

    static void bin(Path input, int size, Path work, Path results, Map<String,Object> manifest) throws IOException {
        var genes = new LinkedHashMap<String,Gene>();
        var spots = new HashMap<Long,Integer>();
        var entries = SortingCollection.newInstance(Entry.class, new Codec(), ORDER, SORT_RECORDS, work);
        entries.setDestructiveIteration(true);
        long rows = 0, dropped = 0;
        long minX = Long.MAX_VALUE, minY = Long.MAX_VALUE, maxX = 0, maxY = 0;
        boolean hasNames;
        Path counts = work.resolve("counts-by-gene.bin");
        try {
            try (var raw = Files.newInputStream(input);
                 var stream = input.getFileName().toString().endsWith(".gz") ? new GZIPInputStream(raw, 65536) : raw;
                 var reader = new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8), 65536);
                 var csv = GEM.parse(reader)) {
                List<String> header = csv.getHeaderNames();
                if (new HashSet<>(header).size() != header.size()) throw new IOException("Duplicate GEM column names.");
                int idCol = find(header, true, "geneID"), xCol = find(header, true, "x"), yCol = find(header, true, "y");
                int umi = find(header, true, "MIDCounts", "MIDCount", "UMICount");
                int cell = find(header, false, "CellID", "label", "cell_id"), name = find(header, false, "geneName");
                hasNames = name >= 0;
                for (CSVRecord row : csv) {
                    rows++;
                    String id = value(row, idCol), x = value(row, xCol), y = value(row, yCol), count = value(row, umi);
                    String symbol = hasNames ? value(row, name) : null;
                    if (NA.contains(id) || NA.contains(x) || NA.contains(y) || NA.contains(count)
                            || hasNames && NA.contains(symbol) || cell >= 0 && NA.contains(value(row, cell))) {
                        dropped++;
                        continue;
                    }
                    long px = integer(x, "x", rows), py = integer(y, "y", rows);
                    if (px < 0 || px > UINT32_MAX || py < 0 || py > UINT32_MAX)
                        throw new IOException("Native grid coordinates must be unsigned 32-bit integers at GEM row " + rows + ". Use stereopy-convert for other coordinate types.");
                    minX = Math.min(minX, px); maxX = Math.max(maxX, px);
                    minY = Math.min(minY, py); maxY = Math.max(maxY, py);
                    long bin = ((px / size * size) << 32) | (py / size * size);
                    Gene gene = genes.computeIfAbsent(id, key -> new Gene(key, genes.size()));
                    spots.putIfAbsent(bin, -1);
                    if (hasNames) gene.observeName(symbol, bin, rows);
                    entries.add(new Entry(gene.originalIndex, bin, (int)integer(count, "UMICount", rows)));
                }
            }
            if (genes.isEmpty()) throw new IOException("No complete GEM rows remain; inspect required columns and missing values.");
            entries.doneAdding();
            List<Gene> order = new ArrayList<>(genes.values());
            long distinct = writeAggregated(entries, order, counts);
            boolean numeric = orderGenes(order);
            List<String> symbols = hasNames ? orderedNames(order) : List.of();
            if (hasNames && symbols.size() != order.size())
                throw new IOException("Stereopy 1.1.0 geneName.unique() length " + symbols.size()
                        + " differs from geneID.unique() length " + order.size() + "; the source gene table cannot be assigned.");
            writeTables(counts, results, order, spots, symbols, distinct, numeric);
            manifest.put("input_rows", rows);
            manifest.put("dropped_missing_rows", dropped);
            manifest.put("n_spots", spots.size());
            manifest.put("n_genes", order.size());
            manifest.put("stored_entries", distinct);
            manifest.put("matrix_dtype", "int32");
            manifest.put("input_coordinate_bounds", Map.of("minX", minX, "maxX", maxX, "minY", minY, "maxY", maxY));
        } finally {
            entries.cleanup();
        }
    }

    private static int find(List<String> header, boolean required, String... accepted) throws IOException {
        int found = -1;
        for (String col : accepted) {
            int index = header.indexOf(col);
            if (index < 0) continue;
            if (found >= 0) throw new IOException("Ambiguous GEM aliases: " + String.join(", ", accepted) + ". Use stereopy-convert to inspect the original reader.");
            found = index;
        }
        if (found < 0 && required) throw new IOException("Missing GEM column: " + String.join(" or ", accepted));
        return found;
    }

    private static String value(CSVRecord row, int col) { return col < row.size() ? row.get(col) : ""; }

    private static long integer(String text, String name, long row) throws IOException {
        try { return Long.parseLong(text.trim()); }
        catch (NumberFormatException e) {
            try { return new java.math.BigDecimal(text.trim()).longValueExact(); }
            catch (ArithmeticException | NumberFormatException invalid) {
                throw new IOException("Expected an integer " + name + " at GEM row " + row + ". Use stereopy-convert for other numeric types.", invalid);
            }
        }
    }

    private static long writeAggregated(SortingCollection<Entry> entries, List<Gene> genes, Path path) throws IOException {
        long count = 0;
        try (var out = new DataOutputStream(new BufferedOutputStream(Files.newOutputStream(path)));
             var it = entries.iterator()) {
            Entry first = it.hasNext() ? it.next() : null;
            while (first != null) {
                Gene gene = genes.get(first.gene());
                if (gene.entries == 0) gene.offset = count * (Long.BYTES + Integer.BYTES);
                long bin = first.bin();
                int sum = first.count();
                Entry next = it.hasNext() ? it.next() : null;
                while (next != null && next.gene() == first.gene() && next.bin() == bin) {
                    sum += next.count(); // scipy CSR sums duplicate coordinates in the source int32 dtype.
                    next = it.hasNext() ? it.next() : null;
                }
                out.writeLong(bin); out.writeInt(sum);
                gene.entries++; count++;
                first = next;
            }
        }
        return count;
    }

    private static boolean orderGenes(List<Gene> genes) throws IOException {
        var numericIds = new HashMap<String,Long>();
        boolean allNumbers = true;
        for (Gene gene : genes) {
            try { numericIds.put(gene.id, Long.parseLong(gene.id.trim())); }
            catch (NumberFormatException e) {
                try { Double.parseDouble(gene.id.trim()); }
                catch (NumberFormatException text) { allNumbers = false; break; }
            }
        }
        if (!allNumbers) {
            genes.sort((a,b) -> compareText(a.id, b.id));
            return false;
        }
        if (numericIds.size() != genes.size() || new HashSet<>(numericIds.values()).size() != genes.size())
            throw new IOException("Numeric-only GEM gene identifiers must have unique signed integer representations for native binning. Use stereopy-convert for pandas numeric-ID coercion.");
        genes.sort(Comparator.comparingLong(g -> numericIds.get(g.id)));
        return true;
    }

    private static int compareText(String left, String right) {
        int i = 0, j = 0;
        while (i < left.length() && j < right.length()) {
            int a = left.codePointAt(i), b = right.codePointAt(j);
            if (a != b) return Integer.compare(a, b);
            i += Character.charCount(a); j += Character.charCount(b);
        }
        return Integer.compare(left.length() - i, right.length() - j);
    }

    private static List<String> orderedNames(List<Gene> genes) {
        Set<String> names = new LinkedHashSet<>();
        for (Gene gene : genes) {
            gene.names.entrySet().stream().sorted((a,b) -> {
                int order = Long.compareUnsigned(a.getValue().bin(), b.getValue().bin());
                return order == 0 ? Long.compare(a.getValue().originalRow(), b.getValue().originalRow()) : order;
            }).forEachOrdered(e -> names.add(e.getKey()));
        }
        return new ArrayList<>(names);
    }

    private static String realName(String name) {
        int split = name.lastIndexOf('_');
        if (split <= 0 || split == name.length() - 1) return name;
        return name.substring(split + 1).codePoints().allMatch(Character::isDigit) ? name.substring(0, split) : name;
    }

    private static void writeTables(Path data, Path result, List<Gene> genes, Map<Long,Integer> spots,
                                    List<String> symbols, long entries, boolean numericIds) throws IOException {
        try (var channel = FileChannel.open(data);
             var spotsOut = Files.newBufferedWriter(result.resolve("spots.tsv"));
             var genesOut = Files.newBufferedWriter(result.resolve("genes.tsv"));
             var gz = new GZIPOutputStream(Files.newOutputStream(result.resolve("matrix.mtx.gz")), 65536);
             var matrix = new BufferedWriter(new OutputStreamWriter(gz, StandardCharsets.UTF_8), 65536)) {
            matrix.write("%%MatrixMarket matrix coordinate integer general\n" + spots.size() + " " + genes.size() + " " + entries + "\n");
            spotsOut.write("spot\tx\ty\n");
            genesOut.write(symbols.isEmpty() ? "gene_id\n" : "gene_id\tgene_name_underline\treal_gene_name\n");
            int allocated = 0;
            for (int col = 0; col < genes.size(); col++) {
                Gene gene = genes.get(col);
                String id = numericIds ? Long.toString(Long.parseLong(gene.id.trim())) : gene.id;
                genesOut.write(symbols.isEmpty() ? TSV.format(id) : TSV.format(id, symbols.get(col), realName(symbols.get(col))));
                genesOut.write('\n');
                channel.position(gene.offset);
                // Each view shares the channel. Reposition it before opening the next buffered view.
                var input = new DataInputStream(new BufferedInputStream(Channels.newInputStream(channel), 8192));
                for (int k = 0; k < gene.entries; k++) {
                    long bin = input.readLong();
                    int sum = input.readInt();
                    int row = spots.get(bin);
                    if (row < 0) {
                        row = ++allocated;
                        spots.put(bin, row);
                        spotsOut.write(Long.toUnsignedString(bin) + "\t" + (bin >>> 32) + "\t" + (bin & UINT32_MAX) + "\n");
                    }
                    matrix.write(row + " " + (col + 1) + " " + sum + "\n");
                }
            }
        }
    }

    private static final class Codec implements SortingCollection.Codec<Entry> {
        private DataInputStream in;
        private DataOutputStream out;
        @Override public void setInputStream(InputStream input) { in = new DataInputStream(input); }
        @Override public void setOutputStream(OutputStream output) { out = new DataOutputStream(output); }
        @Override public void encode(Entry e) {
            try { out.writeInt(e.gene()); out.writeLong(e.bin()); out.writeInt(e.count()); }
            catch (IOException ex) { throw new UncheckedIOException(ex); }
        }
        @Override public Entry decode() {
            try {
                int gene;
                try { gene = in.readInt(); } catch (EOFException done) { return null; }
                return new Entry(gene, in.readLong(), in.readInt());
            } catch (IOException ex) { throw new UncheckedIOException(ex); }
        }
        @Override public Codec clone() { return new Codec(); }
    }

    private StereopyGem() {}
}
