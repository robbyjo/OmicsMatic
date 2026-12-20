/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.SAMSequenceDictionary;
import java.io.BufferedInputStream;
import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.Collections;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import java.util.zip.GZIPInputStream;

/**
 * Diploid human read_haps marker intake. Both files have one-based, strictly increasing
 * positions within contiguous chromosome blocks. Blocks may occur in either order.
 * Only requested A/C/G/T SNPs require GT first and a PL key. Omit absent sites,
 * non-SNPs, haploids, missing calls and absent PL values (dot, dash or omitted).
 * Reject malformed diploid calls and malformed PL triplets. Homozygous, reverse
 * and low-confidence calls never enter the panel. Report each omission by category.
 */
final class ReadHapsMarkers {
    record Panel(String sample, int requested, int selected, Map<String, List<ReadHapsPairs.Marker>> contigs) {}

    private static final String HEADER = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private final SAMSequenceDictionary dictionary;
    private final int minPL;
    private final Map<String, Positions> targets = new TreeMap<>();
    private int requested, found, selected, unsupported, missing, otherGenotype, reverse, lowPL;

    private ReadHapsMarkers(SAMSequenceDictionary dictionary, int minPL) {
        this.dictionary = dictionary;
        this.minPL = minPL;
    }

    static Panel load(Path reliable, Path vcf, int minPL, SAMSequenceDictionary dictionary,
                      List<String> warnings) throws IOException {
        if (minPL < 0) throw new IOException("Minimum PL must be nonnegative.");
        if (dictionary == null || dictionary.isEmpty()) throw new IOException("Supply the BAM sequence dictionary.");
        var reader = new ReadHapsMarkers(dictionary, minPL);
        reader.positions(reliable);
        String sample = reader.calls(vcf);
        return reader.panel(sample, warnings);
    }

    // Keep one primitive coordinate vector per contig. Advance only forwards through each
    // sorted VCF block, without a boxed hash entry per target or a retained VCF record.
    private static final class Positions {
        private int[] values = new int[64];
        private int size, next;
        final List<ReadHapsPairs.Marker> markers = new ArrayList<>();

        void add(int pos) {
            if (size == values.length) values = Arrays.copyOf(values, size + size / 2);
            values[size++] = pos;
        }

        boolean contains(int pos) {
            while (next < size && values[next] < pos) next++;
            return next < size && values[next] == pos;
        }
    }

    private static BufferedReader open(Path path) throws IOException {
        var raw = new BufferedInputStream(Files.newInputStream(path), 65536);
        try {
            raw.mark(2);
            boolean gzip = raw.read() == 31 && raw.read() == 139;
            raw.reset();
            var stream = gzip ? new GZIPInputStream(raw, 65536) : raw;
            return new BufferedReader(new InputStreamReader(stream, StandardCharsets.UTF_8.newDecoder()), 65536);
        } catch (IOException ex) {
            raw.close();
            throw ex;
        }
    }

    private static boolean identifier(String text) {
        return !text.isEmpty() && !text.equals(".") &&
                text.chars().noneMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c));
    }

    private int length(String name, long line) throws IOException {
        var sequence = dictionary.getSequence(name);
        if (!identifier(name) || name.indexOf(':') >= 0 || sequence == null || !name.equals(sequence.getSequenceName()))
            throw new IOException("Unknown contig on line " + line + ". Match chromosome names exactly to the BAM.");
        return sequence.getSequenceLength();
    }

    private static int number(String text, int from, int to, String field, long line) throws IOException {
        int value = 0;
        if (from >= to) throw new IOException("Empty " + field + " on line " + line + ".");
        for (int i = from; i < to; i++) {
            int digit = text.charAt(i) - '0';
            if (digit < 0 || digit > 9 || value > (Integer.MAX_VALUE - digit) / 10)
                throw new IOException("Invalid nonnegative integer for " + field + " on line " + line + ".");
            value = value * 10 + digit;
        }
        return value;
    }

    private final class Order {
        final Set<String> visited = new HashSet<>();
        String chromosome;
        int limit, last;
        Positions current;

        void check(String row, int chromEnd, int start, int end, boolean reliable, long line) throws IOException {
            if (chromosome == null || chromosome.length() != chromEnd || !row.startsWith(chromosome)) {
                chromosome = row.substring(0, chromEnd);
                if (!visited.add(chromosome))
                    throw new IOException("Repeated contig block on line " + line + ". Keep each contig together.");
                limit = length(chromosome, line);
                current = reliable ? targets.computeIfAbsent(chromosome, k -> new Positions()) : targets.get(chromosome);
                last = 0;
            }
            int pos = number(row, start, end, "POS", line);
            if (pos == 0 || pos > limit) throw new IOException("POS outside the BAM contig on line " + line + ".");
            if (pos <= last) throw new IOException("Duplicate or unsorted POS on line " + line
                    + ". Sort positions strictly within each contig.");
            last = pos;
        }
    }

    private void positions(Path file) throws IOException {
        var order = new Order();
        try (var input = open(file)) {
            long line = 0;
            for (String row; (row = input.readLine()) != null;) {
                line++;
                row = row.strip();
                if (row.isEmpty()) continue;
                int stop = 0;
                while (stop < row.length() && !Character.isWhitespace(row.charAt(stop))) stop++;
                int start = stop;
                while (start < row.length() && Character.isWhitespace(row.charAt(start))) start++;
                if (start == row.length())
                    throw new IOException("Expected two reliable marker columns, chromosome and POS, on line " + line + ".");
                order.check(row, stop, start, row.length(), true, line);
                if (requested == Integer.MAX_VALUE) throw new IOException("Too many reliable positions.");
                order.current.add(order.last);
                requested++;
            }
        }
        if (requested == 0) throw new IOException("Supply a nonempty, headerless list of reliable SNP coordinates.");
    }

    private void declaration(String row, Set<String> declared, long line) throws IOException {
        if (!row.startsWith("##contig=<") || !row.endsWith(">"))
            throw new IOException("Malformed VCF contig declaration on line " + line + ".");
        String name = null;
        Integer size = null;
        boolean quoted = false;
        int start = "##contig=<".length();
        for (int i = start; i < row.length(); i++) {
            char c = row.charAt(i);
            if (c == '\\' && quoted) { i++; continue; }
            if (c == '"') quoted = !quoted;
            if (quoted || c != ',' && i != row.length() - 1) continue;
            String field = row.substring(start, i).strip();
            start = i + 1;
            if (field.startsWith("ID=")) {
                if (name != null) throw new IOException("Duplicate VCF contig ID field on line " + line + ".");
                name = field.substring(3);
            } else if (field.startsWith("length=")) {
                if (size != null) throw new IOException("Duplicate VCF contig length on line " + line + ".");
                size = number(field, 7, field.length(), "contig length", line);
            }
        }
        if (quoted || name == null || !declared.add(name))
            throw new IOException("Malformed or duplicate VCF contig declaration on line " + line + ".");
        int expected = length(name, line);
        if (size != null && size != expected)
            throw new IOException("VCF contig length differs from the BAM on line " + line + ".");
    }

    private String calls(Path file) throws IOException {
        var order = new Order();
        var declared = new HashSet<String>();
        try (var input = open(file)) {
            String version = input.readLine();
            if (version == null || !version.matches("##fileformat=VCFv4\\.[0-9]+"))
                throw new IOException("Supply a VCF 4.x file with a single sample.");
            long line = 1;
            String row;
            while ((row = input.readLine()) != null && row.startsWith("##")) {
                line++;
                if (row.startsWith("##fileformat=")) throw new IOException("Repeated VCF version header.");
                if (row.startsWith("##contig=")) declaration(row, declared, line);
            }
            line++;
            if (row == null || !row.startsWith(HEADER) || !identifier(row.substring(HEADER.length())))
                throw new IOException("Expected the VCF #CHROM header with FORMAT and exactly one named sample.");
            String sample = row.substring(HEADER.length());
            int[] tabs = new int[9];
            while ((row = input.readLine()) != null) {
                line++;
                int start = 0;
                for (int i = 0; i < tabs.length; i++) {
                    tabs[i] = row.indexOf('\t', start);
                    if (tabs[i] <= start) throw badRow(line);
                    start = tabs[i] + 1;
                }
                if (start == row.length() || row.indexOf('\t', start) != -1) throw badRow(line);
                order.check(row, tabs[0], tabs[0] + 1, tabs[1], false, line);
                if (order.current != null && order.current.contains(order.last)) {
                    found++;
                    inspect(row, tabs, order, line);
                }
            }
            return sample;
        }
    }

    private static IOException badRow(long line) {
        return new IOException("Expected ten nonempty tab-separated fields on VCF line " + line + ".");
    }

    private String lastFormat;
    private int pl, fields;

    // FORMAT is usually shared by millions of consecutive rows. Locate PL once per change.
    private void format(String row, int start, int end, long line) throws IOException {
        if (lastFormat != null && lastFormat.length() == end - start && row.startsWith(lastFormat, start)) return;
        lastFormat = row.substring(start, end);
        String[] keys = lastFormat.split(":", -1);
        if (!keys[0].equals("GT")) throw new IOException("GT must be first in FORMAT on VCF line " + line + ".");
        pl = -1;
        fields = keys.length;
        Set<String> seen = new HashSet<>();
        for (int i = 0; i < fields; i++) {
            if (!identifier(keys[i]) || !seen.add(keys[i]))
                throw new IOException("Invalid or duplicate FORMAT key on VCF line " + line + ".");
            if (keys[i].equals("PL")) pl = i;
        }
        if (pl == -1) throw new IOException("Missing PL in FORMAT on VCF line " + line + ".");
    }

    private void inspect(String row, int[] tab, Order order, long line) throws IOException {
        if (tab[3] - tab[2] != 2 || tab[4] - tab[3] != 2) {
            unsupported++;
            return;
        }
        char ref = Character.toUpperCase(row.charAt(tab[2] + 1));
        char alt = Character.toUpperCase(row.charAt(tab[3] + 1));
        if ("ACGT".indexOf(ref) == -1 || "ACGT".indexOf(alt) == -1) {
            unsupported++;
            return;
        }
        if (ref == alt) throw new IOException("REF and ALT must differ on VCF line " + line + ".");
        format(row, tab[7] + 1, tab[8], line);
        String[] call = row.substring(tab[8] + 1).split(":", -1);
        if (call.length > fields) throw new IOException("Extra sample fields on VCF line " + line + ".");
        for (String value : call) if (value.isEmpty()) throw badRow(line);
        String gt = call[0];
        if (gt.equals(".")) { missing++; return; }
        if (gt.equals("0") || gt.equals("1")) { unsupported++; return; }
        if (gt.length() != 3 || "/|".indexOf(gt.charAt(1)) == -1 ||
                "01.".indexOf(gt.charAt(0)) == -1 || "01.".indexOf(gt.charAt(2)) == -1)
            throw new IOException("Invalid diploid biallelic GT on VCF line " + line + ".");
        if (gt.indexOf('.') >= 0 || pl >= call.length || call[pl].equals(".") || call[pl].equals("-")) {
            missing++;
            return;
        }
        String likelihoods = call[pl];
        int first = likelihoods.indexOf(','), second = likelihoods.indexOf(',', first + 1);
        if (first < 1 || second <= first + 1 || likelihoods.indexOf(',', second + 1) >= 0)
            throw new IOException("Expected three PL values on VCF line " + line + ".");
        int homRef = number(likelihoods, 0, first, "PL", line);
        number(likelihoods, first + 1, second, "PL", line);
        int homAlt = number(likelihoods, second + 1, likelihoods.length(), "PL", line);

        // read_haps.cc (763b74e) checks allele order literally. Do not flip reverse calls.
        if (gt.charAt(0) == gt.charAt(2)) { otherGenotype++; return; }
        if (gt.charAt(0) == '1') { reverse++; return; }
        if (homRef < minPL || homAlt < minPL) { lowPL++; return; }
        String id = row.substring(tab[1] + 1, tab[2]);
        if (id.equals(".")) id = order.chromosome + ":" + order.last;
        else if (!identifier(id)) throw new IOException("Invalid marker ID on VCF line " + line + ".");
        order.current.markers.add(new ReadHapsPairs.Marker(order.last - 1, id, ref, alt));
        selected++;
    }

    private Panel panel(String sample, List<String> warnings) {
        var contigs = new TreeMap<String, List<ReadHapsPairs.Marker>>();
        targets.forEach((name, positions) -> contigs.put(name, List.copyOf(positions.markers)));
        if (requested > found) warnings.add((requested - found)
                + " reliable positions were absent from the VCF. Check the reference build and call set.");
        if (unsupported > 0) warnings.add(unsupported
                + " reliable records skipped. Supply diploid biallelic SNPs with A/C/G/T alleles.");
        if (missing > 0) warnings.add(missing + " reliable SNPs skipped for missing GT or PL. Check the VCF calls.");
        if (otherGenotype > 0) warnings.add(otherGenotype + " homozygous reliable SNPs omitted.");
        if (reverse > 0) warnings.add(reverse + " reverse heterozygotes (1/0 or 1|0) omitted. "
                + "The original accepts 0/1 and 0|1 only. Preserve allele order.");
        if (lowPL > 0) warnings.add(lowPL + " heterozygotes fell below the minimum PL of " + minPL
                + " for at least one homozygous genotype.");
        if (selected == 0) warnings.add("No reliable SNPs passed. Check positions, GT orientation and PL.");
        return new Panel(sample, requested, selected, Collections.unmodifiableMap(contigs));
    }
}
