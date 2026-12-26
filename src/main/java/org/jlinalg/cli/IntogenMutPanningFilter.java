/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.regex.Pattern;

/** MutPanningV2 Filter_Step3, applied to one cohort and one explicitly supplied mask. */
final class IntogenMutPanningFilter {
    private IntogenMutPanningFilter() {}

    private static final String OUTPUT = "Name\tTargetSize\tTargetSizeSyn\tCount\tCountSyn\tSignificance\tFDR";
    private static final List<String> FIELDS = List.of("Name", "TargetSize", "TargetSizeSyn", "Count",
            "CountSyn", "SignificanceSyn", "FDRSyn", "Significance", "FDR");
    private static final Pattern NUMBER = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    private record Gene(String original, String name, double size, double synSize, int count,
                        int synCount, double synFdr, double p, double fdr) {
        String line() {
            return name + "\t" + size + "\t" + synSize + "\t" + count + "\t" + synCount + "\t" + p + "\t" + fdr;
        }
    }

    static Map<String,Object> run(Path raw, Path masked, Path reference, Path products, List<String> warnings)
            throws IOException {
        var symbols = symbols(reference.resolve("ApprovedSymbols.txt"));
        var blacklist = names(reference.resolve("BlackList.txt"), symbols, false);
        var census = names(reference.resolve("census.csv"), symbols, true);
        List<Gene> genes = readGenes(raw, symbols);
        Set<String> masks = readMasks(masked, symbols);
        if (masks.isEmpty())
            warnings.add("The MutPanning mask is empty. Verify BLAT and Filter_Step2 completed for this cohort.");
        var seen = new HashSet<String>();
        var passed = new ArrayList<Gene>();
        var audit = new StringBuilder("Original\tName\tFDRSynBelow025\tMasked\tBlacklisted\tCensus\tDecision\n");
        int synonymous = 0, maskedRows = 0, blacklisted = 0, rescued = 0, renamed = 0;
        for (Gene gene : genes) {
            seen.add(gene.name);
            if (!gene.name.equals(gene.original)) renamed++;
            boolean syn = gene.synFdr < 0.25;
            // The original index_gene lookup finds only the first row with this normalized symbol.
            boolean mask = masks.remove(gene.name);
            boolean black = blacklist.contains(gene.name);
            boolean listed = census.contains(gene.name);
            if (syn) synonymous++;
            if (mask) maskedRows++;
            if (black) blacklisted++;
            boolean reject = syn || mask || black;
            if (reject && listed) rescued++;
            if (!reject || listed) passed.add(gene);
            audit.append(gene.original).append('\t').append(gene.name).append('\t').append(syn)
                    .append('\t').append(mask).append('\t').append(black).append('\t').append(listed)
                    .append('\t').append(!reject ? "PASS" : listed ? "RESCUED" : "REMOVED").append('\n');
        }
        if (!masks.isEmpty())
            throw new IOException("MutPanning mask has " + masks.size()
                    + " symbol(s) absent from raw results. Check cohort and reference versions.");
        int duplicates = genes.size() - seen.size();
        if (duplicates > 0)
            warnings.add("MutPanning has " + duplicates + " repeated normalized symbol row(s). Only the first "
                    + "occurrence receives a BLAT mask. Review filter-audit.tsv before combining results.");
        if (passed.isEmpty()) warnings.add("No MutPanning genes passed. Do not use a header-only table for fit.");
        // Stable sorting preserves source order for exact ties, including signed zero.
        passed.sort(Comparator.comparingDouble((Gene gene) -> gene.fdr == 0 ? 0 : gene.fdr)
                .thenComparing(Comparator.comparingInt(Gene::count).reversed()));
        Files.writeString(products.resolve("filter-audit.tsv"), audit, StandardOpenOption.CREATE_NEW);
        try (var out = Files.newBufferedWriter(products.resolve("mutpanning.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write(OUTPUT + "\n");
            for (Gene gene : passed) out.write(gene.line() + "\n");
        }
        return Map.of("raw_rows", genes.size(), "passed", passed.size(), "removed", genes.size() - passed.size(),
                "synonymous", synonymous, "masked", maskedRows, "blacklisted", blacklisted, "rescued", rescued,
                "renamed", renamed, "duplicate_symbols", duplicates, "warnings", warnings);
    }

    private static Map<String,String> symbols(Path path) throws IOException {
        var result = new HashMap<String,String>();
        var approved = new HashSet<String>();
        try (var in = reader(path)) {
            header(in, path);
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length < 5) throw new IOException("Expected at least five fields in ApprovedSymbols.txt");
                String name = symbol(row[0], path);
                approved.add(name);
                for (int i : new int[]{3, 4}) {
                    String[] aliases = row[i].split(", ");
                    if (aliases.length == 0 || aliases[0].isEmpty()) continue;
                    for (String alias : aliases) result.put(alias, name);
                }
            }
        }
        if (approved.isEmpty()) throw new IOException("No approved symbols in ApprovedSymbols.txt");
        // Exact approved names outrank aliases. For shared aliases the last mapping wins.
        for (String name : approved) result.put(name, name);
        return result;
    }

    private static Set<String> names(Path path, Map<String,String> symbols, boolean census) throws IOException {
        var result = new HashSet<String>();
        try (var in = reader(path)) {
            if (census) header(in, path);
            for (String line; (line = in.readLine()) != null;) {
                String key = symbol(line.split(census ? "," : "\t", 2)[0], path);
                result.add(symbols.getOrDefault(key, key));
            }
        }
        return result;
    }

    private static Set<String> readMasks(Path path, Map<String,String> symbols) throws IOException {
        var result = new HashSet<String>();
        try (var in = reader(path)) {
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length != 1 && (row.length != 4 || row[1].isBlank()
                        || count(row[2], "mask position") == 0))
                    throw new IOException("Malformed MutPanning mask. Supply gene names or four-column MaskedPositions.");
                if (row.length == 4) count(row[3], "mask alternate index");
                String key = symbol(row[0], path);
                result.add(symbols.getOrDefault(key, key));
            }
        }
        return result;
    }

    private static List<Gene> readGenes(Path path, Map<String,String> symbols) throws IOException {
        List<Gene> genes = new ArrayList<>();
        try (var in = reader(path)) {
            List<String> columns = Arrays.asList(header(in, path).split("\t", -1));
            int[] idx = new int[FIELDS.size()];
            for (int i = 0; i < idx.length; i++) {
                String label = FIELDS.get(i);
                idx[i] = columns.indexOf(label);
                if (idx[i] < 0 || columns.lastIndexOf(label) != idx[i])
                    throw new IOException("Expected one MutPanning raw column named " + label);
            }
            for (String line; (line = in.readLine()) != null;) {
                String[] row = line.split("\t", -1);
                if (row.length != columns.size()) throw new IOException("Ragged MutPanning raw table");
                String key = symbol(row[idx[0]], path);
                number(row[idx[5]], 5);
                genes.add(new Gene(key, symbols.getOrDefault(key, key), number(row[idx[1]], 1), number(row[idx[2]], 2),
                        count(row[idx[3]], "Count"), count(row[idx[4]], "CountSyn"), number(row[idx[6]], 6),
                        number(row[idx[7]], 7), number(row[idx[8]], 8)));
            }
        }
        if (genes.isEmpty()) throw new IOException("Empty MutPanning raw gene table");
        return genes;
    }

    private static BufferedReader reader(Path path) throws IOException {
        if (!Files.isRegularFile(path, LinkOption.NOFOLLOW_LINKS))
            throw new IOException("Supply a regular MutPanning input file for " + path.getFileName());
        return Files.newBufferedReader(path);
    }

    private static String header(BufferedReader in, Path path) throws IOException {
        String header = in.readLine();
        if (header == null || header.isBlank()) throw new IOException("Missing header in " + path.getFileName());
        return header;
    }

    private static String symbol(String value, Path path) throws IOException {
        if (value.isBlank() || !value.equals(value.strip()) || value.chars().anyMatch(Character::isISOControl))
            throw new IOException("Malformed gene symbol in " + path.getFileName());
        return value;
    }

    private static double number(String text, int column) throws IOException {
        double x = NUMBER.matcher(text).matches() ? Double.parseDouble(text) : Double.NaN;
        if (!Double.isFinite(x) || x < 0 || (column >= 5 && x > 1))
            throw new IOException("Invalid MutPanning " + FIELDS.get(column));
        return x;
    }

    private static int count(String text, String label) throws IOException {
        try {
            int value = Integer.parseInt(text);
            if (value >= 0) return value;
        } catch (NumberFormatException ignored) { }
        throw new IOException("Expected a nonnegative integer for MutPanning " + label);
    }
}
