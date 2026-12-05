/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.omics;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.*;

/** Human collection queries from the original three-table msigdbr 7.5.1 data model. */
public final class MsigdbrHuman {
    private MsigdbrHuman() {}

    public static final String ARCHIVE_SHA256 = "dc30487bdf3594425ae9faec1ca0d7d0cd7278f4f177689133f92880e74acaca";
    static final String HEADER = "gs_cat\tgs_subcat\tgs_name\tgene_symbol\tentrez_gene\tensembl_gene"
            + "\thuman_gene_symbol\thuman_entrez_gene\thuman_ensembl_gene\tgs_id\tgs_pmid\tgs_geoid"
            + "\tgs_exact_source\tgs_url\tgs_description";
    private static final String SET_HEADER = "gs_name\tgs_id\tgs_cat\tgs_subcat\tgs_pmid\tgs_geoid\tgs_exact_source\tgs_url\tgs_description";
    private static final String GENE_HEADER = "gene_id\thuman_gene_symbol\thuman_entrez_gene\thuman_ensembl_gene";
    private record Table(String name, int rows, String sha256) {}
    private static final List<Table> TABLES = List.of(
            new Table("sets", 32880, "bc8dd251f81bc2cb70b3abd802bbca2a3458fc35b0ba10488a9a2eaa20eb768b"),
            new Table("memberships", 3906883, "bd0367b8f358dfe11d013144b62110d468168fed65533014e7ec9480b85c2b42"),
            new Table("genes", 70538, "b2519837120e169e3a4ea796ca35b07e127e25bdba26dc07b12eed0666bbec2b"));

    /** Verifies the complete exported bundle, including all three table digests. */
    public static long query(Path bundle, String category, String subcategory, Writer out) throws IOException {
        Properties manifest = new Properties();
        try (Reader input = Files.newBufferedReader(bundle.resolve("bundle.properties"), StandardCharsets.UTF_8)) {
            manifest.load(input);
        }
        if (!"7.5.1".equals(manifest.getProperty("release")) || !ARCHIVE_SHA256.equals(manifest.getProperty("source_sha256"))
                || !"escaped-tsv-v1".equals(manifest.getProperty("format"))) {
            throw new IOException("Expected a complete human msigdbr 7.5.1 bundle. Rerun export_7_5_1.R.");
        }
        // Verify while consuming each file. Query never reopens a verified input.
        try (TableInput sets = new TableInput(bundle, manifest, TABLES.get(0));
             TableInput edges = new TableInput(bundle, manifest, TABLES.get(1));
             TableInput genes = new TableInput(bundle, manifest, TABLES.get(2))) {
            long count = query(sets.reader, edges.reader, genes.reader, category, subcategory, out);
            sets.verify(); edges.verify(); genes.verify();
            return count;
        }
    }

    private static final class TableInput implements AutoCloseable {
        private final Table table;
        private final MessageDigest digest;
        private final BufferedReader reader;
        TableInput(Path bundle, Properties manifest, Table table) throws IOException {
            this.table = table;
            if (!String.valueOf(table.rows).equals(manifest.getProperty(table.name + "_rows"))
                    || !table.sha256.equals(manifest.getProperty(table.name + "_sha256"))) {
                throw new IOException("Unexpected " + table.name + " manifest entry. Export the complete release again.");
            }
            try { digest = MessageDigest.getInstance("SHA-256"); }
            catch (NoSuchAlgorithmException e) { throw new IllegalStateException(e); }
            reader = new BufferedReader(new InputStreamReader(new DigestInputStream(
                    Files.newInputStream(bundle.resolve(table.name + ".tsv")), digest), StandardCharsets.UTF_8), 65536);
        }
        void verify() throws IOException {
            if (!table.sha256.equals(HexFormat.of().formatHex(digest.digest()))) {
                throw new IOException("Checksum mismatch in " + table.name + ".tsv. Export a fresh bundle.");
            }
        }
        public void close() throws IOException { reader.close(); }
    }

    private static final class Indices {
        private int[] data = new int[4];
        private int size;
        void add(int value) {
            if (size == data.length) data = Arrays.copyOf(data, size * 2);
            data[size++] = value;
        }
    }

    private record GeneSet(String id, String name, String category, String subcategory, String prefix, String suffix) {}
    private record Identity(String ensembl, String symbol, String fields) {}
    private record Row(GeneSet set, Identity human, Identity target) {}

    // Compare Unicode scalar values, which orders valid UTF-8 identically to bytewise LC_COLLATE=C.
    private static final Comparator<String> C_ORDER = Comparator.nullsLast((a, b) -> {
        int i = 0, j = 0;
        while (i < a.length() && j < b.length()) {
            int left = a.codePointAt(i), right = b.codePointAt(j);
            if (left != right) return Integer.compare(left, right);
            i += Character.charCount(left);
            j += Character.charCount(right);
        }
        return Integer.compare(a.length() - i, b.length() - j);
    });
    private static final Comparator<Row> ROW_ORDER = Comparator.comparing((Row row) -> row.human.symbol, C_ORDER)
            .thenComparing(row -> row.target.symbol, C_ORDER);

    static long query(BufferedReader setTable, BufferedReader memberships, BufferedReader geneTable,
                      String category, String subcategory, Writer out) throws IOException {
        List<GeneSet> sets = selectSets(setTable, category, subcategory);
        List<Identity> identities = new ArrayList<>();
        Map<String, Indices> geneIds = new HashMap<>();
        header(geneTable, GENE_HEADER);
        for (String line; (line = geneTable.readLine()) != null;) {
            String[] f = fields(line, 4);
            geneIds.computeIfAbsent(f[0], k -> new Indices()).add(identities.size());
            identities.add(new Identity(f[3], decode(f[1]), f[1] + "\t" + f[2] + "\t" + f[3]));
        }
        Map<String, Indices> bySet = new HashMap<>();
        for (GeneSet set : sets) bySet.computeIfAbsent(set.id, k -> new Indices());
        header(memberships, "gs_id\tgene_id");
        for (String line; (line = memberships.readLine()) != null;) {
            int tab = line.indexOf('\t');
            if (tab < 0 || line.indexOf('\t', tab + 1) >= 0) throw new IOException("Malformed membership row");
            Indices members = bySet.get(line.substring(0, tab));
            if (members == null) continue;
            Indices matches = geneIds.get(line.substring(tab + 1));
            if (matches != null) for (int i = 0; i < matches.size; i++) members.add(matches.data[i]);
        }

        // Distinct projected identifiers are drawn only from genes in the selected sets.
        // LinkedHashSet preserves dplyr's first-appearance order for a later stable sort.
        Map<String, LinkedHashSet<Identity>> targets = new HashMap<>();
        BitSet seen = new BitSet(identities.size());
        for (GeneSet set : sets) {
            Indices members = bySet.get(set.id);
            for (int i = 0; i < members.size; i++) {
                int index = members.data[i];
                if (!seen.get(index)) {
                    seen.set(index);
                    Identity identity = identities.get(index);
                    targets.computeIfAbsent(identity.ensembl, k -> new LinkedHashSet<>()).add(identity);
                }
            }
        }

        out.write(HEADER);
        out.write('\n');
        sets.sort(Comparator.comparing(GeneSet::name, C_ORDER));
        long count = 0;
        for (int first = 0; first < sets.size();) {
            int end = first;
            List<Row> rows = new ArrayList<>();
            // A single gene-set name is sufficient to finalize the two remaining sort keys.
            do {
                GeneSet set = sets.get(end++);
                Indices members = bySet.get(set.id);
                for (int i = 0; i < members.size; i++) {
                    Identity human = identities.get(members.data[i]);
                    for (Identity target : targets.get(human.ensembl)) rows.add(new Row(set, human, target));
                }
            } while (end < sets.size() && Objects.equals(sets.get(end).name, sets.get(first).name));
            rows.sort(ROW_ORDER);
            for (Row row : rows) {
                out.write(row.set.prefix); out.write(row.target.fields); out.write('\t');
                out.write(row.human.fields); out.write(row.set.suffix);
            }
            count += rows.size();
            first = end;
        }
        return count;
    }

    private static List<GeneSet> selectSets(BufferedReader table, String category, String subcategory) throws IOException {
        header(table, SET_HEADER);
        List<GeneSet> sets = new ArrayList<>();
        for (String line; (line = table.readLine()) != null;) {
            String[] f = fields(line, 9);
            String cat = decode(f[2]);
            if (category == null || category.equals(cat)) {
                String prefix = f[2] + "\t" + f[3] + "\t" + f[0] + "\t";
                String suffix = "\t" + f[1] + "\t" + String.join("\t", Arrays.copyOfRange(f, 4, 9)) + "\n";
                sets.add(new GeneSet(f[1], decode(f[0]), cat, decode(f[3]), prefix, suffix));
            }
        }
        if (category != null && sets.isEmpty()) throw new IOException("unknown category: " + category);
        if (subcategory != null) {
            boolean exact = sets.stream().anyMatch(set -> subcategory.equals(set.subcategory));
            sets.removeIf(set -> {
                String value = set.subcategory;
                if (value == null) return true;
                return !subcategory.equals(exact ? value : value.substring(value.lastIndexOf(':') + 1));
            });
            if (sets.isEmpty()) throw new IOException("unknown subcategory: " + subcategory);
        }
        return sets;
    }

    private static void header(BufferedReader in, String expected) throws IOException {
        if (!expected.equals(in.readLine())) throw new IOException("Unexpected input header. Expected " + expected);
    }

    private static String[] fields(String line, int count) throws IOException {
        String[] values = line.split("\t", -1);
        if (values.length != count) throw new IOException("Malformed input row. Expected " + count + " columns.");
        return values;
    }

    private static String decode(String encoded) throws IOException {
        if (encoded.equals("\\N")) return null;
        if (encoded.indexOf('\\') < 0) return encoded;
        StringBuilder value = new StringBuilder();
        for (int i = 0; i < encoded.length(); i++) {
            char ch = encoded.charAt(i);
            if (ch != '\\') { value.append(ch); continue; }
            if (++i == encoded.length()) throw new IOException("Truncated field escape");
            value.append(switch (encoded.charAt(i)) {
                case '\\' -> '\\'; case 't' -> '\t'; case 'r' -> '\r'; case 'n' -> '\n';
                default -> throw new IOException("Invalid field escape");
            });
        }
        return value.toString();
    }
}
