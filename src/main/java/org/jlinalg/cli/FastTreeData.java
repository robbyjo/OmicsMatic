/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedReader;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.security.DigestInputStream;
import java.security.MessageDigest;
import java.security.NoSuchAlgorithmException;
import java.util.HashSet;
import java.util.HexFormat;
import java.util.Set;
import java.util.regex.Pattern;
import org.jlinalg.phylogeny.NewickTree;

/** Audits the unchanged default (unquoted-name) FastTree FASTA input and complete stdout tree. */
final class FastTreeData {
    private static final String DNA = "ACGTURYSWKMBDHVNX?-.";
    private static final String AMINO = "ABCDEFGHIJKLMNOPQRSTUVWXYZ*?-.";
    private static final Pattern DECIMAL = Pattern.compile("[+-]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");
    private static final int MAX_HEADER_BYTES = 4999; // FastTree 2.x ReadAlignment uses fgets(buf, 5000).

    record Alignment(int rows, int sites, String sha256, Set<String> taxa) {
        Alignment { taxa = Set.copyOf(taxa); }
    }
    record Tree(int tips, int nodes, int branchLengths, int supports, String sha256) {}

    private FastTreeData() {}

    static Alignment alignment(Path fasta, boolean nucleotide) throws IOException {
        MessageDigest sha = digest();
        Set<String> names = new HashSet<>();
        int expected = 0, length = 0, lineNumber = 0;
        String name = null;
        String alphabet = nucleotide ? DNA : AMINO;
        try (var in = new DigestInputStream(Files.newInputStream(fasta), sha);
             var reader = new BufferedReader(new InputStreamReader(in, StandardCharsets.UTF_8.newDecoder()))) {
            for (String line; (line = reader.readLine()) != null; ) {
                lineNumber++;
                if (line.startsWith(">")) {
                    if (name != null) expected = alignedLength(name, length, expected);
                    name = taxon(line, lineNumber);
                    if (!names.add(name)) throw new IOException("Duplicate FastTree identifier after header truncation: " + name);
                    length = 0;
                } else {
                    if (name == null) throw new IOException("Expected an aligned FASTA starting with '>' on the first line");
                    for (int j = 0; j < line.length(); j++) {
                        char symbol = line.charAt(j);
                        if (symbol == ' ' || symbol == '\t') continue;
                        char upper = symbol >= 'a' && symbol <= 'z' ? (char) (symbol - ('a' - 'A')) : symbol;
                        if (alphabet.indexOf(upper) < 0)
                            throw new IOException("Unsupported " + (nucleotide ? "nucleotide" : "protein") + " alignment symbol at line "
                                + lineNumber + ", column " + (j + 1) + ": " + symbol);
                        if (length == Integer.MAX_VALUE) throw new IOException("FastTree sequence exceeds its integer site capacity");
                        length++;
                    }
                }
            }
        }
        if (name == null) throw new IOException("Expected a nonempty aligned FASTA");
        expected = alignedLength(name, length, expected);
        return new Alignment(names.size(), expected, HexFormat.of().formatHex(sha.digest()), names);
    }

    private static int alignedLength(String name, int length, int expected) throws IOException {
        if (length == 0) throw new IOException("Empty aligned sequence: " + name);
        if (expected != 0 && length != expected)
            throw new IOException("Unequal aligned lengths: " + name + " has " + length + " sites, expected " + expected);
        return length;
    }

    private static String taxon(String line, int lineNumber) throws IOException {
        if (line.getBytes(StandardCharsets.UTF_8).length > MAX_HEADER_BYTES || line.indexOf('\0') >= 0)
            throw new IOException("FastTree FASTA header contains NUL or exceeds 4999 bytes at line " + lineNumber);
        int end = 1;
        // FastTree's default nameStop is "(),: \t\r\n"; leading delimiters produce an empty name.
        while (end < line.length() && "(),: \t".indexOf(line.charAt(end)) < 0) end++;
        if (end == 1) throw new IOException("Empty FastTree identifier at line " + lineNumber);
        String name = line.substring(1, end);
        for (int i = 0; i < name.length(); i++) {
            char c = name.charAt(i);
            if ("[];'".indexOf(c) >= 0 || Character.isWhitespace(c) || Character.isISOControl(c))
                throw new IOException("FastTree cannot emit an unambiguous unquoted Newick identifier at line "
                    + lineNumber + ". Supply a unique Newick-safe FASTA identifier: " + name);
        }
        return name;
    }

    static Tree tree(Path newick, Alignment input) throws IOException {
        MessageDigest sha = digest();
        StringBuilder text = new StringBuilder();
        int limit = NewickTree.Limits.defaults().characters();
        try (var in = new DigestInputStream(Files.newInputStream(newick), sha);
             var reader = new InputStreamReader(in, StandardCharsets.UTF_8.newDecoder())) {
            char[] chunk = new char[8192];
            for (int n; (n = reader.read(chunk)) != -1; ) {
                if (n > limit - text.length()) throw new IOException("FastTree output exceeds the Newick character capacity");
                text.append(chunk, 0, n);
            }
        }
        NewickTree tree;
        try {
            tree = NewickTree.parse(text.toString());
        } catch (IllegalArgumentException invalid) {
            throw new IOException("Invalid complete FastTree Newick output: " + invalid.getMessage(), invalid);
        }
        if (!tree.taxa().equals(input.taxa())) {
            throw new IOException("FastTree output tip identities differ from the input FASTA (expected "
                + input.rows() + ", observed " + tree.taxa().size() + ")");
        }
        int lengths = 0, supports = 0;
        for (var node : tree.nodes()) {
            if (node.parent() < 0) {
                if (node.isLeaf() || node.branchLength() != null || node.label() != null)
                    throw new IOException("Expected FastTree's unlabelled internal root without a branch length");
                if (node.children().size() == 1 && input.rows() != 1) throw new IOException("Unexpected unary FastTree root");
                continue;
            }
            if (node.branchLength() == null) throw new IOException("Missing FastTree branch length at node " + node.id());
            lengths++; // NewickTree verifies finite signed decimal lengths.
            if (node.isLeaf()) continue;
            if (node.children().size() < 2) throw new IOException("Unexpected unary internal FastTree branch");
            if (node.label() != null) {
                if (!DECIMAL.matcher(node.label()).matches()) throw new IOException("Invalid FastTree local support: " + node.label());
                double support = Double.parseDouble(node.label());
                if (!Double.isFinite(support) || support < 0 || support > 1)
                    throw new IOException("FastTree local support is outside [0,1]: " + node.label());
                supports++;
            }
        }
        return new Tree(tree.taxa().size(), tree.nodes().size(), lengths, supports, HexFormat.of().formatHex(sha.digest()));
    }

    private static MessageDigest digest() {
        try {
            return MessageDigest.getInstance("SHA-256");
        } catch (NoSuchAlgorithmException unavailable) {
            throw new IllegalStateException("SHA-256 unavailable", unavailable);
        }
    }
}
