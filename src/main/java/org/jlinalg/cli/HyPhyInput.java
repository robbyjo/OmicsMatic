/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.Set;
import java.util.regex.Pattern;
import org.jlinalg.phylogeny.NewickTree;

/** One standard-code alignment and one unannotated tree for the P017 all-branches analysis. */
final class HyPhyInput {
    private HyPhyInput() {}

    record Prepared(int sequences, int codons, long ambiguousCodons, long gapCodons) {}

    private static final Pattern SAFE_ID = Pattern.compile("[A-Za-z_][A-Za-z0-9_]*");
    private static final Pattern SUPPORT = Pattern.compile(
            "[+]?(?:[0-9]+(?:\\.[0-9]*)?|\\.[0-9]+)(?:[eE][+-]?[0-9]+)?");

    static Prepared prepare(Path alignment, Path tree, Path freshStaging, List<String> warnings)
            throws IOException {
        // Whole FASTA identifiers, original row order, uppercase DNA and '.' gaps written as '-'.
        var sequences = EteAlignment.read(alignment, true, true);
        if (sequences.size() < 2) throw new IOException("Supply at least two aligned coding sequences");
        int width = sequences.values().iterator().next().length();
        if (width % 3 != 0)
            throw new IOException("Alignment width must be a multiple of three. Check the reading frame");
        long gaps = 0, ambiguous = 0;
        for (var row : sequences.entrySet()) {
            String dna = row.getValue();
            for (int i = 0; i < width; i += 3) {
                char a = dna.charAt(i), b = dna.charAt(i + 1), c = dna.charAt(i + 2);
                if (a == '-' && b == '-' && c == '-') {
                    gaps++;
                    continue;
                }
                if (a == '-' || b == '-' || c == '-')
                    throw new IOException("Partial gap in " + row.getKey() + " at codon " + (i / 3 + 1)
                            + ". Supply complete aligned triplets");
                // TAR and TRA each resolve exclusively to standard-code stops.
                if (a == 'T' && ((b == 'A' && "AGR".indexOf(c) >= 0)
                        || ((b == 'G' || b == 'R') && c == 'A')))
                    throw new IOException("Standard-code stop in " + row.getKey() + " at codon "
                            + (i / 3 + 1) + ". Check the genetic code and frame, including terminal stops");
                if ("ACGT".indexOf(a) < 0 || "ACGT".indexOf(b) < 0 || "ACGT".indexOf(c) < 0)
                    ambiguous++;
            }
        }

        NewickTree parsed = parseTree(tree, sequences.keySet());
        var names = identifiers(sequences.keySet());
        String newick;
        try {
            // Only leaf spans change. Preserve branch length precision, topology and support labels.
            newick = parsed.relabelLeaves(names);
        } catch (IllegalArgumentException e) {
            throw new IOException("Cannot represent the complete HyPhy tree: " + e.getMessage(), e);
        }
        var mapped = new LinkedHashMap<String,String>();
        int renamed = 0;
        for (var row : sequences.entrySet()) {
            String name = names.get(row.getKey());
            if (!name.equals(row.getKey())) renamed++;
            mapped.put(name, row.getValue());
        }
        Path fasta = freshStaging.resolve("input.fa");
        Path nwk = freshStaging.resolve("tree.nwk");
        Path crosswalk = freshStaging.resolve("id-map.tsv");
        for (Path file : List.of(fasta, nwk, crosswalk))
            if (Files.exists(file, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(file.toString());

        EteAlignment.write(fasta, mapped);
        Files.writeString(nwk, newick, StandardOpenOption.CREATE_NEW);
        try (var table = Files.newBufferedWriter(crosswalk, StandardOpenOption.CREATE_NEW)) {
            table.write("original_id\thyphy_id\n");
            for (var entry : names.entrySet()) table.write(entry.getKey() + "\t" + entry.getValue() + "\n");
        }
        if (renamed > 0)
            warnings.add("WARNING. Assigned " + renamed + " reversible HyPhy aliases for unsafe or "
                    + "case-colliding IDs. Use id-map.tsv to recover the original taxa.");
        if (ambiguous > 0)
            warnings.add("WARNING. Retained " + ambiguous + " ambiguous codons. Review ambiguous bases "
                    + "and HyPhy diagnostics before interpreting the fit.");
        return new Prepared(sequences.size(), width / 3, ambiguous, gaps);
    }

    private static NewickTree parseTree(Path path, Set<String> ids) throws IOException {
        if (Files.size(path) > NewickTree.Limits.defaults().characters())
            throw new IOException("Tree exceeds Newick input capacity. Supply one complete family tree");
        String text = Files.readString(path);
        if (text.indexOf('{') >= 0 || text.indexOf('}') >= 0 || text.indexOf('[') >= 0
                || text.indexOf(']') >= 0)
            throw new IOException("Supply an unannotated Newick tree without branch sets or comments");
        NewickTree tree;
        try {
            tree = NewickTree.parse(text);
        } catch (IllegalArgumentException e) {
            throw new IOException("Invalid HyPhy Newick tree: " + e.getMessage(), e);
        }
        if (!tree.taxa().equals(ids))
            throw new IOException("Tree tips must match the complete FASTA IDs exactly, including case");
        for (var node : tree.nodes()) {
            if (node.branchLength() != null && node.branchLength() < 0)
                throw new IOException("Negative branch length at Newick node " + node.id());
            if (node.isLeaf()) continue;
            if (node.children().size() < 2) throw new IOException("Unexpected unary Newick node " + node.id());
            String label = node.label();
            if (label != null && (!SUPPORT.matcher(label).matches() || !Double.isFinite(Double.parseDouble(label))))
                throw new IOException("Use unlabelled internal nodes or finite numeric support labels");
        }
        return tree;
    }

    /** Reserve every original safe name before allocating aliases, including later records. */
    private static Map<String,String> identifiers(Set<String> ids) {
        var reserved = new HashSet<String>();
        for (String id : ids) reserved.add(id.toUpperCase(Locale.ROOT));
        var used = new HashSet<String>();
        var names = new LinkedHashMap<String,String>();
        int serial = 0;
        for (String id : ids) {
            String mapped = id;
            if (!SAFE_ID.matcher(id).matches() || !used.add(id.toUpperCase(Locale.ROOT))) {
                do { mapped = "HYPHY_TIP_" + (++serial); } while (reserved.contains(mapped));
            }
            names.put(id, mapped);
        }
        return names;
    }
}
