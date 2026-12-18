/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedInputStream;
import java.io.IOException;
import java.io.InputStreamReader;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Locale;
import java.util.Map;
import java.util.regex.Pattern;
import java.util.zip.GZIPInputStream;
import org.jlinalg.sequence.MafftSequences;

/** P017 mixed-input ETE3 projection, with explicit pairing and reading-frame checks. */
final class EteAlignment {
    private EteAlignment() {}

    // Keep the full identifier through ETE, FastTree's unquoted Newick output and FASTA readback.
    private static final Pattern ID = Pattern.compile("[A-Za-z0-9_.@|-]{1,4998}");
    private static final String PROTEIN = "ACDEFGHIKLMNPQRSTVWYBXZ";
    private static final String DNA = "ACGTRYSWKMBDHVNX";
    // Standard code with the first, second and third base each in TCAG order.
    private static final String BASES = "TCAG";
    private static final String CODE = "FFLLSSSSYY**CC*W" + "LLLLPPPPHHQQRRRR"
                                     + "IIIMTTTTNNKKSSRR" + "VVVVAAAADDEEGGGG";

    static LinkedHashMap<String,String> read(Path fasta, boolean dna, boolean aligned) throws IOException {
        MafftSequences.Data data;
        try (var in = new BufferedInputStream(Files.newInputStream(fasta))) {
            in.mark(2);
            boolean gzip = in.read() == 0x1f && in.read() == 0x8b;
            in.reset();
            var reader = new InputStreamReader(gzip ? new GZIPInputStream(in) : in,
                    StandardCharsets.UTF_8.newDecoder());
            // Parse complete literal rows, then check the ETE alphabet and both gap symbols.
            data = MafftSequences.readFasta(reader,
                    dna ? MafftSequences.Alphabet.NUCLEOTIDE : MafftSequences.Alphabet.PROTEIN,
                    MafftSequences.Symbols.ANY_PRINTABLE, MafftSequences.Headers.WHOLE_HEADER,
                    aligned ? MafftSequences.Layout.ALIGNMENT : MafftSequences.Layout.SEQUENCES,
                    aligned ? MafftSequences.Gaps.ALLOW : MafftSequences.Gaps.FORBID,
                    MafftSequences.Limits.defaults(), () -> {});
        }
        if (data.statistics().sequenceWhitespace() != 0)
            throw new IOException("Remove embedded spaces and tabs from FASTA sequences");
        var records = new LinkedHashMap<String,String>();
        for (var r : data.rows())
            records.put(r.taxon(), sequence(r.taxon(), r.sequence(), dna, aligned));
        return records;
    }

    private static void identifier(String id) throws IOException {
        if (id == null || !ID.matcher(id).matches())
            throw new IOException("Use unique FASTA IDs up to 4998 characters with letters, digits, _ . @ | - "
                    + "and no descriptions or whitespace");
    }

    private static String sequence(String id, String raw, boolean dna, boolean aligned) throws IOException {
        identifier(id);
        if (raw == null || raw.isEmpty()) throw new IOException("Empty sequence for " + id);
        String alphabet = dna ? DNA : PROTEIN;
        boolean residue = false;
        for (int i = 0; i < raw.length(); i++) {
            char c = raw.charAt(i);
            if (c == '-' || c == '.') {
                if (!aligned) throw new IOException("Supply an ungapped sequence for " + id);
                continue;
            }
            if (c >= 'a' && c <= 'z') c -= 'a' - 'A';
            if (alphabet.indexOf(c) < 0)
                throw new IOException("Unsupported " + (dna ? "DNA" : "protein") + " symbol in "
                        + id + " at position " + (i + 1) + ". Check the original FASTA");
            residue = true;
        }
        if (!residue) throw new IOException("All-gap sequence for " + id);
        return raw.toUpperCase(Locale.ROOT).replace('.', '-');
    }

    /** Plain FASTA with stable LF line endings. Never replace an existing target. */
    static void write(Path output, Map<String,String> data) throws IOException {
        if (data.isEmpty()) throw new IOException("No FASTA sequences to write");
        Path target = output.toAbsolutePath();
        Path pending = Files.createTempFile(target.getParent(), ".ete-", ".fa");
        try {
            try (var writer = Files.newBufferedWriter(pending, StandardCharsets.UTF_8)) {
                for (var row : data.entrySet()) {
                    String id = row.getKey();
                    String seq = sequence(id, row.getValue(), false, true); // DNA is a subset of this alphabet.
                    writer.write(">" + id + "\n");
                    writer.write(seq);
                    writer.write('\n');
                }
            }
            Files.move(pending, target);
        } finally {
            Files.deleteIfExists(pending);
        }
    }

    static Map<String,Long> project(Map<String,String> alignedAA, Map<String,String> ungappedDNA,
                                    Path target, List<String> warnings) throws IOException {
        if (alignedAA.isEmpty()) throw new IOException("Supply a nonempty protein alignment");
        if (!alignedAA.keySet().equals(ungappedDNA.keySet()))
            throw new IOException("Protein and coding FASTA identifiers differ. Supply the same exact IDs");
        var projected = new LinkedHashMap<String,String>();
        int columns = 0;
        long ambiguous = 0;
        for (var row : alignedAA.entrySet()) {
            String id = row.getKey();
            String aa = sequence(id, row.getValue(), false, true);
            String dna = sequence(id, ungappedDNA.get(id), true, false);
            if (columns == 0) columns = aa.length();
            if (aa.length() != columns)
                throw new IOException("Unequal protein alignment widths at " + id);
            int residues = 0;
            for (int i = 0; i < columns; i++) if (aa.charAt(i) != '-') residues++;
            if (dna.length() != 3L * residues)
                throw new IOException("Expected exactly " + (3L * residues) + " coding bases for " + id
                        + ", found " + dna.length() + ". Check the reading frame and terminal stop");
            var result = new StringBuilder(Math.multiplyExact(3, columns));
            int offset = 0;
            for (int i = 0; i < columns; i++) {
                char residue = aa.charAt(i);
                if (residue == '-') {
                    result.append("---");
                    continue;
                }
                int a = BASES.indexOf(dna.charAt(offset));
                int b = BASES.indexOf(dna.charAt(offset + 1));
                int c = BASES.indexOf(dna.charAt(offset + 2));
                if (a < 0 || b < 0 || c < 0) {
                    ambiguous++;
                } else if (CODE.charAt(16 * a + 4 * b + c) != residue) {
                    throw new IOException("Standard-code translation mismatch for " + id + " at codon "
                            + (offset / 3 + 1) + ", alignment column " + (i + 1)
                            + ". Check strand, frame and genetic code");
                }
                result.append(dna, offset, offset + 3);
                offset += 3;
            }
            projected.put(id, result.toString());
        }
        if (ambiguous > 0)
            warnings.add("WARNING. Retained " + ambiguous + " ambiguous codons without checking translation. "
                    + "Review uncertain coding bases before downstream analysis.");
        write(target, projected);
        var totals = new LinkedHashMap<String,Long>();
        totals.put("sequences", (long) projected.size());
        totals.put("aa_columns", (long) columns);
        totals.put("codon_columns", 3L * columns);
        totals.put("ambiguous_codons", ambiguous);
        totals.put("output_rows", (long) projected.size());
        return totals;
    }
}
