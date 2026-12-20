/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.Set;
import java.util.regex.Pattern;

/**
 * P247, Zenodo 15879519, locityper-benchmarking/HLA/t1k.csv.gz.
 * Summarizes the supplied per-copy comparisons using locityper-bench ed5c5b4,
 * hla/accuracy.py and plots/hla.r (extend_accuracy and pooled region counts).
 * The plotting script reads separate sample and gene lists. For this archive,
 * excluding pairs with an absent input reconstructs a 40 by 57 intersection.
 * An absent copy within an evaluated pair stays in the denominator. Repeated
 * rows count, even for identical copies. No allele pairing is re-estimated.
 */
final class T1kEvaluation {
    static final String HEADER = "gene\tsample\tbase\tpred\tqual\taccuracy\tbase_length\tavail";
    private static final String OUTPUT = "region\trows\tfull_match\tcorrect_protein\tdeletion_found"
            + "\textra_copy\tmissing_copy\tincorrect_protein\tunavailable_protein"
            + "\tprotein_or_deletion\tadjusted_denominator\n";
    private static final String ABSENT = "<INPUT_MISSING>";
    private static final Pattern GENE = Pattern.compile("HLA-[A-Z0-9]+|MIC[AB]|TAP[12]|KIR[A-Z0-9]+");
    private static final Pattern SAMPLE = Pattern.compile("[A-Za-z0-9][A-Za-z0-9._-]*");
    private static final Pattern ALLELE = Pattern.compile("[0-9]+(?::[0-9]+){0,3}[NLQ]?(?::new)?\\*?");
    private static final Pattern SLASH = Pattern.compile("(?:[0-9]+:){1,3}[0-9]+[NLQ]?\\*?(?:/[0-9]+[NLQ]?\\*?)+");
    private static final Set<String> C4 = Set.of("C4A", "C4B", "C4X");
    private static final Pattern QUALITY = Pattern.compile("-1|[0-9]|[1-5][0-9]|60");
    private static final Set<String> AVAILABILITY = Set.of("T", "F", "NA");

    private T1kEvaluation() {}

    /** A complete grid covers each retained sample/gene pair at least once, regardless of copy count. */
    record Stats(int rows, int retained, int samples, int genes, int mhcRows, int kirRows,
                 int mhcMatches, int kirMatches, boolean completeGrid) {}

    private record Pair(String gene, String sample) {}

    static Stats summarize(Path input, Path summary) throws IOException {
        int rows = 0;
        var mhc = new Region();
        var kir = new Region();
        var genes = new HashSet<String>();
        var samples = new HashSet<String>();
        var pairs = new HashSet<Pair>();
        try (var reader = FollowupSupport.textReader(input)) {
            if (!HEADER.equals(reader.readLine()))
                throw new IOException("Expected the eight-column T1K benchmark evaluation header from HLA/t1k.csv.gz.");
            for (String line; (line = reader.readLine()) != null;) {
                if (rows == Integer.MAX_VALUE) throw new IOException("Too many T1K evaluation rows.");
                ++rows;
                String[] f = line.split("\t", -1);
                int matched = validate(f, rows + 1L);
                if (ABSENT.equals(f[2]) || ABSENT.equals(f[3])) continue;
                genes.add(f[0]);
                samples.add(f[1]);
                pairs.add(new Pair(f[0], f[1]));
                Region region = f[0].startsWith("KIR") ? kir : mhc;
                region.add(f[2].startsWith("<"), f[3].startsWith("<"), matched,
                        f[5].equals(f[6]), f[7].equals("F"));
            }
        }
        // Never publish a partial aggregate after encountering a malformed (or corrupt gzip) row.
        var table = new StringBuilder(OUTPUT);
        mhc.append(table, "MHC");
        kir.append(table, "KIR");
        var writer = Files.newBufferedWriter(summary, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW);
        try (writer) {
            writer.append(table);
        } catch (IOException e) {
            try { Files.deleteIfExists(summary); }
            catch (IOException cleanup) { e.addSuppressed(cleanup); }
            throw e;
        }
        boolean complete = !pairs.isEmpty() && pairs.size() == (long) samples.size() * genes.size();
        return new Stats(rows, mhc.rows + kir.rows, samples.size(), genes.size(), mhc.rows, kir.rows,
                mhc.full, kir.full, complete);
    }

    // Unscored C4 entries can occur in an assembly annotation. Keep these only
    // when no prediction exists, so they cannot enter either pooled denominator.
    static boolean identifiers(String gene, String sample, boolean allowUnpairedC4) {
        return (GENE.matcher(gene).matches() || allowUnpairedC4 && C4.contains(gene))
                && SAMPLE.matcher(sample).matches();
    }

    static boolean quality(String value) {
        return QUALITY.matcher(value).matches();
    }

    static boolean allele(String values, boolean baseline) {
        if (values.equals(ABSENT) || values.equals("<MISSING>")
                || baseline && (values.equals("<HAPLOID>") || values.equals("<UNKNOWN>")))
            return true;
        if (values.contains("/")) return SLASH.matcher(values).matches();
        for (String allele : values.split("\\|", -1))
            if (!ALLELE.matcher(allele).matches()) return false;
        return true;
    }

    private static int fieldCount(String value, int min, long line) throws IOException {
        if (value.length() != 1 || value.charAt(0) < '0' + min || value.charAt(0) > '4')
            throw new IOException("Invalid T1K matched-field count or baseline length at line " + line + ".");
        return value.charAt(0) - '0';
    }

    private static int validate(String[] f, long line) throws IOException {
        if (f.length != 8 || !identifiers(f[0], f[1], ABSENT.equals(f[3]))
                || !allele(f[2], true) || !allele(f[3], false) || !quality(f[4])
                || !AVAILABILITY.contains(f[7]))
            throw new IOException("Invalid T1K evaluation fields at line " + line
                    + ". Check the unmodified tab-delimited evaluation table.");
        boolean absent = ABSENT.equals(f[2]) || ABSENT.equals(f[3]);
        boolean missingBase = f[2].startsWith("<");
        boolean missingPred = f[3].startsWith("<");
        // accuracy.py uses lower-case nan when a copy lacks a counterpart, even within a retained pair.
        boolean unpaired = f[6].equals("nan");
        int matched = fieldCount(f[5], 0, line);
        int length = unpaired ? 0 : fieldCount(f[6], 1, line);
        if (absent && (!unpaired || ABSENT.equals(f[2]) && ABSENT.equals(f[3])))
            throw new IOException("Inconsistent T1K missing input at line " + line + ".");
        if (matched > length || unpaired && !missingBase && !missingPred || missingBase != missingPred && matched > 0)
            throw new IOException("Inconsistent T1K accuracy or baseline length at line " + line + ".");
        return matched;
    }

    private static final class Region {
        int rows, full, protein, deletion, extra, missing, incorrect, unavailable;

        void add(boolean missingBase, boolean missingPred, int matched, boolean matchesLength, boolean unavailableGroup) {
            rows++;
            if (missingBase && missingPred || matched >= 4 || matched > 0 && matchesLength) full++;
            if (missingBase && missingPred) deletion++;
            else if (missingBase) extra++;
            else if (missingPred) missing++;
            else if (matched >= 2) protein++;
            else if (unavailableGroup) unavailable++;
            else incorrect++;
        }

        void append(StringBuilder out, String name) {
            if (rows == 0) return;
            out.append(name).append('\t').append(rows).append('\t').append(full)
                    .append('\t').append(protein).append('\t').append(deletion)
                    .append('\t').append(extra).append('\t').append(missing)
                    .append('\t').append(incorrect).append('\t').append(unavailable)
                    .append('\t').append(protein + deletion).append('\t').append(rows - missing - unavailable)
                    .append('\n');
        }
    }
}
