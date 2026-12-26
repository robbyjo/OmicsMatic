/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;
import java.util.Set;

/** IntOGen v2023 CBaSE input for the trinucleotide profile. */
final class IntogenCbaseInputs {
    private IntogenCbaseInputs() {}

    private static final String HEADER = "Gene\tmut_eff\tmut_nuc\tcontext";
    private static final String BASES = "ACGT";
    private static final Set<String> EFFECTS =
            Set.of("missense", "nonsense", "coding-synon", "intron", "utr-3", "utr-5", "IGR");

    // Count all imported substitutions, before any gene or consequence exclusions in the fit.
    static int model(int n) {
        if (n < 0) throw new IllegalArgumentException("Negative CBaSE mutation count");
        return n < 12000 ? 2 : n <= 65000 ? 4 : 6;
    }

    // The workflow receives parsed VEP records and matches the entire consequence field.
    private static String effect(String consequence) {
        return switch (consequence) {
            case "missense_variant", "coding_sequence_variant", "conservative_missense_variant",
                    "rare_amino_acid_variant" -> "missense";
            case "stop_gained", "stop_lost" -> "nonsense";
            case "synonymous_variant", "stop_retained_variant" -> "coding-synon";
            case "transcript_amplification", "intron_variant", "INTRAGENIC", "intragenic_variant" -> "intron";
            case "3_prime_UTR_variant" -> "utr-3";
            case "5_prime_UTR_variant", "5_prime_UTR_premature_start_codon_gain_variant" -> "utr-5";
            case "TF_binding_site_variant", "regulatory_region_variant", "regulatory_region",
                    "intergenic_variant", "intergenic_region" -> "IGR";
            default -> null;
        };
    }

    private static boolean base(String s) {
        return s.length() == 1 && BASES.indexOf(s.charAt(0)) >= 0;
    }

    private static IOException invalid(long row, String detail) {
        return new IOException("CBaSE input row " + row + ". " + detail);
    }

    private static void checkGene(String gene, long row) throws IOException {
        if (gene.isEmpty() || gene.equals("-") || gene.equals(".") || gene.indexOf('"') >= 0
                || gene.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
            throw invalid(row, "Supply one gene symbol without whitespace or quoting");
    }

    private static int position(String token, long row) throws IOException {
        try {
            int pos = Integer.parseInt(token);
            if (pos > 1 && pos < Integer.MAX_VALUE) return pos;
        } catch (NumberFormatException ignored) {
            // Report the field and record below.
        }
        throw invalid(row, "Supply a one-based position with flanking bases in #Uploaded_variation");
    }

    private static int nonempty(int rows) throws IOException {
        if (rows == 0)
            throw new IOException("No CBaSE substitutions remain. Check the parsed VEP consequences, alleles and reference.");
        return rows;
    }

    static int prepare(Path vep, Path fasta, Path destination, List<String> warnings) throws IOException {
        int retained = 0, unsupported = 0, otherAlleles = 0, ambiguous = 0;
        var columns = List.of("#Uploaded_variation", "Location", "SYMBOL", "Consequence");
        try (var table = IntogenTables.open(vep, columns);
             var genome = new SmRegionsReference(fasta);
             var out = Files.newBufferedWriter(destination, StandardCharsets.UTF_8, StandardOpenOption.CREATE_NEW)) {
            out.write(HEADER + "\n");
            for (var record : table) {
                long row = record.getRecordNumber() + 1;
                if (!record.isConsistent()) throw invalid(row, "Check VEP column count");
                String eff = effect(record.get("Consequence"));
                if (eff == null) { unsupported++; continue; }
                String[] fields = record.get("#Uploaded_variation").split("__", -1);
                if (fields.length != 5)
                    throw invalid(row, "Expected five double-underscore separated fields in #Uploaded_variation");
                String ref = fields[2], alt = fields[3];
                if (!base(ref) || !base(alt)) { otherAlleles++; continue; }
                if (ref.equals(alt)) throw invalid(row, "REF and ALT must differ");
                String[] location = record.get("Location").split(":", -1);
                if (location.length != 2 || location[0].isBlank() || location[1].isBlank())
                    throw invalid(row, "Expected a chromosome and coordinate separated by ':' in Location");
                // Use Location for the contig and the uploaded variant's final field for position.
                int pos = position(fields[4], row);
                String triplet = genome.bases(location[0], pos - 1, pos + 1);
                if (triplet.indexOf('N') >= 0) { ambiguous++; continue; }
                if (triplet.charAt(1) != ref.charAt(0))
                    throw invalid(row, "REF mismatch at " + location[0] + ":" + pos + ". Verify hg38 coordinates.");
                String gene = record.get("SYMBOL");
                checkGene(gene, row);
                // Ordinary A,C,G,T order. The upstream reader permutes this to its own legacy index.
                int context = 16 * BASES.indexOf(triplet.charAt(0))
                        + 4 * BASES.indexOf(triplet.charAt(1)) + BASES.indexOf(triplet.charAt(2));
                out.write(gene + "\t" + eff + "\t" + alt + "\t" + context + "\n");
                retained++;
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        } catch (IllegalArgumentException ex) {
            throw new IOException("Cannot read parsed VEP records. Check the header and field delimiters.", ex);
        }
        if (unsupported > 0) warnings.add("Skipped " + unsupported + " VEP rows with unsupported consequences. Check the parsed consequence terms.");
        if (otherAlleles > 0) warnings.add("Skipped " + otherAlleles + " VEP rows without single uppercase ACGT alleles.");
        if (ambiguous > 0) warnings.add("Skipped " + ambiguous + " VEP rows with N in the reference triplet.");
        return nonempty(retained);
    }

    // The original CBaSE reader splits plain text directly. CSV unquoting or blank-line
    // removal here could make the validated mutation count differ from the model input.
    static int validate(Path input) throws IOException {
        int n = 0;
        try (var in = Files.newBufferedReader(input, StandardCharsets.UTF_8)) {
            if (!HEADER.equals(in.readLine()))
                throw new IOException("Supply plain CBaSE TSV with the exact header " + HEADER);
            for (String line; (line = in.readLine()) != null;) {
                long row = n + 2L;
                String[] fields = line.split("\t", -1);
                if (fields.length != 4) throw invalid(row, "Expected exactly four tab-separated fields");
                checkGene(fields[0], row);
                if (!EFFECTS.contains(fields[1])) throw invalid(row, "Unsupported mut_eff");
                if (!base(fields[2])) throw invalid(row, "Expected one uppercase ACGT base in mut_nuc");
                String token = fields[3];
                if (token.isEmpty() || token.length() > 2 || !token.chars().allMatch(c -> c >= '0' && c <= '9')
                        || Integer.parseInt(token) > 63)
                    throw invalid(row, "Use decimal context codes from 0 to 63 in ACGT order");
                if (BASES.charAt(Integer.parseInt(token) / 4 % 4) == fields[2].charAt(0))
                    throw invalid(row, "mut_nuc must differ from the reference triplet's central base");
                n++;
            }
        }
        return nonempty(n);
    }
}
