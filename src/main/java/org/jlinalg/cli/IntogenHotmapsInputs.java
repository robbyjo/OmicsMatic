/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.List;
import java.util.Map;
import org.jlinalg.genetics.ChainLiftover;
import org.jlinalg.genetics.GenomicIntervals.Interval;

/** IntOGen v2023 hotmaps.py for parsed hg38 VEP records. Retains nonmissense substitutions. */
final class IntogenHotmapsInputs {
    private IntogenHotmapsInputs() {}

    private static final String HEADER = "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position"
            + "\tReference_Allele\tTumor_Seq_Allele2\tTumor_Sample_Barcode"
            + "\tVariant_Classification\tTranscript_ID\tHGVSp_Short";

    static Map<String,Object> run(Path vep, Path chain, Path maf, List<String> warnings) throws IOException {
        var summary = ChainLiftover.inspect(chain);
        if (summary.fromLengths().getOrDefault("chr1", 0L) == 249250621L
                || summary.toLengths().getOrDefault("chr1", 0L) == 248956422L)
            throw new IOException("Unexpected chr1 length for hg38 to hg19. Supply the hg38ToHg19 chain.");
        var lift = new ChainLiftover(chain, summary.fromLengths(), summary.toLengths());
        int kept = 0, unsupported = 0, unmapped = 0, reverse = 0, cross = 0, missense = 0, missing = 0;
        var columns = List.of("#Uploaded_variation", "Location", "STRAND", "Consequence", "SYMBOL", "Feature");
        try (var table = IntogenTables.open(vep, columns);
             var out = Files.newBufferedWriter(maf, StandardOpenOption.CREATE_NEW)) {
            out.write(HEADER + "\n");
            for (var record : table) {
                long row = record.getRecordNumber() + 1;
                if (!record.isConsistent()) throw invalid(row, "Check VEP column count");
                String[] fields = record.get("#Uploaded_variation").split("__", -1);
                if (fields.length != 5) throw invalid(row, "Expected five fields in #Uploaded_variation");
                String[] location = record.get("Location").split(":", -1);
                if (location.length != 2 || location[1].isBlank() || location[0].startsWith("chr"))
                    throw invalid(row, "Supply Location as chromosome:coordinate without a chr prefix");
                String ref = fields[2], alt = fields[3];
                if (!base(ref) || !base(alt)) {
                    unsupported++;
                    continue;
                }

                String chromosome = token(location[0], "chromosome", row);
                String source = "chr" + chromosome;
                int pos;
                try {
                    pos = Integer.parseInt(fields[4]);
                    if (pos < 1) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw invalid(row, "Expected a positive one-based position in #Uploaded_variation");
                }
                Long length = summary.fromLengths().get(source);
                if (length == null) { unmapped++; continue; }
                if (pos > length) throw invalid(row, "Position exceeds the chain source contig length");
                String orientation = record.get("STRAND").equals("-1") ? "-" : "+";
                var query = new Interval(source, pos - 1L, pos, Long.toString(row), orientation);
                var target = lift.map(query, 1.0).target();
                if (target == null) { unmapped++; continue; }
                if (!target.strand().equals(orientation)) reverse++;
                if (!target.chromosome().equals(source)) cross++;
                // As in the original formatter, use the projected position with the source chromosome and alleles.
                String start = Long.toString(target.start() + 1);
                String effect = token(record.get("Consequence").split(",", 2)[0], "consequence", row)
                        .replace("missense_variant", "Missense_Mutation");
                String protein = ".";
                if (effect.equals("Missense_Mutation")) {
                    missense++;
                    if (record.isMapped("Amino_acids") && record.isMapped("Protein_position")) {
                        String[] aa = record.get("Amino_acids").split("/", -1);
                        if (aa.length >= 2)
                            protein = token("p." + aa[0] + record.get("Protein_position") + aa[1], "HGVSp", row);
                    }
                    if (protein.equals(".")) missing++;
                }
                out.write(String.join("\t", token(record.get("SYMBOL"), "symbol", row), chromosome,
                        start, start, ref, alt, token(fields[1], "sample", row), effect,
                        token(record.get("Feature"), "transcript", row), protein) + "\n");
                kept++;
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        } catch (IllegalArgumentException ex) {
            throw new IOException("Cannot read parsed VEP records. Check the header and field delimiters.", ex);
        }
        if (kept == 0)
            throw new IOException("No HotMAPS mutations remain. Check single-base A/C/G/T substitutions and the hg38 to hg19 chain.");
        if (unsupported > 0)
            warnings.add("Skipped " + unsupported + " allele pairs outside single uppercase A/C/G/T bases.");
        if (unmapped > 0)
            warnings.add("Skipped " + unmapped + " missing or nonunique mappings. Check the hg38 to hg19 chain and contigs.");
        if (reverse > 0 || cross > 0)
            warnings.add("Review " + reverse + " reverse and " + cross + " cross-chromosome mapping(s) before analysis. "
                    + "IntOGen retains the original chromosome and alleles.");
        if (missing > 0)
            warnings.add("Missing HGVSp_Short for " + missing + " missense records. Check Amino_acids and Protein_position.");
        if (missense == 0)
            warnings.add("No missense records for structure mapping. Check the first consequence of each VEP record.");
        return Map.of("input_rows", kept + unsupported + unmapped, "mutations", kept, "missense", missense,
                "skipped", unsupported + unmapped, "unsupported", unsupported, "unmapped", unmapped,
                "reverse", reverse, "cross_chromosome", cross, "missing_hgvsp", missing, "warnings", warnings);
    }

    private static boolean base(String allele) {
        return allele.length() == 1 && "ACGT".indexOf(allele.charAt(0)) >= 0;
    }

    private static String token(String value, String name, long row) throws IOException {
        if (value.isEmpty() || value.indexOf('"') >= 0
                || value.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
            throw invalid(row, "Provide a single " + name + " without whitespace or quoting");
        return value;
    }

    private static IOException invalid(long row, String reason) {
        return new IOException("HotMAPS input row " + row + ". " + reason);
    }
}
