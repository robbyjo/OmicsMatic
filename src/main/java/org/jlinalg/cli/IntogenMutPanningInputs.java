/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.UncheckedIOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.LinkedHashSet;
import java.util.List;
import java.util.Map;
import java.util.regex.Pattern;
import org.jlinalg.genetics.ChainLiftover;
import org.jlinalg.genetics.GenomicIntervals.Interval;

/** IntOGen v2023 mutpanning_muts.py and mutpanning_samples.py for parsed hg38 VEP records. */
final class IntogenMutPanningInputs {
    private IntogenMutPanningInputs() {}

    private static final String HEADER = "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tStrand"
            + "\tVariant_Classification\tVariant_Type\tReference_Allele\tTumor_Seq_Allele1"
            + "\tTumor_Seq_Allele2\tTumor_Sample_Barcode";
    private static final Pattern ALLELE = Pattern.compile("[ACGTN]+|-");

    static Map<String,Object> run(Path vep, Path chain, Path products, List<String> warnings) throws IOException {
        String cohort = vep.getFileName().toString().split("\\.", 2)[0];
        if (!cohort.matches("[A-Za-z0-9-]+"))
            throw new IOException("Use a cohort name with letters, digits or '-' before the first dot. Remove underscores reserved for the model.");
        var summary = ChainLiftover.inspect(chain);
        // The source is t and destination is q. Never invert or guess from the filename.
        if (summary.fromLengths().getOrDefault("chr1", 0L) == 249250621L
                || summary.toLengths().getOrDefault("chr1", 0L) == 248956422L)
            throw new IOException("Unexpected chr1 length for hg38 to hg19. Supply the hg38ToHg19 chain.");
        var lift = new ChainLiftover(chain, summary.fromLengths(), summary.toLengths());
        var samples = new LinkedHashSet<String>();
        int kept = 0, unsupported = 0, unmapped = 0, reverse = 0, cross = 0;
        var columns = List.of("#Uploaded_variation", "Location", "STRAND", "Consequence", "SYMBOL");
        try (var table = IntogenTables.open(vep, columns);
             var out = Files.newBufferedWriter(products.resolve("mutations.maf"), StandardOpenOption.CREATE_NEW)) {
            out.write(HEADER + "\n");
            for (var record : table) {
                long row = record.getRecordNumber() + 1;
                if (!record.isConsistent()) throw invalid(row, "Check VEP column count");
                String[] fields = record.get("#Uploaded_variation").split("__", -1);
                if (fields.length != 5) throw invalid(row, "Expected five fields in #Uploaded_variation");
                String sample = token(fields[1], "sample", row);
                // The independent upstream sample reader sees even rows skipped by the mutation reader.
                samples.add(sample);
                String ref = fields[2], alt = fields[3];
                if (!ALLELE.matcher(ref).matches() || !ALLELE.matcher(alt).matches() || ref.equals(alt))
                    throw invalid(row, "Supply distinct REF and ALT sequences or '-' for the empty allele");
                int pos;
                try {
                    pos = Integer.parseInt(fields[4]);
                    if (pos < 1) throw new NumberFormatException();
                } catch (NumberFormatException ex) {
                    throw invalid(row, "Expected a positive one-based position in #Uploaded_variation");
                }
                String[] location = record.get("Location").split(":", -1);
                if (location.length != 2 || location[1].isBlank() || location[0].startsWith("chr"))
                    throw invalid(row, "Supply Location as chromosome:coordinate without a chr prefix");
                String chromosome = token(location[0], "chromosome", row);
                String strand = record.get("STRAND");
                if (!strand.equals("1") && !strand.equals("-1")) throw invalid(row, "Expected STRAND 1 or -1");
                String symbol = token(record.get("SYMBOL"), "SYMBOL", row);
                String consequence = token(record.get("Consequence"), "Consequence", row);

                String type;
                int offset;
                if (ref.equals("-")) { type = "INS"; offset = 1; }
                else if (alt.equals("-")) { type = "DEL"; offset = ref.length() - 1; }
                else if (ref.length() == alt.length() && ref.length() <= 3) {
                    offset = ref.length() - 1;
                    type = switch (offset) { case 0 -> "SNP"; case 1 -> "DNP"; default -> "TNP"; };
                } else { unsupported++; continue; }

                String source = "chr" + chromosome;
                Long length = summary.fromLengths().get(source);
                if (length == null) { unmapped++; continue; }
                if (pos > length) throw invalid(row, "Position exceeds the chain source contig length");
                String orientation = strand.equals("-1") ? "-" : "+";
                // Lift the first base only. IntOGen ignores the projected chromosome and strand.
                var query = new Interval(source, pos - 1L, pos, Long.toString(row), orientation);
                var target = lift.map(query, 1.0).target();
                if (target == null) { unmapped++; continue; }
                if (!target.strand().equals(orientation)) reverse++;
                if (!target.chromosome().equals(source)) cross++;
                long start = target.start() + 1;
                out.write(String.join("\t", symbol, chromosome, Long.toString(start), Long.toString(start + offset),
                        strand, consequence, type, ref, ref, alt, sample) + "\n");
                kept++;
            }
        } catch (UncheckedIOException ex) {
            throw ex.getCause();
        } catch (IllegalArgumentException ex) {
            throw new IOException("Cannot read parsed VEP records. Check the header and field delimiters.", ex);
        }
        if (unsupported > 0)
            warnings.add("Skipped " + unsupported + " unsupported allele pair(s). Check for complex variants or substitutions >3 bases.");
        if (unmapped > 0)
            warnings.add("Skipped " + unmapped + " missing or nonunique mappings. Check the hg38 to hg19 chain and contigs.");
        if (kept == 0)
            throw new IOException("No MutPanning mutations remain. Check variant types and the hg38 to hg19 chain.");
        if (reverse > 0 || cross > 0)
            warnings.add("Review " + reverse + " reverse and " + cross + " cross-chromosome mapping(s) before analysis. "
                    + "IntOGen lifts only the start and retains the original chromosome, strand and alleles.");
        try (var out = Files.newBufferedWriter(products.resolve("samples.tsv"), StandardOpenOption.CREATE_NEW)) {
            out.write("ID\tSample\tCohort\n");
            // Use first appearance instead of Python set iteration to make the zero-based IDs reproducible.
            int id = 0;
            for (String sample : samples) out.write(id++ + "\t" + sample + "\t" + cohort + "\n");
        }
        return Map.of("cohort", cohort, "samples", samples.size(), "mutations", kept,
                "input_rows", kept + unsupported + unmapped, "skipped", unsupported + unmapped,
                "unsupported", unsupported, "unmapped", unmapped, "reverse", reverse,
                "cross_chromosome", cross, "warnings", warnings);
    }

    private static String token(String value, String name, long row) throws IOException {
        if (value.isEmpty() || value.indexOf('"') >= 0
                || value.chars().anyMatch(c -> Character.isWhitespace(c) || Character.isISOControl(c)))
            throw invalid(row, "Provide a single " + name + " without whitespace or quoting");
        return value;
    }

    private static IOException invalid(long row, String reason) {
        return new IOException("MutPanning input row " + row + ". " + reason);
    }
}
