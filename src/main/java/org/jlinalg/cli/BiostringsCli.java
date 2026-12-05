/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import java.util.Set;
import org.jlinalg.sequence.BiostringsExonGc;
import org.jlinalg.sequence.BiostringsMotif;
import org.jlinalg.sequence.BiostringsPeptide;

final class BiostringsCli {
    private BiostringsCli() {}

    private static final String HELP = """
        biostrings exon-gc --fasta REF.fa [--index REF.fa.fai] --ranges REGIONS.tsv --out NEW.tsv
        biostrings reverse-complement-pwm --matrix SCORES.tsv[.gz] --out NEW.tsv
        biostrings peptide-exact --proteins PROTEINS.fa[.gz] --queries QUERIES.tsv[.gz] --out NEW.tsv

        exon-gc requires an uncompressed reference and its matching FASTA index. To create an index,
        use hts-tools --method fasta-index. Region header: chrom<TAB>start<TAB>end. Use exact contig
        names and one-based closed coordinates. The MosCoverY script uses its input starts directly.
        The length column is end-start; width is the number of bases examined. gc_fraction uses
        (G+C)/(A+T+G+C). Ambiguous bases are excluded. Empty denominators give NaN.

        reverse-complement-pwm reverses both dimensions of the numeric matrix and preserves its labels.
        Use a tab-delimited header with position labels and one row label followed by scores per row.

        peptide-exact locates supplied peptides in their assigned proteins by literal ungapped matching.
        Query header: query_id<TAB>protein_id<TAB>peptide. Protein IDs are the first FASTA header tokens.
        Output keeps all overlapping hits and unmatched queries. Supply uppercase residues.
        Choose a new output file in an existing writable directory.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 1 && args[0].equals("--help") ||
            args.length == 2 && args[1].equals("--help") && Set.of("exon-gc", "reverse-complement-pwm", "peptide-exact").contains(args[0])) {
            out.print(HELP);
            return 0;
        }
        try {
            if (args.length == 0) throw new IOException("Supply a subcommand. See biostrings --help.");
            Set<String> keys = switch (args[0]) {
                case "exon-gc" -> Set.of("--fasta", "--index", "--ranges", "--out");
                case "reverse-complement-pwm" -> Set.of("--matrix", "--out");
                case "peptide-exact" -> Set.of("--proteins", "--queries", "--out");
                default -> throw new IOException("Unknown Biostrings operation " + args[0]);
            };
            Map<String, String> options = new HashMap<>();
            for (int i = 1; i < args.length; i += 2) {
                if (!keys.contains(args[i]) || i + 1 >= args.length || args[i + 1].isBlank()
                    || options.putIfAbsent(args[i], args[i + 1]) != null)
                    throw new IOException("Unknown, duplicate or incomplete option " + args[i]);
            }
            for (String key : keys) {
                if (!key.equals("--index") && !options.containsKey(key)) throw new IOException("Missing " + key);
            }
            Path target = Path.of(options.get("--out")).toAbsolutePath().normalize();
            if (Files.exists(target, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(target.toString());
            Path temp = Files.createTempFile(target.getParent(), ".biostrings-", ".tmp");
            String summary;
            try {
                if (args[0].equals("exon-gc")) {
                    Path fasta = input(options.get("--fasta"));
                    Path index = input(options.getOrDefault("--index", fasta + ".fai"));
                    try (var reader = Files.newBufferedReader(input(options.get("--ranges")), StandardCharsets.UTF_8);
                         var writer = Files.newBufferedWriter(temp, StandardCharsets.UTF_8)) {
                        var gc = BiostringsExonGc.summarize(fasta, index, reader, writer);
                        summary = gc.rows() + " exon ranges";
                        if (gc.noCanonicalBases() > 0) {
                            err.println("WARNING: " + gc.noCanonicalBases() + " ranges had zero A/T/G/C bases. Their GC fractions are NaN."
                                + " Inspect the ranges and reference before downstream matching.");
                        }
                    }
                } else if (args[0].equals("peptide-exact")) {
                    long count = BiostringsPeptide.locate(input(options.get("--proteins")), input(options.get("--queries")), temp);
                    summary = count + " peptide queries";
                } else {
                    var matrix = BiostringsMotif.reverseComplement(input(options.get("--matrix")), temp);
                    summary = matrix.rows() + " matrix rows and " + matrix.columns() + " columns";
                }
                // Publish complete bytes with an atomic create-new directory entry.
                try {
                    Files.createLink(target, temp);
                } catch (UnsupportedOperationException unsupported) {
                    Files.move(temp, target);
                }
            } finally {
                Files.deleteIfExists(temp);
            }
            out.println("Wrote " + summary + " to " + target);
            return 0;
        } catch (NoSuchFileException | AccessDeniedException missing) {
            err.println("SKIP3 Biostrings analysis skipped. Supply readable inputs, the matching reference index if required,"
                + " and a writable output directory. " + missing.getMessage());
            return 3;
        } catch (FileAlreadyExistsException exists) {
            err.println("FAIL2 Output exists. Choose a new file: " + exists.getMessage());
            return 2;
        } catch (IOException | RuntimeException failure) {
            err.println("FAIL2 Biostrings analysis failed. Check the input format and run biostrings --help. " + failure.getMessage());
            return 2;
        }
    }

    private static Path input(String value) throws IOException {
        Path path = Path.of(value);
        if (Files.notExists(path)) throw new NoSuchFileException(value);
        if (!Files.isReadable(path)) throw new AccessDeniedException(value);
        if (!Files.isRegularFile(path)) throw new IOException("Expected a regular input file: " + value);
        return path;
    }
}
