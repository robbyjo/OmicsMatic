/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.AccessDeniedException;
import java.nio.file.FileAlreadyExistsException;
import java.nio.file.Files;
import java.nio.file.LinkOption;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.HashMap;
import java.util.Set;
import org.jlinalg.sequence.BsgenomeGetSeq;

/** Command-line interface for native named genomic range retrieval. */
final class BsgenomeCli {
    private BsgenomeCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (Arrays.equals(args, new String[]{"--help"}) || Arrays.equals(args, new String[]{"get-seq", "--help"})) {
            out.print("""
                bsgenome get-seq --fasta REF.fa [--index REF.fa.fai] --ranges REGIONS.tsv --out NEW.tsv
                Supply plain FASTA and its matching .fai. The default index is REF.fa.fai.
                Tab-separated region header: name  chrom  start  end  strand
                Use exact contig names and one-based closed linear ranges. An empty range has end=start-1.
                Strand must be + or -, or * throughout the table. Outputs retain order and names, including
                duplicates, and append an uppercase sequence column. Chromosome aliases are not inferred.
                """);
            return 0;
        }
        try {
            if (args.length == 0 || !args[0].equals("get-seq")) throw new IOException("Expected subcommand get-seq");
            var options = new HashMap<String, String>();
            var known = Set.of("--fasta", "--index", "--ranges", "--out");
            for (int i = 1; i < args.length; i += 2) {
                if (i + 1 == args.length || !known.contains(args[i]) || options.putIfAbsent(args[i], args[i + 1]) != null)
                    throw new IOException("Unknown, duplicate or incomplete option: " + args[i]);
            }
            if (!options.keySet().containsAll(Set.of("--fasta", "--ranges", "--out"))) throw new IOException("Supply --fasta, --ranges and --out");
            Path fasta = Path.of(options.get("--fasta")), fai = Path.of(options.getOrDefault("--index", fasta + ".fai"));
            Path ranges = Path.of(options.get("--ranges")), output = Path.of(options.get("--out")).toAbsolutePath();
            if (Files.exists(output, LinkOption.NOFOLLOW_LINKS)) throw new FileAlreadyExistsException(output.toString());
            if (!Files.isRegularFile(fai)) throw new IOException("FASTA index missing: " + fai + ". Generate the matching index using hts-tools --method fasta-index.");
            long count;
            Path temp = Files.createTempFile(output.getParent(), ".bsgenome-", ".tmp");
            try {
                try (var reader = Files.newBufferedReader(ranges, StandardCharsets.UTF_8);
                     var writer = Files.newBufferedWriter(temp, StandardCharsets.UTF_8)) {
                    count = BsgenomeGetSeq.extract(fasta, fai, reader, writer);
                }
                Files.move(temp, output);
            } finally {
                Files.deleteIfExists(temp);
            }
            out.println("Wrote reference sequence for " + count + " named ranges to " + output);
            return 0;
        } catch (AccessDeniedException failure) {
            err.println("SKIP3 BSgenome extraction skipped. Supply readable inputs and a writable output directory. " + failure);
            return 3;
        } catch (IOException | RuntimeException failure) {
            err.println("FAIL2 BSgenome extraction failed. Check the FASTA/index pair, range table and new output path. " + failure.getMessage());
            return 2;
        }
    }
}
