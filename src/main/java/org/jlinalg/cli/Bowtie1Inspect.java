/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;

final class Bowtie1Inspect {
    private Bowtie1Inspect() {}

    static final String HELP = """
        bowtie1 inspect --index BASENAME [--format names|summary|fasta] [--across N] [--large-index] --out NEW
        Inspect an existing Bowtie 1 nucleotide index without installing Bowtie.
        names.txt and summary.tsv read the forward .1.ebwt/.1.ebwtl. reference.fa also
        needs the matching .3 and .4 members. FASTA is the default, wrapped at 60 bases.
        Empty or wholly ambiguous FASTA records omitted by bowtie-build cannot be restored.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || (args.length == 1 && Set.of("--help","-h","help").contains(args[0]))) {
            out.print(HELP);
            return 0;
        }
        try {
            List<String> rest = new ArrayList<>();
            boolean large = false;
            for (String arg : args) {
                if (arg.equals("--large-index")) {
                    if (large) throw new IllegalArgumentException("Duplicate --large-index");
                    large = true;
                } else rest.add(arg);
            }
            var opts = FollowupSupport.options(rest.toArray(String[]::new), Set.of("index","format","across","out"));
            boolean forceLarge = large;
            return VariantScoreAnalysis.execute("bowtie1", "inspect", opts, out, err,
                    (dir, meta, warnings) -> inspect(opts, forceLarge, dir, meta, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See bowtie1 inspect --help.");
            return 2;
        }
    }

    private static void inspect(Map<String,String> opts, boolean forceLarge, Path out,
                                Map<String,Object> meta, List<String> warnings) throws Exception {
        String format = opts.getOrDefault("format", "fasta");
        String file = switch (format) {
            case "names" -> "names.txt";
            case "summary" -> "summary.tsv";
            case "fasta" -> "reference.fa";
            default -> throw new IOException("Choose --format names, summary or fasta.");
        };
        if (opts.containsKey("across") && !format.equals("fasta")) throw new IOException("--across applies only to --format fasta.");
        int across = FollowupSupport.integer(opts, "across", 60, -1, Integer.MAX_VALUE);
        String prefix = FollowupSupport.required(opts, "index");
        Path small = Path.of(prefix + ".1.ebwt");
        Path large = Path.of(prefix + ".1.ebwtl");
        boolean useLarge = forceLarge || (!Files.isRegularFile(small) && Files.isRegularFile(large));
        String suffix = useLarge ? ".ebwtl" : ".ebwt";
        Path primary = useLarge ? large : small;
        Path records = Path.of(prefix + ".3" + suffix);
        Path packed = Path.of(prefix + ".4" + suffix);
        List<Path> inputs = format.equals("fasta") ? List.of(primary, records, packed) : List.of(primary);
        Map<String, String> hashes = new LinkedHashMap<>();
        for (Path input : inputs) {
            if (!Files.isRegularFile(input)) {
                throw new VariantScoreAnalysis.Unavailable("Missing " + input + ". Supply the Bowtie 1 index basename and restore its matching members");
            }
            hashes.put(input.getFileName().toString(), FollowupSupport.hash(input));
        }
        var index = Bowtie1Index.open(primary, useLarge ? 8 : 4);
        try (var stream = new BufferedOutputStream(Files.newOutputStream(out.resolve(file)), 65536)) {
            switch (format) {
                case "names" -> index.writeNames(stream);
                case "summary" -> index.writeSummary(stream);
                case "fasta" -> {
                    long singletons = index.writeFasta(records, packed, across, stream);
                    if (singletons > 0) warnings.add(singletons + " reference(s) contain only single-base unambiguous runs. "
                            + "Java recovered these from the packed reference; assertion-enabled bowtie-inspect 1.3.1 can abort on such indexes.");
                }
            }
        }
        for (Path input : inputs) {
            if (!hashes.get(input.getFileName().toString()).equals(FollowupSupport.hash(input))) {
                throw new IOException("Index changed during inspection: " + input);
            }
        }
        meta.put("source_version", "Bowtie 1.3.1");
        meta.put("reference_count", index.names.size());
        meta.put("indexed_unambiguous_bases", index.bases);
        meta.put("index_offsets_bits", index.width * 8);
        meta.put("index_byte_order", index.littleEndian ? "little" : "big");
        meta.put("input_sha256", hashes);
        meta.put("output_format", format);
    }
}
