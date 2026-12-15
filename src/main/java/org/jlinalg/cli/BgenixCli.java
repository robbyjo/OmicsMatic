/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.nio.file.attribute.BasicFileAttributes;
import java.sql.*;
import java.util.*;

final class BgenixCli {
    private BgenixCli() {}
    static final String HELP = """
            bgenix index --input FILE.bgen --out NEW
            bgenix list|extract --input FILE.bgen --index FILE.bgi --out NEW
              [--include-rsids FILE] [--include-ranges FILE] [--exclude-rsids FILE] [--exclude-ranges FILE]
              One exact rsID or inclusive CHR:FROM-TO per line. Combine inclusions by union, then exclude.
              index writes data.bgen.bgi. list and extract write variants.tsv with input offsets.
              extract also writes data.bgen with the original samples and selected probability blocks.
              BGEN layouts 1 and 2. No sample selection, genotype decoding or imputation. See docs/bgenix.md.
            """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args[0].equals("help") || Arrays.asList(args).contains("--help")) {
            out.print(HELP);
            return 0;
        }
        String op = args[0];
        try {
            var allowed = switch (op) {
                case "index" -> Set.of("input", "out");
                case "list", "extract" -> Set.of("input", "out", "index", "include-rsids",
                        "include-ranges", "exclude-rsids", "exclude-ranges");
                default -> throw new IllegalArgumentException("Unknown operation " + op);
            };
            var opts = FollowupSupport.options(Arrays.copyOfRange(args, 1, args.length), allowed);
            // Use an explicit BGEN option in the manifest. A whole-file digest here would turn
            // every random-access lookup into a scan of the entire cohort.
            var logged = new LinkedHashMap<>(opts);
            logged.put("bgen", FollowupSupport.required(opts, "input"));
            logged.remove("input");
            return VariantScoreAnalysis.execute("bgenix", op, logged, out, err,
                    (dir,manifest,warnings) -> execute(op, opts, dir, manifest, warnings));
        } catch (IllegalArgumentException e) {
            err.println("FAIL2. " + e.getMessage() + ". See bgenix --help.");
            return 2;
        }
    }

    private static AnalysisFileSupport.Pin file(Map<String,String> opts, String key) throws IOException {
        var p = Path.of(FollowupSupport.required(opts, key)).toAbsolutePath().normalize();
        if (!Files.isRegularFile(p)) throw new VariantScoreAnalysis.Unavailable("Restore --" + key + " " + p);
        return new AnalysisFileSupport.Pin(p, Files.readAttributes(p, BasicFileAttributes.class), null);
    }

    private static void execute(String op, Map<String,String> opts, Path dir,
            Map<String,Object> manifest, List<String> warnings) throws Exception {
        var source = file(opts, "input");
        try {
            Class.forName("org.sqlite.JDBC");
        } catch (ClassNotFoundException e) {
            throw new VariantScoreAnalysis.Unavailable("Install the full OmicsMatic package with SQLite JDBC");
        }
        try (var bgen = new BgenixIndex(source.path())) {
            manifest.put("layout", bgen.layout);
            manifest.put("compression", bgen.compression);
            manifest.put("samples", bgen.samples);
            manifest.put("source_variants", bgen.variants);
            manifest.put("source_bytes", bgen.length);
            manifest.put("source_modified", source.initial().lastModifiedTime().toString());
            long n = bgen.variants;
            if (op.equals("index")) {
                try (var db = DriverManager.getConnection("jdbc:sqlite:" + dir.resolve("data.bgen.bgi"))) {
                    bgen.build(db, source.path().getFileName().toString(),
                            source.initial().lastModifiedTime().toMillis() / 1000);
                }
            } else {
                var index = file(opts, "index");
                try (var db = DriverManager.getConnection("jdbc:sqlite:"
                        + index.path().toUri().toASCIIString() + "?mode=ro")) {
                    bgen.validate(db, warnings);
                    n = BgenixQuery.run(db, bgen, opts, dir, manifest, op.equals("extract"));
                }
                index.check();
            }
            if (n == 0) warnings.add("Zero variants. Check exact chromosome labels, build and rsIDs before use.");
            manifest.put("selected_variants", n);
        }
        source.check();
    }
}
