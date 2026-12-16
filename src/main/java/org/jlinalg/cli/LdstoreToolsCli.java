/* Copyright (C) 2026 JLinAlg contributors. SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.Map;
import java.util.Set;
import org.jlinalg.genetics.BcorMatrix;

final class LdstoreToolsCli {
    private static final String HELP = """
            ldstore-tools --bcor REGION.bcor [--rsids ORDER.txt] --out NEW_DIR [--timeout SECONDS]
            Export signed BCOR v1.1 correlations to matrix.ld and the matching axes to variants.tsv.
            ORDER.txt contains one exact variant ID per line in the requested output order.
            """;
    private LdstoreToolsCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length > 0 && args[0].equals("from-bgen"))
            return LdstoreBgen.run(args,out,err);
        if (args.length == 1 && args[0].equals("--help")) { out.print(HELP+LdstoreBgen.HELP); return 0; }
        try {
            var options = FollowupSupport.options(args, Set.of("bcor", "rsids", "out", "timeout"));
            int result = NativeToolSupport.run(options, "ldstore-bcor-to-text", (dir, manifest) -> export(options, dir, manifest), out, err);
            if (result == 0 && Files.isRegularFile(Path.of(options.get("out"), "WARNINGS.md")))
                err.println("LD WARNING: missing correlations. Read " + Path.of(options.get("out"), "WARNINGS.md"));
            return result;
        } catch (IllegalArgumentException failure) {
            err.println(failure.getMessage());
            err.print(HELP);
            return 2;
        }
    }

    private static void export(Map<String,String> options, Path dir, Map<String,Object> manifest) throws IOException {
        Path source = Path.of(FollowupSupport.required(options, "bcor"));
        Path selection = options.containsKey("rsids") ? Path.of(FollowupSupport.required(options, "rsids")) : null;
        String digest = FollowupSupport.hash(source);
        String selectionDigest = selection == null ? null : FollowupSupport.hash(selection);
        long missingPairs = 0;
        try (var matrix = new BcorMatrix(source);
             var variants = Files.newBufferedWriter(dir.resolve("variants.tsv"));
             var ld = Files.newBufferedWriter(dir.resolve("matrix.ld"))) {
            int[] order = order(matrix, selection);
            variants.write("rsid\tchromosome\tposition\tallele1\tallele2\tz_index\n");
            for (int i = 0; i < order.length; i++) {
                var v = matrix.variant(order[i]);
                variants.write(String.join("\t", v.id(), v.chromosome(), Long.toString(v.position()), v.allele1(), v.allele2(), Long.toString(v.zIndex())));
                variants.write('\n');
                for (int j = 0; j < order.length; j++) {
                    if ((j & 4095) == 0) NativeToolSupport.check();
                    double r = matrix.correlation(order[i], order[j]);
                    if (Double.isNaN(r) && i < j) missingPairs++;
                    if (j != 0) ld.write(' ');
                    ld.write(Double.toString(r));
                }
                ld.write('\n');
            }
            manifest.put("samples", matrix.samples());
            manifest.put("source_variants", matrix.size());
            manifest.put("selected_variants", order.length);
            manifest.put("bytes_per_correlation", matrix.bytesPerCorrelation());
        }
        if (!digest.equals(FollowupSupport.hash(source)) || (selection != null && !selectionDigest.equals(FollowupSupport.hash(selection))))
            throw new IOException("BCOR or selection file changed during extraction");
        manifest.put("bcor_sha256", digest);
        if (selection != null) manifest.put("rsids_sha256", selectionDigest);
        manifest.put("missing_off_diagonal_pairs", missingPairs);
        if (missingPairs > 0)
            Files.writeString(dir.resolve("WARNINGS.md"), "# Missing LD correlations\n\n" + missingPairs +
                    " distinct variant pairs have missing correlations. They appear as NaN in matrix.ld. Inspect variants.tsv and the source genotypes before fine-mapping.\n");
    }

    private static int[] order(BcorMatrix matrix, Path selection) throws IOException {
        if (selection == null) return java.util.stream.IntStream.range(0, matrix.size()).toArray();
        var positions = new HashMap<String,Integer>();
        for (int i = 0; i < matrix.size(); i++) positions.merge(matrix.variant(i).id(), i, (a,b) -> -1);
        var seen = new HashSet<String>();
        var order = new ArrayList<Integer>();
        try (var lines = Files.newBufferedReader(selection)) {
            for (String id; (id = lines.readLine()) != null;) {
                Integer index = positions.get(id);
                if (index == null) throw new IOException("Requested ID absent from BCOR: " + id);
                if (index < 0) throw new IOException("Requested ID occurs multiple times in BCOR: " + id);
                if (!seen.add(id)) throw new IOException("Repeated ID in selection: " + id);
                order.add(index);
            }
        }
        if (order.isEmpty()) throw new IOException("Supply at least one ID in the selection file");
        return order.stream().mapToInt(Integer::intValue).toArray();
    }
}
