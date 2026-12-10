/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;

/** Compile exact variant-to-bin assignments into the original FAME annotation matrix. */
final class FameAnnotationsCli {
    private FameAnnotationsCli() {}

    static final String HELP = """
        fame annotations --bim FILE [--assignments FILE] --out NEW
        The assignment table starts with "variant bin". Give each BIM variant exactly one nonnegative
        integer bin. Bins must run from zero through the last occupied bin. Input rows may be reordered.
        Omit the table for one genome-wide bin. Output annotations.txt has one binary membership row
        per BIM variant, in source order, and bins.tsv reports the number of variants per bin.
        """;

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length == 0 || args.length == 1 && Set.of("--help", "-h", "help").contains(args[0])) {
            out.print(HELP);
            return args.length == 0 ? 2 : 0;
        }
        try {
            var options = FollowupSupport.options(args, Set.of("bim", "assignments", "out"));
            return VariantScoreAnalysis.execute("FAME", "annotations", options, out, err,
                    (work, manifest, warnings) -> write(options, work, manifest));
        } catch (IllegalArgumentException ex) {
            err.println("FAIL2. " + ex.getMessage() + ". See fame annotations --help.");
            return 2;
        }
    }

    private static void write(Map<String,String> options, Path work, Map<String,Object> manifest) throws IOException {
        Path bim = Path.of(FollowupSupport.required(options, "bim"));
        Path assignments = options.containsKey("assignments") ? Path.of(options.get("assignments")) : null;
        String bimHash = FollowupSupport.hash(bim);
        String assignmentHash = assignments == null ? null : FollowupSupport.hash(assignments);
        var byVariant = assignments == null ? null : readAssignments(assignments);
        var seen = new HashSet<String>();
        var binOrder = new ArrayList<Integer>();
        var counts = new TreeMap<Integer,Integer>();
        try (var in = FollowupSupport.textReader(bim)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] fields = line.strip().split("\\s+");
                if (fields.length != 6) throw new IOException("Expected six PLINK BIM columns at variant row " + (binOrder.size()+1));
                String id = fields[1];
                if (!seen.add(id)) throw new IOException("Duplicate BIM variant ID " + id + ". Supply unique IDs before creating annotations");
                Integer bin = Integer.valueOf(0);
                if (byVariant != null) {
                    bin = byVariant.remove(id);
                    if (bin == null) throw new IOException("Missing assignment for BIM variant " + id + ". Include every background variant");
                }
                binOrder.add(bin);
                counts.merge(bin, 1, Integer::sum);
            }
        }
        if (counts.isEmpty()) throw new IOException("BIM contains no variants");
        if (byVariant != null && !byVariant.isEmpty())
            throw new IOException("Assignment names a variant absent from BIM: " + byVariant.keySet().iterator().next());
        if (counts.firstKey() != 0 || counts.lastKey() != counts.size()-1)
            throw new IOException("Use every bin index from zero through the last bin. Remap empty or skipped bins");
        Path matrix = work.resolve("annotations.txt");
        try (var out = Files.newBufferedWriter(matrix)) {
            for (int bin : binOrder) {
                for (int column = 0; column < counts.size(); column++) {
                    if (column != 0) out.write(' ');
                    out.write(column == bin ? '1' : '0');
                }
                out.write('\n');
            }
        }
        try (var table = VariantScoreAnalysis.output(work, "bins.tsv", "bin", "variants")) {
            for (var row : counts.entrySet()) table.printRecord(row.getKey(), row.getValue());
        }
        if (!bimHash.equals(FollowupSupport.hash(bim)) || assignments != null && !assignmentHash.equals(FollowupSupport.hash(assignments)))
            throw new IOException("Inputs changed during annotation compilation. Rerun with a stable BIM and assignments file");
        manifest.put("bim_sha256", bimHash);
        if (assignments != null) manifest.put("assignments_sha256", assignmentHash);
        manifest.put("annotation_sha256", FollowupSupport.hash(matrix));
        manifest.put("variants", binOrder.size());
        manifest.put("bins", counts.size());
    }

    private static Map<String,Integer> readAssignments(Path source) throws IOException {
        Map<String,Integer> bins = new HashMap<>();
        try (var in = FollowupSupport.textReader(source)) {
            String header = in.readLine();
            if (header == null || !List.of(header.strip().split("\\s+")).equals(List.of("variant","bin")))
                throw new IOException("Assignment table must start with the column names variant and bin");
            String line;
            while ((line = in.readLine()) != null) {
                if (line.isBlank()) continue;
                String[] cells = line.strip().split("\\s+");
                if (cells.length != 2) throw new IOException("Expected exactly one variant and one bin on each assignment row");
                int bin;
                try {
                    bin = Integer.parseInt(cells[1]);
                } catch (NumberFormatException ex) {
                    throw new IOException("Invalid integer bin for " + cells[0] + ": " + cells[1], ex);
                }
                if (bin < 0) throw new IOException("Negative bin for " + cells[0] + ". FAME bin indices start at zero");
                if (bins.putIfAbsent(cells[0], bin) != null)
                    throw new IOException("Duplicate bin assignment for " + cells[0] + ". Supply one assignment per variant");
            }
        }
        return bins;
    }
}
