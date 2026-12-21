/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;

import static org.jlinalg.cli.Checkm2Runtime.require;
import static org.jlinalg.cli.VariantScoreAnalysis.output;

/** Recalculate Bakta 1.8.1 RNA summary lines from its final feature table. */
final class BaktaCounts {
    private BaktaCounts() {}
    private static final String SOFTWARE = "Software: v1.8.1";
    private static final String DATABASE = "Database: v5.0, full";
    private static final List<String> HEADER = List.of("# Annotated with Bakta", "# " + SOFTWARE,
            "# " + DATABASE, "# DOI: 10.1099/mgen.0.000685", "# URL: github.com/oschwengers/bakta",
            "#Sequence Id\tType\tStart\tStop\tStrand\tLocus Tag\tGene\tProduct\tDbXrefs");
    private static final List<String> TYPES = List.of("tRNA", "tmRNA", "rRNA", "ncRNA", "ncRNA-region");
    private static final List<String> LABELS = List.of("tRNAs", "tmRNAs", "rRNAs", "ncRNAs", "ncRNA regions");

    private static Map<String,Long> summary(Path source) throws IOException {
        var expected = new HashMap<String,Long>();
        boolean software = false, database = false;
        try (var in = IntogenTables.reader(source)) {
            String line;
            while ((line = in.readLine()) != null) {
                if (line.startsWith("Software:")) {
                    require(!software && line.equals(SOFTWARE), "Expected exactly one " + SOFTWARE);
                    software = true;
                } else if (line.startsWith("Database:")) {
                    require(!database && line.equals(DATABASE), "Expected exactly one " + DATABASE);
                    database = true;
                } else {
                    int colon = line.indexOf(':');
                    if (colon < 0) continue;
                    int i = LABELS.indexOf(line.substring(0, colon));
                    if (i < 0) continue;
                    String text = line.substring(colon+1).strip();
                    require(text.matches("[0-9]+"), "Invalid count for " + LABELS.get(i));
                    require(expected.put(TYPES.get(i), Long.parseLong(text)) == null,
                            "Duplicate summary line for " + LABELS.get(i));
                }
            }
        }
        require(software && database && expected.size() == TYPES.size(),
                "Supply a Bakta 1.8.1 full database 5.0 summary with all five RNA counts");
        return expected;
    }

    static void run(Path input, Path report, Path stage, List<String> warnings) throws IOException {
        Map<String,Long> expected = report == null ? Map.of() : summary(report);
        long[] counts = new long[TYPES.size()];
        long total = 0;
        try (var in = IntogenTables.reader(input)) {
            for (String line : HEADER) require(line.equals(in.readLine()),
                    "Expected Bakta 1.8.1 full database 5.0 feature header line " + (HEADER.indexOf(line)+1));
            String line;
            while ((line = in.readLine()) != null) {
                total++;
                String[] fields = line.split("\t", -1);
                require(fields.length == 9 && !fields[0].isBlank() && !fields[1].isBlank()
                        && fields[1].equals(fields[1].strip()) && !fields[0].equals("#Sequence Id"),
                        "Check Bakta TSV columns at line " + (HEADER.size()+total));
                int index = TYPES.indexOf(fields[1]);
                if (index >= 0) counts[index]++;
            }
        }
        if (report == null) warnings.add("WARNING. Counts are unverified. Supply the companion Bakta text report "
                + "with --summary and confirm both files belong to the same run.");
        if (total == 0) warnings.add("WARNING. No feature rows. Confirm the input is complete before using zeros.");
        warnings.add("WARNING. This tally uses final Type labels. Verify the original run and enabled categories. "
                + "A tRNA row count does not measure amino acid coverage.");
        try (var table = output(stage, "counts.tsv", "type", "observed", "reported", "match")) {
            for (int i = 0; i < counts.length; i++) {
                String type = TYPES.get(i);
                Long value = expected.get(type);
                require(value == null || value == counts[i], "Mismatched " + type + " count. Observed "
                        + counts[i] + ", reported " + value + ". Supply the matching complete report pair");
                table.printRecord(type, counts[i], value == null ? "NA" : value, value == null ? "NA" : "true");
            }
        }
    }
}
