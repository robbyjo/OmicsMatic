/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GoEliteCliTest {
    @TempDir Path dir;
    private static final String HEADER = "GO-Elite ORA Results\nHuman\n\n"
            + "Ontology-ID\tOntology Name\tOntology Type\tNumber Changed\tNumber Measured\tNumber in Ontology"
            + "\tPercent Changed\tPercent Present\tZ Score\tFisherExactP\tAdjustedP\n";
    private static String term(int id, int changed, double z, double p) {
        return "GO:000000" + id + "\tTerm " + id + "\tbiological_process\t" + changed
                + "\t80\t100\t10\t80\t" + z + "\t" + p + "\t0.92\n";
    }
    private static String term(int id, int z) { return term(id, 5, z, 0.001); }

    private Path check(int expected, String terms, String paths, String... extra) throws IOException {
        var in = Files.writeString(dir.resolve("terms.tsv"), HEADER + terms);
        var index = dir.resolve("paths.tsv");
        if (paths != null) Files.writeString(index, "Path\tontology_id\n" + paths);
        Path out = dir.resolve("out");
        var args = new ArrayList<>(List.of("prune", "--terms", in.toString(), "--paths", index.toString(),
                "--out", out.toString()));
        args.addAll(List.of(extra));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(expected, GoEliteCli.run(args.toArray(String[]::new), stream, stream), bytes::toString);
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("elite.tsv")));
            assertFalse(Files.exists(out.resolve("decisions.tsv")));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
        }
        return out;
    }

    private List<String> winners(Path out) throws IOException {
        return Files.readAllLines(out.resolve("elite.tsv")).stream().skip(1)
                .map(line -> line.split("\t")[0]).toList();
    }

    @Test void rawProbabilityStrictBoundariesAndMatchedPaths() throws Exception {
        Path out = check(0, term(1,3,1.96,0.01) + term(2,3,2,0.05) + term(3,3,2,0.04) + term(4,2,5,0.01)
                        + term(5,6,3,0.03),
                "0\t0000001\n1\t0000002\n2\t0000003\n3\t0000004\n", "--max-members", "100");
        assertEquals(List.of("GO:0000003"), winners(out));
        String audit = Files.readString(out.resolve("decisions.tsv"));
        for (String reason : List.of("p_cutoff", "z_cutoff", "below_min_changed", "no_path"))
            assertTrue(audit.contains(reason));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Terms with no path = 1"));
    }

    @Test void ancestorWinsEqualityAndEliminatesOtherOccurrence() throws Exception {
        Path out = check(0, term(1,4) + term(2,4) + term(3,3),
                "9.1\tGO:0000002\n1.1.7\tGO:0000002\n1\tGO:0000001\n9\tGO:0000003\n");
        assertEquals(List.of("GO:0000001"), winners(out));
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("GO:0000002\t2\t4.0\texcluded_related"));
    }

    @Test void tailTieSelectsDeeperTerm() throws Exception {
        Path out = check(0, term(1,2) + term(2,5) + term(3,5),
                "1.2\t0000002\n1.2.3\t0000003\n1\t0000001\n");
        assertEquals(List.of("GO:0000003"), winners(out));
    }

    @Test void weakerSiblingStillSurvivesAndSortsByZ() throws Exception {
        Path out = check(0, term(1,6,7,0.01) + term(2,8,3,0.01) + term(3,4,4,0.01),
                "1\t0000001\n1.1\t0000002\n1.2\t0000003\n", "--method", "gene");
        assertEquals(List.of("GO:0000003", "GO:0000002"), winners(out));
    }

    @Test void weightedScoreUsesNumberChanged() throws Exception {
        Path out = check(0, term(1,4,5,0.01) + term(2,16,3,0.01),
                "1\t0000001\n1.1\t0000002\n", "--method", "combination");
        assertEquals(List.of("GO:0000002"), winners(out));
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("\t12.0\telite"));
    }

    @Test void allFilteredIsDistinctFromMissingData() throws Exception {
        Path out = check(0, term(1,0,0,1), "1\t0000001\n", "--method", "combination");
        assertTrue(winners(out).isEmpty());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No terms retained"));
        assertTrue(Files.readString(out.resolve("decisions.tsv")).contains("\tNA\tbelow_min_changed"));
    }

    @Test void multipleWinsUseFirstPassingLeafOrderAcrossTrees() throws Exception {
        Path out = check(0, term(1,10) + term(2,5) + term(3,6) + term(4,3) + term(5,3),
                "2\t0000005\n2.1\t0000001\n2.1.1\t0000003\n1\t0000004\n1.1\t0000001\n"
                        + "1.1.1\t0000002\n30\t0000002\n31\t0000003\n");
        assertEquals(List.of("GO:0000001", "GO:0000002"), winners(out));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Preserve input order"));
    }

    @Test void missingIndexSkips() throws Exception { check(3, term(1,3), null); }
    @Test void duplicateTermFails() throws Exception { check(2, term(1,5) + term(1,4), "1\t0000001\n"); }
    @Test void conflictingPathFails() throws Exception {
        check(2, term(1,5) + term(2,4), "1\t0000001\n1\t0000002\n");
    }
    @Test void missingAllPathsFails() throws Exception { check(2, term(1,5), "1\t0000002\n"); }
    @Test void invalidPathFails() throws Exception { check(2, term(1,5), "1..2\t0000001\n"); }
    @Test void badRawProbabilityFails() throws Exception { check(2, term(1,5,3,Double.NaN), "1\t0000001\n"); }
}
