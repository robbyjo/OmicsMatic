/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MutationCutoffCliTest {
    @TempDir Path dir;
    private static final String HEADER = "gene\tchrom\tpos\tref\talt\tcadd_phred\n";
    private static final String ONE = "G\tchr1\t1\tA\tC\t10\n";
    private static final String CUT = "gene\tmsc\nG\t10.0\n";

    private String save(String name, String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }

    private Path check(int expected, String... opts) throws IOException {
        Path out = dir.resolve("out");
        var args = new ArrayList<>(List.of("apply"));
        args.addAll(List.of(opts));
        args.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var log = new PrintStream(bytes)) {
            assertEquals(expected,MutationCutoffCli.run(args.toArray(String[]::new),log,log),bytes::toString);
        }
        assertTrue(Files.isRegularFile(out.resolve("analysis-status.json")),bytes::toString);
        if (expected!=0) {
            assertTrue(bytes.toString().contains(expected==3 ? "SKIP3" : "FAIL2"),bytes::toString);
            try (var paths = Files.list(out)) {
                assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private Path apply(int code, String rows, String thresholds) throws IOException {
        return check(code,"--variants",save("variants",HEADER+rows),"--thresholds",save("cutoffs",thresholds));
    }

    @Test void exactBoundaryUsesMSCIncludingExtrapolations() throws IOException {
        var path = apply(0,ONE+"G\tX\t2\tA\tAT\t9.99999999999999999\n",
                "Gene\tN_mutations\tMean\tMedian\t95CI_lower\t95CI_upper\tMin\tMax\tMSC\tEvidence\n"
                        +"G\t3\t11\t11\t5\t30\t4\t31\t10\tproxy\n");
        var rows = Files.readAllLines(path.resolve("variants.tsv"));
        assertEquals("G\t1\t1\tA\tC\t10\t10\tproxy\tmeets_cutoff",rows.get(1));
        assertTrue(rows.get(2).endsWith("\tbelow_cutoff"));
        assertEquals("G\t2\t2\t0\t1\tprioritized",Files.readAllLines(path.resolve("genes.tsv")).get(1));
    }

    @Test void missingValuesStayUnresolved() throws IOException {
        var path = apply(0,"G\t2\t3\tC\tA\tNA\nG\t2\t4\tC\tA\t9\nH\tX\t1\tC\tT\t3\nI\tY\t1\tC\tT\t.\n",CUT);
        var rows = Files.readAllLines(path.resolve("variants.tsv"));
        assertTrue(rows.get(1).endsWith("\tmissing_score"));
        assertTrue(rows.get(3).endsWith("\tmissing_threshold"));
        assertTrue(rows.get(4).endsWith("\tmissing_both"));
        assertEquals("G\t2\t1\t1\t0\tunresolved",Files.readAllLines(path.resolve("genes.tsv")).get(1));
        assertTrue(Files.readString(path.resolve("WARNINGS.md")).contains("lack scores"));
    }

    @Test void sameVariantMayMapToTwoGenes() throws IOException {
        var path = apply(0,ONE+ONE.replace("G","H"),CUT+"H\t12\n");
        assertEquals("H\t1\t1\t0\t0\tbelow_cutoff",Files.readAllLines(path.resolve("genes.tsv")).get(2));
    }

    @Test void duplicateWithinGeneFailsDespitePrefixChange() throws IOException {
        apply(2,ONE+ONE.replace("chr1","1"),CUT);
    }

    @Test void rejectRawOrNonfiniteScores() throws IOException {
        apply(2,ONE.replace("10","NaN"),CUT);
    }

    @Test void rejectDuplicateThreshold() throws IOException {
        apply(2,ONE,CUT+"G\t11\n");
    }

    @Test void rejectConflictingMetadata() throws IOException {
        apply(2,ONE,"gene\tmsc\tcadd_version\nG\t10\t1.7\n");
    }

    @Test void rejectZeroBasedPosition() throws IOException {
        apply(2,ONE.replace("\t1\t","\t0\t"),CUT);
    }

    @Test void absentThresholdsSkip() throws IOException {
        check(3,"--variants",save("variants",HEADER+ONE),"--thresholds",dir.resolve("absent").toString());
    }
}
