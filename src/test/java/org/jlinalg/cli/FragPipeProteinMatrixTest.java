/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FragPipeProteinMatrixTest {
    @TempDir Path dir;
    private final PrintStream log = new PrintStream(new ByteArrayOutputStream());

    private int run(Path input, String measure, String output) {
        return FragPipeProteinMatrix.run(List.of("--input", input.toString(), "--measure", measure,
                "--out", dir.resolve(output).toString()), log, log);
    }

    @Test void projectsAllDocumentedMeasuresWithoutMixingOverlappingNames() throws Exception {
        String[] options = {"spectral-count", "unique-spectral-count", "total-spectral-count",
                "intensity", "unique-intensity", "total-intensity", "maxlfq", "maxlfq-unique", "maxlfq-total"};
        String[] labels = {"Spectral Count", "Unique Spectral Count", "Total Spectral Count", "Intensity",
                "Unique Intensity", "Total Intensity", "MaxLFQ Intensity", "MaxLFQ Unique Intensity", "MaxLFQ Total Intensity"};
        StringBuilder header = new StringBuilder("\uFEFFProtein\tProtein ID\tGene\tIndistinguishable Proteins");
        StringBuilder values = new StringBuilder("sp|A|ENTRY\tA\tGENE\tsp|B|ENTRY2");
        for (int i = 0; i < labels.length; i++) {
            header.append("\tRun 10 ").append(labels[i]).append("\t07 ").append(labels[i]);
            values.append('\t').append(i + 1).append("\t0");
        }
        Path input = dir.resolve("combined_protein.tsv.gz");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(input))) {
            gzip.write((header + "\r\n" + values + "\r\n").getBytes(StandardCharsets.UTF_8));
        }
        for (int i = 0; i < options.length; i++) {
            assertEquals(0, run(input, options[i], options[i]));
            var base = dir.resolve(options[i]);
            assertEquals("Protein\tRun 10\t07\nsp|A|ENTRY\t" + (i + 1) + "\t0\n", Files.readString(base.resolve("matrix.tsv")));
            assertTrue(Files.readString(base.resolve("protein-groups.tsv")).endsWith("1\tsp|A|ENTRY\tA\tGENE\tsp|B|ENTRY2\n"));
            assertFalse(Files.exists(base.resolve("count-discrepancies.tsv")));
        }
    }

    @Test void comparesCombinedCountsExactlyAndPreservesRepeatedGroupsAndMissingness() throws Exception {
        Path input = dir.resolve("combined_protein.tsv");
        Files.writeString(input, "Protein\tProtein ID\tCombined Total Peptides\tCombined Spectral Count\tB Spectral Count\tA Spectral Count\n"
                + "p\tX\t2\t5\t2\t2\np\tX\t1\t999999999999999999999999\t999999999999999999999998\t1\n"
                + "q\tY\t1\t3\tNA\t0\nr\tZ\t0\t\t\tNaN\n");
        assertEquals(0, run(input, "spectral-count", "out"));
        Path out = dir.resolve("out");
        assertEquals(List.of("input_row\tProtein\tcombined_reported\tsample_sum\treason", "1\tp\t5\t4\tdifferent",
                "3\tq\t3\t\tmissing", "4\tr\t\t\tmissing"), Files.readAllLines(out.resolve("count-discrepancies.tsv")));
        assertEquals(List.of("Protein\tB\tA", "p\t2\t2", "p\t999999999999999999999998\t1", "q\tNA\t0", "r\t\tNaN"),
                Files.readAllLines(out.resolve("matrix.tsv")));
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("Repeated")); assertTrue(warnings.contains("3 missing measurements"));
        assertTrue(warnings.contains("3 combined spectral counts"));
    }

    @Test void rejectsWrongTableAndInvalidValuesWithoutPartialMatrices() throws Exception {
        Path input = dir.resolve("report");
        for (String bad : List.of("Protein\tProtein ID\tPeptide Sequence\tA Intensity\np\tx\tpep\t2\n",
                "Protein\tProtein ID\tIndistinguishable Proteins\tA Intensity\tA Intensity\n",
                "Protein\tProtein ID\tIndistinguishable Proteins\tA Intensity\np\tX\t\t1E4\np\tX\t\t-1\n",
                "Protein\tProtein ID\tIndistinguishable Proteins\tA Intensity\np\tX\t\tInfinity\n",
                "Protein\tProtein ID\tIndistinguishable Proteins\tA MaxLFQ Intensity\np\tX\t\t1\n")) {
            Files.writeString(input, bad);
            String out = "failure-" + bad.hashCode();
            assertEquals(2, run(input, "intensity", out));
            assertTrue(Files.exists(dir.resolve(out).resolve("WARNINGS.md")));
            assertFalse(Files.exists(dir.resolve(out).resolve("matrix.tsv")));
        }
        assertEquals(3, run(dir.resolve("missing"), "intensity", "missing-result"));
        assertTrue(Files.readString(dir.resolve("missing-result/WARNINGS.md")).contains("--input"));
    }

    @Test void keepsReportedIntensityPrecisionAndAnExistingDestination() throws Exception {
        Path input = dir.resolve("report");
        Files.writeString(input, "Protein\tProtein ID\tIndistinguishable Proteins\tA Intensity\np\tx\t\t1.234500E9\n");
        assertEquals(0, run(input, "intensity", "out"));
        Path matrix = dir.resolve("out/matrix.tsv");
        assertEquals("Protein\tA\np\t1.234500E9\n", Files.readString(matrix));
        assertEquals(2, run(input, "intensity", "out"));
        assertEquals("Protein\tA\np\t1.234500E9\n", Files.readString(matrix));
    }

    @Test void declaredExperimentNamesDisambiguateOverlappingQuantificationLabels() throws Exception {
        Path input = dir.resolve("report");
        Path names = dir.resolve("samples.txt");
        Files.writeString(names, "Tumor MaxLFQ\nControl Total\n");
        Files.writeString(input, "Protein\tProtein ID\tProtein Probability\tControl Total Intensity\tTumor MaxLFQ Intensity\np\tid\t1\t5\t7\n");
        var arguments = List.of("--input", input.toString(), "--measure", "intensity", "--samples", names.toString(),
                "--out", dir.resolve("selected").toString());
        assertEquals(0, FragPipeProteinMatrix.run(arguments, log, log));
        assertEquals("Protein\tControl Total\tTumor MaxLFQ\np\t5\t7\n", Files.readString(dir.resolve("selected/matrix.tsv")));
        Files.writeString(names, "Tumor\nTumor MaxLFQ\nControl Total\n");
        var ambiguous = new java.util.ArrayList<>(arguments);
        ambiguous.set(ambiguous.size() - 1, dir.resolve("ambiguous").toString());
        assertEquals(2, FragPipeProteinMatrix.run(ambiguous, log, log));
        assertTrue(Files.readString(dir.resolve("ambiguous/WARNINGS.md")).contains("two declared experiments"));
        assertFalse(Files.exists(dir.resolve("ambiguous/matrix.tsv")));
    }
    @Test void globalLoggingFlagsAreAcceptedByAllFivePublicOperations() {
        for (String name : List.of("run-original", "dry-run-original", "check-centroid-original", "protein-matrix", "reprint")) {
            var bytes = new ByteArrayOutputStream();
            var output = new PrintStream(bytes);
            assertEquals(0, FragPipeCli.run(new String[]{"--no-config", name, "--help", "--no-log"}, output, log));
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains("fragpipe " + name));
        }
    }
}
