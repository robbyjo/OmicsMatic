/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import java.util.zip.ZipInputStream;
import org.jlinalg.genetics.GeneticPrincipalComponents.SampleId;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class PcairNativeTest {
    @TempDir Path root;

    @BeforeEach void unpack() throws IOException {
        var files = new HashSet<>(List.of("cohort.bed", "cohort.bim", "cohort.fam",
                "matrix-samples.tsv", "kinship.values.tsv"));
        try (var zip = new ZipInputStream(Files.newInputStream(Path.of("examples/genesis-tools/inputs.zip")))) {
            for (var entry = zip.getNextEntry(); entry != null; entry = zip.getNextEntry()) {
                if (files.remove(entry.getName())) Files.copy(zip, root.resolve(entry.getName()));
            }
        }
        assertTrue(files.isEmpty(), files.toString());
    }

    private Path run(String name, String source, int code, String... options) throws IOException {
        Path out = root.resolve(name);
        var args = new ArrayList<>(List.of("pcair", "--bfile", root.resolve("cohort").toString(),
                "--source", source, "--maf", "0.005", "--missing-rate", "0.01", "--components", "10",
                "--out", out.toString(), "--no-config", "--no-log"));
        if (source.equals("matrix")) args.addAll(List.of("--matrix-samples", root.resolve("matrix-samples.tsv").toString(),
                "--kinship", root.resolve("kinship.values.tsv").toString()));
        args.addAll(List.of(options));
        var text = new ByteArrayOutputStream();
        try (var sink = new PrintStream(text)) {
            assertEquals(code, GenesisWorkflowToolsCli.run(args.toArray(String[]::new), sink, sink), text.toString());
        }
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        assertFalse(Files.exists(out.resolve("work")));
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(text.toString().contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var entries = Files.list(out)) {
                assertFalse(entries.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    @Test void computedKingAndSuppliedMatrixAgreeWithGenesisFixture() throws IOException {
        Path king = run("computed", "king", 0);
        Path matrix = run("supplied", "matrix", 0, "--divergence", root.resolve("kinship.values.tsv").toString());
        for (String tab : List.of("scores.tsv", "eigenvalues.tsv"))
            assertEquals(-1L, Files.mismatch(king.resolve(tab), matrix.resolve(tab)), tab);
        var scores = Files.readAllLines(king.resolve("scores.tsv"));
        assertEquals(65, scores.size());
        assertEquals(36, scores.stream().filter(s -> s.contains("\tunrelated\t")).count());
        assertEquals(28, scores.stream().filter(s -> s.contains("\trelated\t")).count());
        assertTrue(scores.get(1).startsWith("1\tfamilyα\tNA\t1\trelated\t432\tCOMPLETE\t"));
        assertTrue(scores.get(2).startsWith("2\tfamilyα\tNaN\t2\t"));
        assertEquals(0.16171627447752324, Math.abs(Double.parseDouble(scores.get(1).split("\t")[7])), 1e-10);
        var eigen = Files.readAllLines(king.resolve("eigenvalues.tsv"));
        assertEquals(11, eigen.size());
        assertEquals(3.1728912488829, Double.parseDouble(eigen.get(1).split("\t")[1]), 1e-10);
        var variants = Files.readAllLines(matrix.resolve("variant-qc.tsv"));
        assertEquals(513, variants.size());
        assertEquals(432, variants.stream().filter(s -> s.endsWith("\tSELECTED_AFTER_QC")).count());
        assertTrue(Files.readString(king.resolve("WARNINGS.md")).contains("without family grouping"));
        assertFalse(Files.readString(matrix.resolve("WARNINGS.md")).contains("also determines ancestry divergence"));
    }

    @Test void rejectMismatchedRosterAndAsymmetricMatrix() throws IOException {
        Path roster = root.resolve("matrix-samples.tsv");
        String original = Files.readString(roster);
        Files.writeString(roster, original.replace("familyα\tNA", "familyα\tNaN"));
        run("duplicate", "matrix", 2);
        Files.writeString(roster, original);
        Path values = root.resolve("kinship.values.tsv");
        Files.writeString(values, Files.readString(values).replace("\n2\t1\t0x1p-1", "\n2\t1\t0x1p-2"));
        Path out = run("asymmetric", "matrix", 2);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Asymmetric"));
    }

    @Test void malformedOrConflictingInputAndCapacityFailuresPublishNoTables() throws IOException {
        run("conflict", "king", 2, "--kin-file", "ignored.kin");
        run("capacity", "king", 2, "--maximum-products", "1");
        Path bim = root.resolve("cohort.bim");
        Files.writeString(bim, Files.readString(bim).replaceFirst("^\\S+", "X"));
        run("chromosome", "king", 2);
    }

    @Test void missingInputIsSkipped() throws IOException {
        run("report", "kin-file", 3, "--kin-file", root.resolve("absent.kin").toString());
        Files.delete(root.resolve("cohort.bed"));
        run("genotypes", "king", 3);
    }

    @Test void kingPairsRequireExplicitZerosAndPreserveSourceOrder() throws IOException {
        var ids = List.of(new SampleId("0", "S2"), new SampleId("0", "S1"), new SampleId("0", "S10"));
        Path file = root.resolve("source.kin");
        String header = "FID\tID1\tID2\tN_SNP\tZ0\tPhi\tHetHet\tIBS0\tKinship\tError\n";
        String pairs = "0\tS2\tS1\t100\t1\t0\t0.2\t0.1\t-0.08\t0\n"
                + "0\tS2\tS10\t100\t1\t0\t0.2\t0.1\t0\t0\n";
        String last = "0\tS1\tS10\t100\t1\t0\t0.2\t0.1\t0\t0\n";
        Files.writeString(file, header + pairs);
        assertThrows(IOException.class, () -> PcairKingFile.load(file, ids));
        Files.writeString(file, header + pairs + last);
        var report = PcairKingFile.load(file, ids);
        assertArrayEquals(new int[]{1, 0, 2}, report.order());
        assertEquals(-0.08, report.values()[1][0]);
        assertEquals(0.5, report.values()[2][2]);
        Files.writeString(file, header + pairs + last.replace("S1\tS10", "S10\tS2"));
        assertThrows(IOException.class, () -> PcairKingFile.load(file, ids));
    }
}
