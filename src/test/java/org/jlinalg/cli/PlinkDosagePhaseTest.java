/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PlinkDosagePhaseTest {
    @TempDir Path tmp;
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"ALT dosage\">\n"
            + "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype probabilities\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\te\tf\n";
    private static final String X = "1\t100\tx\tA\tG\t.\tPASS\t.\tDS\t0\t0\t2\t2\t2\t.\n";
    private static final String Y = "1\t200\ty\tA\tG\t.\tPASS\t.\tDS\t0\t1\t1\t2\t.\t0\n";
    private static final String ASSOC = "ID\tA1\tP\nx\tG\t1e-10\ny\tA\t1e-9\n";

    private Path run(int code, String name, String mode, String panel, String field, String assoc,
                     String... extra) throws Exception {
        Path dir = tmp.resolve(name);
        Path input = Files.writeString(tmp.resolve(name + ".vcf"), HEADER + panel);
        var args = new ArrayList<>(List.of("--task", "dosage", "--engine", "native",
                "--operation", assoc == null ? "ld" : "clump", "--ld-mode", mode,
                "--vcf", input.toString(), "--dosage", field, "--out", dir.toString(), "--no-config", "--no-log"));
        if (assoc != null)
            args.addAll(List.of("--association", Files.writeString(tmp.resolve(name + ".tsv"), assoc).toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code, PlinkToolsCli.run(args.toArray(String[]::new), stream, stream), log::toString);
        }
        assertFalse(Files.exists(dir.resolve("work")));
        if (code == 2) {
            assertTrue(log.toString().contains("FAIL2"), log::toString);
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("FAIL2"));
            for (String file : List.of("result.clumps", "markers.tsv", "candidates.tsv", "candidate-audit.tsv",
                    "panel.phased.vcor1.bin", "panel.phased.vcor2.bin",
                    "panel.unphased.vcor1.bin", "panel.unphased.vcor2.bin"))
                assertFalse(Files.exists(dir.resolve(file)), file);
        }
        return dir;
    }

    private static void offDiagonal(Path dir, String file, double expected) throws Exception {
        assertEquals(List.of("x", "y"), Files.readAllLines(dir.resolve(file + ".vars")));
        byte[] bytes = Files.readAllBytes(dir.resolve(file));
        assertEquals(4 * Double.BYTES, bytes.length);
        var matrix = ByteBuffer.wrap(bytes).order(ByteOrder.LITTLE_ENDIAN).asDoubleBuffer();
        assertEquals(expected, matrix.get(1), 2e-12);
        assertEquals(expected, matrix.get(2), 2e-12);
    }

    @Test void sharedUnambiguousCallsDistinguishHaplotypeAndDosageCorrelation() throws Exception {
        // X is homozygous in all four shared calls. Three of eight chromosomes carry both ALTs.
        var signed = run(0, "signed", "haplotype", X + Y, "DS", null, "--stat", "r", "--allele-order", "ref");
        offDiagonal(signed, "panel.phased.vcor1.bin", .5);
        var square = run(0, "square", "haplotype", X + Y, "DS", null, "--stat", "r2");
        offDiagonal(square, "panel.phased.vcor2.bin", .25);
        var dosage = run(0, "dosage", "unphased", X + Y, "DS", null, "--stat", "r2");
        offDiagonal(dosage, "panel.unphased.vcor2.bin", .5);
    }

    @Test void siteWideMajorAllelesUseCallsOutsideThePair() throws Exception {
        // Both ALT frequencies are .5 on shared samples. With e and f, only X has ALT as major.
        var major = run(0, "major", "haplotype", X + Y, "DS", null, "--allele-order", "major", "--stat", "r");
        offDiagonal(major, "panel.phased.vcor1.bin", -.5);
        var square = run(0, "major2", "haplotype", X + Y, "DS", null, "--allele-order", "major", "--stat", "r2");
        offDiagonal(square, "panel.phased.vcor2.bin", .25);
    }

    @Test void genotypeProbabilitiesRetainFractionalDosage() throws Exception {
        // Expected Y dosages 0, .5, 1.5, 2 give 3.5 joint ALT copies among eight chromosomes.
        String gp = "1\t100\tx\tA\tG\t.\tPASS\t.\tGP\t1,0,0\t1,0,0\t0,0,1\t0,0,1\t.\t.\n"
                + "1\t200\ty\tA\tG\t.\tPASS\t.\tGP\t1,0,0\t.5,.5,0\t0,.5,.5\t0,0,1\t.\t.\n";
        var dir = run(0, "prob", "haplotype", gp, "GP", null, "--stat", "r", "--allele-order", "ref");
        offDiagonal(dir, "panel.phased.vcor1.bin", .75);
    }

    @Test void clumpComparesTheSelectedSquaredCorrelationWithTheCutoff() throws Exception {
        var hap = run(0, "hap", "haplotype", X + Y, "DS", ASSOC, "--clump-r2", ".375");
        var dosage = run(0, "ds", "unphased", X + Y, "DS", ASSOC, "--clump-r2", ".375");
        assertEquals(3, Files.readAllLines(hap.resolve("result.clumps")).size());
        var rows = Files.readAllLines(dosage.resolve("result.clumps"));
        assertEquals(2, rows.size());
        var header = List.of(rows.get(0).split("\t"));
        assertEquals("x", rows.get(1).split("\t")[header.indexOf("ID")]);
        assertEquals("y", rows.get(1).split("\t")[header.indexOf("SP2")]);
    }

    @Test void p107RetainsInfoAuditBeforeHaplotypeClumping() throws Exception {
        String assoc = "ID\tA1\tP\tINFO\nx\tG\t1e-10\t1\ny\tA\t1e-9\t.9\nz\tG\t1e-12\t.8\n";
        String z = X.replace("100\tx", "300\tz");
        var dir = run(0, "p107", "haplotype", X + Y + z, "DS", assoc, "--profile", "p107");
        assertEquals(List.of("ID\tSTATUS", "x\tPASS", "y\tPASS", "z\tLD_INFO_NOT_ABOVE_0.8"),
                Files.readAllLines(dir.resolve("candidate-audit.tsv")));
        var rows = Files.readAllLines(dir.resolve("result.clumps"));
        assertEquals(2, rows.size());
        var header = List.of(rows.get(0).split("\t"));
        assertEquals("x", rows.get(1).split("\t")[header.indexOf("ID")]);
        assertEquals("y", rows.get(1).split("\t")[header.indexOf("SP2")]);
    }

    @Test void phasedGenotypesAreRejectedEvenWhenDosageIsPresent() throws Exception {
        String y = "1\t200\ty\tA\tG\t.\tPASS\t.\tGT:DS\t0/0:0\t0|1:1\t0/1:1\t1/1:2\t./.:.\t0/0:0\n";
        run(2, "phasedLd", "haplotype", X + y, "DS", null);
        run(2, "phasedClump", "haplotype", X + y, "DS", ASSOC);
    }

    @Test void ambiguousSignsUseLowerRootAndExposeTheTie() throws Exception {
        String both = "1\t100\tx\tA\tG\t.\tPASS\t.\tDS\t1\t1\t1\t1\t1\t1\n";
        var dir = run(0, "ties", "haplotype", both + both.replace("100\tx", "200\ty"), "DS", null);
        offDiagonal(dir, "panel.phased.vcor1.bin", -1);
        assertEquals(4, Files.readAllLines(dir.resolve("phase-ties.tsv")).size());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("opposite signs"));
    }

    @Test void disjointAndMonomorphicPairsAreUndefinedEvenWithDosagePresent() {
        char m = PlinkLdPanel.MISSING;
        char[] a = {0, 8192, m, m};
        assertTrue(Double.isNaN(PlinkDosagePhase.pair(a, new char[]{m, m, 0, 8192}, false, false).r2()));
        assertTrue(Double.isNaN(PlinkDosagePhase.pair(a, new char[]{0, 0, 0, 8192}, false, false).r2()));
    }

    @Test void invalidModeDoesNotDefaultToUnphased() throws Exception {
        run(2, "badLd", "unknown", X + Y, "DS", null);
        run(2, "badClump", "unknown", X + Y, "DS", ASSOC);
    }
}
