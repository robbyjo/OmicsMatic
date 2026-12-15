/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class VcftoolsLdTest {
    @TempDir Path root;
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    private Path vcf(String left, String right) throws Exception {
        Path file = root.resolve("input.vcf.gz");
        try (var out = new GZIPOutputStream(Files.newOutputStream(file))) {
            String data = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ta\tb\tc\td\n"
                    + "1\t10\tx;alias\tA\tG\t.\tPASS\t.\tGT\t" + left + "\n"
                    + "1\t11\ty\tC\tA\t.\tPASS\t.\tGT\t" + right + "\n";
            out.write(data.getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        return file;
    }

    private int run(Path file, String mode, String out, String... extras) throws Exception {
        Path pairs = root.resolve("pairs.tsv");
        Files.writeString(pairs, "ID1\tID2\nalias\ty\n");
        var args = new java.util.ArrayList<>(List.of("ld-pairs", "--input", file.toString(),
                "--pairs", pairs.toString(), "--mode", mode, "--out", root.resolve(out).toString()));
        args.addAll(List.of(extras));
        var stream = new PrintStream(messages);
        return VcftoolsCli.run(args.toArray(String[]::new), stream, stream);
    }

    private String[] result(String directory) throws Exception {
        return Files.readAllLines(root.resolve(directory).resolve("ld.tsv")).get(1).split("\t");
    }

    @Test void homologOrderingChangesHaplotypeCorrelationOnly() throws Exception {
        Path file = vcf("0|0\t0|1\t1|0\t1|1", "0|0\t1|0\t0|1\t1|1");
        assertEquals(0, run(file, "genotype", "geno"));
        assertEquals(0, run(file, "haplotype", "hap"));
        assertArrayEquals(new String[]{"alias", "y", "1", "10", "11", "4", "4", "1.0"}, result("geno"));
        assertArrayEquals(new String[]{"alias", "y", "1", "10", "11", "4", "8", "0.0"}, result("hap"));
    }

    @Test void keepsSamplesByIdAndExcludesMissingCallsPairwise() throws Exception {
        Path file = vcf("1/1\t0/0\t./.\t0/1", "0/0\t1/1\t1/0\t0/1");
        Path keep = root.resolve("keep.txt");
        Files.writeString(keep, "c\nb\na\n");
        assertEquals(0, run(file, "genotype", "geno", "--keep", keep.toString()));
        assertArrayEquals(new String[]{"alias", "y", "1", "10", "11", "2", "2", "1.0"}, result("geno"));
        assertEquals(2, run(file, "haplotype", "hap", "--keep", keep.toString()));
        assertFalse(Files.exists(root.resolve("hap/ld.tsv")));
        assertTrue(messages.toString().contains("phase haplotype inputs"));
    }

    @Test void reportsUndefinedCorrelationAndRejectsUnknownSamples() throws Exception {
        Path file = vcf("0|0\t0|0\t0|0\t0|0", "0|0\t0|1\t1|0\t1|1");
        assertEquals(0, run(file, "genotype", "mono"));
        assertEquals("NaN", result("mono")[7]);
        assertTrue(Files.exists(root.resolve("mono/WARNINGS.md")));
        Path keep = root.resolve("keep.txt");
        Files.writeString(keep, "absent\n");
        assertEquals(2, run(file, "genotype", "bad", "--keep", keep.toString()));
        assertFalse(Files.exists(root.resolve("bad")));
        assertEquals(2, run(file, "genotype", "mono"));
        assertEquals("NaN", result("mono")[7]);
    }
}
