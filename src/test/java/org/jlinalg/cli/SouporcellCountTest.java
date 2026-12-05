/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SouporcellCountTest {
    @TempDir Path dir;

    @Test void originalVariantDisplayUsesZeroBasedPositionsAndVcfOrder() throws IOException {
        Path vcf = dir.resolve("sites.vcf"), labels = dir.resolve("variants.tsv");
        Files.writeString(vcf, "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
                + "chr_1\t12\t.\tC\tT\t.\t.\t.\nchr2\t1\t.\tA\tG,T\t.\t.\t.\n");
        Files.writeString(labels, "chr_1_11\nchr2_0\n");
        SouporcellCountCli.verifyVariants(vcf, labels, 2);
        Files.writeString(labels, "chr_1_12\nchr2_1\n");
        assertThrows(IOException.class, () -> SouporcellCountCli.verifyVariants(vcf, labels, 2));
    }

    @Test void validZeroCoverageCanBeReportedByCountAndIsRejectedByAssign() throws IOException {
        Path mtx = dir.resolve("empty.mtx"), ids = dir.resolve("barcodes.tsv");
        Files.writeString(mtx, "%%MatrixMarket matrix coordinate real general\n% written by sprs\n2 1 0\n");
        Files.writeString(ids, "C1\n");
        assertEquals(0, SouporcellCountInputs.inspect(mtx, mtx, ids).shape().entries());
        assertThrows(IOException.class, () -> SouporcellCountInputs.prepare(mtx, mtx, ids, Files.createDirectory(dir.resolve("work"))));
    }

    @Test void missingBamIndexEmitsActionableSkipWithoutCounts() throws IOException {
        Path bam = Files.createFile(dir.resolve("input.bam"));
        Path fasta = Files.createFile(dir.resolve("ref.fa"));
        Path vcf = Files.createFile(dir.resolve("sites.vcf"));
        Path ids = Files.writeString(dir.resolve("ids"), "C1\n");
        Path out = dir.resolve("out");
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(3, SouporcellCountCli.run(new String[]{"--bam",bam.toString(),"--fasta",fasta.toString(),
                    "--vcf",vcf.toString(),"--barcodes",ids.toString(),"--out",out.toString()}, stream, stream));
        }
        assertTrue(log.toString().contains("Restore a readable BAM index"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(out.resolve("results")));
    }
}
