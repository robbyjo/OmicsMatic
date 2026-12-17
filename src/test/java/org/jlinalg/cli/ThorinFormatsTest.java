/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class ThorinFormatsTest {
    @TempDir Path dir;
    final ByteArrayOutputStream messages = new ByteArrayOutputStream();

    Path panel(String name, String names, String calls) throws IOException {
        var text = new StringBuilder("##fileformat=VCFv4.2\n##contig=<ID=20>\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + names + "\n");
        for (int i = 1; i <= 6; i++)
            text.append("20\t").append(i).append("\t").append(name).append(i)
                    .append("\tA\tC\t.\t.\t.\tGT\t").append(calls).append("\n");
        Path vcf = Files.writeString(dir.resolve(name + ".vcf"), text);
        Path bcf = dir.resolve(name + ".bcf");
        ThorinBcfWriter.write(vcf, bcf);
        return bcf;
    }

    int run(String format, String folder, Path left, Path right) throws IOException {
        Path map = Files.writeString(dir.resolve("map"), "bp rate cm\n1 1 1\n6 1 5\n");
        Path groups = Files.writeString(dir.resolve("groups"), "child G1=p\n");
        var stream = new PrintStream(messages);
        return ThorinCli.run(new String[]{"map", "--input", left.toString(), "--unrelated", right.toString(),
                "--map", map.toString(), "--groups", groups.toString(), "--chromosome", "20",
                "--profile", "pipeline", "--scaffold-format", format, "--out", dir.resolve(folder).toString()},
                stream, stream);
    }

    @Test void nativeBcfMatchesTextWithBackgroundIds() throws IOException {
        Path left = panel("family", "p\tchild", "0|0\t1|0"), right = panel("ref", "bg", "1|1");
        assertEquals(0, run("both", "binary", left, right), messages.toString());
        assertEquals(0, run("vcf", "text", dir.resolve("family.vcf"), dir.resolve("ref.vcf")), messages.toString());
        for (var name : List.of("scaffold.vcf", "segments.tsv", "probabilities.tsv", "scaffolded_samples.txt"))
            assertEquals(-1L, Files.mismatch(dir.resolve("text/" + name), dir.resolve("binary/" + name)));
        assertTrue(Files.readString(dir.resolve("binary/scaffold.vcf")).contains("\tref1\t"));
        String status = Files.readString(dir.resolve("binary/WARNINGS.md"));
        assertTrue(status.contains("Marker IDs differ at 6"));
        assertTrue(status.contains("Single surrogate group"));
        assertFalse(Files.exists(dir.resolve("binary/family-projection.vcf")));
        assertFalse(Files.exists(dir.resolve("binary/background-projection.vcf")));
        assertFalse(Files.exists(dir.resolve("text/scaffold.bcf")));
        assertTrue(Files.size(dir.resolve("binary/scaffold.bcf.csi")) > 0);
    }

    @Test void mixedInputsAndBinaryOnlyOutput() throws IOException {
        Path left = panel("family", "p\tchild", "0/0\t1|0");
        panel("ref", "bg", "1/1");
        assertEquals(0, run("bcf", "mixed", left, dir.resolve("ref.vcf")), messages.toString());
        assertTrue(Files.size(dir.resolve("mixed/scaffold.bcf")) > 0);
        assertTrue(Files.size(dir.resolve("mixed/scaffold.bcf.csi")) > 0);
        assertFalse(Files.exists(dir.resolve("mixed/scaffold.vcf")));
    }

    @Test void failedAnalysisPublishesNoProjectionOrResults() throws IOException {
        Path left = panel("family", "p\tchild", "0|0\t1|0"), right = panel("ref", "bg", "1/0");
        assertEquals(2, run("both", "bad", left, right), messages.toString());
        assertEquals(2, run("bam", "format", left, right), messages.toString());
        for (var folder : List.of("bad", "format")) {
            assertTrue(Files.readString(dir.resolve(folder + "/WARNINGS.md")).contains("FAIL2"));
            for (var name : List.of("work", "family-projection.vcf", "background-projection.vcf",
                    "scaffold.vcf", "scaffold.bcf", "scaffold.bcf.csi", "probabilities.tsv", "segments.tsv"))
                assertFalse(Files.exists(dir.resolve(folder).resolve(name)));
        }
    }
}
