/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class GlnexusCliTest {
    @TempDir Path temp;

    private int run(String... args) {
        try (var out = new PrintStream(java.io.OutputStream.nullOutputStream())) {
            return GlnexusCli.run(args, out, out);
        }
    }

    @Test void originalVersionMustBeTaggedRelease() throws IOException {
        Path log = temp.resolve("help.log");
        Files.writeString(log, "[info] glnexus_cli release v1.4.1-0-g68e25e5 Aug 13 2021\nUsage");
        assertEquals("glnexus_cli release v1.4.1-0-g68e25e5", GlnexusOriginal.readBanner(log));
        Files.writeString(log, "[info] glnexus_cli release v1.4.1-1-gaaaaaa Nov 2021\n");
        assertEquals("", GlnexusOriginal.readBanner(log));
    }

    @Test void yamlStagesLiteralBytesAndPresetPassesThrough() throws IOException {
        var hashes = new LinkedHashMap<String,String>();
        var pins = new ArrayList<AnalysisFileSupport.Pin>();
        assertEquals("DeepVariant_unfiltered", GlnexusOriginal.configuration("DeepVariant_unfiltered", temp, pins, hashes));
        Path input = Files.writeString(temp.resolve("my caller-v2.3!.yaml"), "# custom config\n");
        Path staged = Path.of(GlnexusOriginal.configuration(input.toString(), temp, pins, hashes));
        assertEquals("settings.yml", staged.getFileName().toString());
        assertEquals(-1, Files.mismatch(input, staged));
        assertEquals(FollowupSupport.hash(input), hashes.get("caller_config"));
        assertEquals(1, pins.size());
    }

    private Path list(int count) throws IOException {
        Path inputs = Files.createDirectory(temp.resolve("a list"));
        Files.writeString(inputs.resolve("case A.g.vcf"), "##fileformat=VCFv4.2\n##contig=<ID=1,length=100>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n");
        return Files.writeString(inputs.resolve("list.txt"), "case A.g.vcf\n".repeat(count));
    }

    @Test void missingOriginalSkipsWithoutPublishingPartialBcf() throws IOException {
        Path dir = temp.resolve("skip");
        assertEquals(3, run("joint-call", "--caller-config", "DeepVariant", "--gvcf-list", list(1).toString(),
                "--glnexus", temp.resolve("absent").toString(), "--out", dir.toString()));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dir.resolve("cohort.bcf")));
    }

    @Test void repeatedInputFailsAndProtectsExistingOutput() throws IOException {
        Path dir = temp.resolve("fail");
        Path input = list(2);
        assertEquals(2, run("joint-call", "--caller-config", "DeepVariant", "--gvcf-list", input.toString(), "--out", dir.toString()));
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("Duplicate gVCF"));
        assertFalse(Files.exists(dir.resolve("cohort.bcf")));
        Files.writeString(dir.resolve("keep"), "previous run");
        assertEquals(2, run("joint-call", "--caller-config", "DeepVariant", "--gvcf-list", input.toString(), "--out", dir.toString()));
        assertEquals("previous run", Files.readString(dir.resolve("keep")));
    }

    @Test void glnexusMissingAdPaddingPreservesWireBytesAndOtherReadersStayStrict() throws IOException {
        byte[] ad = {(byte) 0x80, (byte) 0x81, 0, 14};
        Path bcf = oneSite("AD", ad);
        String original = FollowupSupport.hash(bcf);
        var manifest = new LinkedHashMap<String,Object>();
        assertEquals(1, GlnexusOriginal.validateBcf(bcf, Set.of("S1"), manifest).records());
        assertEquals(1L, manifest.get("missing_ad_vectors_with_trailing_storage"));
        assertEquals(original, FollowupSupport.hash(bcf));
        assertThrows(IOException.class, () -> ShapeitBcf.read(bcf, ShapeitBcf.Limits.defaults(), row -> {}, () -> {}));
        Path other = oneSite("PL", ad);
        assertThrows(IOException.class, () -> GlnexusOriginal.validateBcf(other, Set.of("S1"), new LinkedHashMap<>()));
        Path nonmissing = oneSite("AD", new byte[]{3, (byte) 0x81, 0, 14});
        assertThrows(IOException.class, () -> GlnexusOriginal.validateBcf(nonmissing, Set.of("S1"), new LinkedHashMap<>()));
    }

    private Path oneSite(String tag, byte[] values) throws IOException {
        byte[] header = ("##fileformat=VCFv4.2\n##contig=<ID=1,length=100,IDX=0>\n"
                + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\",IDX=1>\n"
                + "##FORMAT=<ID=" + tag + ",Number=.,Type=Integer,Description=\"Counts\",IDX=2>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\0").getBytes(StandardCharsets.UTF_8);
        byte[] shared = ByteBuffer.allocate(32).order(ByteOrder.LITTLE_ENDIAN)
                .putInt(0).putInt(0).putInt(1).putInt(0x7f800001)
                .putInt(2 << 16).putInt((2 << 24) | 1)
                .put(new byte[]{0x17,'.',0x17,'A',0x17,'C',0x11,0}).array();
        byte[] individual = ByteBuffer.allocate(8 + values.length)
                .put(new byte[]{0x11,1,0x21,2,4,0x11,2,(byte)((values.length << 4) | 1)}).put(values).array();
        byte[] file = ByteBuffer.allocate(17 + header.length + shared.length + individual.length).order(ByteOrder.LITTLE_ENDIAN)
                .put(new byte[]{'B','C','F',2,2}).putInt(header.length).put(header).putInt(shared.length)
                .putInt(individual.length).put(shared).put(individual).array();
        return Files.write(Files.createTempFile(temp, "single-", ".bcf"), file);
    }

    @Test void cohortHeaderAndTruncationAreCheckedEvenWithNoVariants() throws IOException {
        byte[] header = ("##fileformat=VCFv4.2\n##contig=<ID=1,length=100,IDX=0>\n"
                + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\n\0").getBytes(StandardCharsets.UTF_8);
        byte[] file = ByteBuffer.allocate(9 + header.length).order(ByteOrder.LITTLE_ENDIAN)
                .put(new byte[]{'B','C','F',2,2}).putInt(header.length).put(header).array();
        Path bcf = Files.write(temp.resolve("out.bcf"), file);
        assertEquals(0, GlnexusOriginal.validateBcf(bcf, Set.of("S1"), new LinkedHashMap<>()).records());
        assertThrows(IOException.class, () -> GlnexusOriginal.validateBcf(bcf, Set.of("S2"), new LinkedHashMap<>()));
        Files.write(bcf, new byte[]{70}, java.nio.file.StandardOpenOption.APPEND);
        assertThrows(IOException.class, () -> GlnexusOriginal.validateBcf(bcf, Set.of("S1"), new LinkedHashMap<>()));
    }
}
