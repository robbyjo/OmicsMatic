/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class RTrackLiftOriginalCliTest {
    @TempDir Path dir;
    private int run(String target, String... extra) throws Exception {
        Path input = dir.resolve("ranges");
        Path chain = dir.resolve("chain");
        Files.writeString(input, "id\tchrom\tstart\tend\tstrand\n");
        Files.writeString(chain, "chain 1 chr1 10 + 0 10 chrA 10 + 0 10 1\n10\n");
        var args = new ArrayList<>(List.of("--out", dir.resolve(target).toString(), "--input",
                input.toString(), "--chain", chain.toString(), "--rscript", dir.resolve("missing-r").toString()));
        args.addAll(List.of(extra));
        try (var s = new PrintStream(new ByteArrayOutputStream())) {
            return RTrackLiftOriginalCli.run(args.toArray(String[]::new), s, s);
        }
    }
    @Test void skipMissingInterpreterWithSetupAndNoMappedProducts() throws Exception {
        assertEquals(3, run("missing"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(dir.resolve("missing/ranges.tsv")));
        assertTrue(Files.exists(dir.resolve("chain")));
    }
    @Test void unknownEditionAndInvalidExclusionHaveActionableErrors() throws Exception {
        assertEquals(2, run("wrong", "--edition", "1.26.0"));
        assertTrue(Files.readString(dir.resolve("wrong/WARNINGS.md")).contains("1.62.0"));
        assertEquals(2, run("bad", "--exclude", "\t"));
    }
    @Test void gzipWorksWithoutFilenameExtensionAndLeavesInputUntouched() throws Exception {
        byte[] data = "chain 1 a 10 + 0 10 b 10 + 0 10 1\n10\n".getBytes(java.nio.charset.StandardCharsets.UTF_8);
        Path compressed = dir.resolve("packed");
        try (var gzip = new GZIPOutputStream(Files.newOutputStream(compressed))) { gzip.write(data); }
        byte[] original = Files.readAllBytes(compressed);
        assertArrayEquals(data, Files.readAllBytes(RTrackLiftOriginalCli.plainChain(compressed, dir)));
        assertArrayEquals(original, Files.readAllBytes(compressed));
        Path plain = dir.resolve("test.chain");
        Files.write(plain, data);
        assertEquals(plain, RTrackLiftOriginalCli.plainChain(plain, dir));
    }
    @Test void refusesMalformedCompressedChainBeforeProducingTables() throws Exception {
        Path packed = dir.resolve("broken.gz");
        Files.write(packed, new byte[]{0x1f, (byte)0x8b, 0, 0});
        assertThrows(java.io.IOException.class, () -> RTrackLiftOriginalCli.plainChain(packed, dir));
    }
}
