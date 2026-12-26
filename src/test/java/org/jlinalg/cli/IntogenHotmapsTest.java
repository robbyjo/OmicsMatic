/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class IntogenHotmapsTest {
    @TempDir Path root;
    private static final String HEADER = "Hugo_Symbol\tChromosome\tStart_Position\tEnd_Position\tReference_Allele"
            + "\tTumor_Seq_Allele2\tTumor_Sample_Barcode\tVariant_Classification\tTranscript_ID\tHGVSp_Short\n";
    private static final String ROW = "TEST\t1\t15\t15\tC\tT\tS1\tMissense_Mutation\tTXTEST\tp.P5L\n";

    @Test void packagedSourceHasAllStages() throws Exception {
        IntogenHotmaps.unpack(root);
        Path source = root.resolve("v2023");
        assertTrue(Files.readString(source.resolve("LICENSE")).contains("GNU GPLv3"));
        for (String name : List.of("map_maf_to_structure", "convert_maf_to_mupit", "filter_hypermutated",
                "count_mutations", "format_mutations_table", "hotspot", "multiple_testing_correction",
                "find_hotspot_regions_gene", "postprocess", "src/randomizer_aa", "src/simulation_signatures"))
            assertTrue(Files.size(source.resolve("scripts/" + name + ".py")) > 100);
    }

    @Test void validatePreparedSnvs() throws IOException {
        Path file = root.resolve("input.maf");
        assertEquals(1, IntogenHotmaps.checkMaf(Files.writeString(file, HEADER + ROW)));
        for (var text : List.of(ROW, HEADER + ROW.replace("TEST\t", "T'EST\t"),
                HEADER + ROW.replace("15\t15", "15\t16"), HEADER + ROW.replace("S1", "S;1"),
                HEADER + ROW.replace("\tC\t", "\tAC\t")))
            assertThrows(IOException.class, () -> IntogenHotmaps.checkMaf(Files.writeString(file, text)));
    }

    @Test void requirePositiveFiniteSignature() throws IOException {
        Path path = root.resolve("signature.json");
        IntogenHotmaps.signature(Files.writeString(path, "{\"ACC>T\":1,\"ACA>G\":0}"));
        for (String text : List.of("{}", "{\"ACC>T\":0}", "{\"ACC>T\":-1}", "{\"ACC>T\":1e999}",
                "{\"ACC>C\":1}", "{\"ACA>G\":\"1\"}", "{\"A>G\":1}"))
            assertThrows(IOException.class, () -> IntogenHotmaps.signature(Files.writeString(path, text)));
    }

    private void check(String cohort, int code) throws IOException {
        Path out = root.resolve("out");
        String maf = Files.writeString(root.resolve("input.maf"), HEADER + ROW).toString();
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            int status = IntogenCli.run(new String[]{"hotmaps-original", "--cohort", cohort,
                    "--mutations", maf, "--python", root.resolve("absent").toString(),
                    "--seed", "3", "--out", out.toString()}, stream, stream);
            assertEquals(code, status, bytes.toString());
        }
        assertTrue(bytes.toString().contains(code == 3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(code == 3 ? "--python" : "cohort"));
        assertFalse(Files.exists(out.resolve("work")));
        assertFalse(Files.exists(out.resolve("TEST.out.gz")));
    }

    @Test void skipUnavailableRuntime() throws IOException { check("TEST", 3); }
    @Test void rejectAmbiguousCohort() throws IOException { check("TEST.2", 2); }
}
