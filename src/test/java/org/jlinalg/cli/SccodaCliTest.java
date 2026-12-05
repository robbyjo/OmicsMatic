/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SccodaCliTest {
    @TempDir Path dir;

    private Path write(String name, String text) throws IOException {
        Path file = dir.resolve(name);
        Files.writeString(file, text);
        return file;
    }

    private int run(String... args) {
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return SccodaCli.run(args, stream, stream);
        }
    }

    @Test void aggregatesUnsortedGzipLabelsAndAlignsMultipleCovariates() throws IOException {
        String data = "donor\ttype\tCondition\tage\n"
                + "S2\t\uD800\uDC00\ttreated\t45\nS1\t\uE000\tCtrl\t56\nS1\t\uE000\tCtrl\t56\n"
                + "S2\t\"B\"\" cell\"\ttreated\t45\nS2\t\ttreated\t45\n";
        Path cells = dir.resolve("cells.tsv.gz");
        try (var output = new GZIPOutputStream(Files.newOutputStream(cells))) { output.write(data.getBytes(StandardCharsets.UTF_8)); }
        Path dest = dir.resolve("out");
        assertEquals(0,run("aggregate","--cells",cells.toString(),"--sample-column","donor","--cell-type-column","type",
                "--covariate","Condition","--covariate","age","--out",dest.toString()));
        assertEquals("sample_id\t\"B\"\" cell\"\t\uE000\t\uD800\uDC00\nS1\t0\t2\t0\nS2\t1\t0\t1\n",
                Files.readString(dest.resolve("results/counts.tsv")));
        assertEquals("sample_id\tCondition\tage\nS1\tCtrl\t56\nS2\ttreated\t45\n",Files.readString(dest.resolve("results/covariates.tsv")));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Excluded 1"));
    }

    @Test void conflictingSampleCovariateFailsWithoutPublishingTables() throws IOException {
        Path cells=write("cells.tsv","sample_id\tcell_type\tcondition\nS1\tT\tA\nS1\tB\tB\n");
        Path dest=dir.resolve("out");
        assertEquals(2,run("aggregate","--cells",cells.toString(),"--covariate","condition","--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Conflicting covariates"));
        assertFalse(Files.exists(dest.resolve("results")));
    }

    @Test void invalidScientificOptionsKeepRecoveryInformation() throws IOException {
        Path dest=dir.resolve("out");
        assertEquals(2,run("fit","--out",dest.toString(),"--formlua","Condition"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("Unknown option"));
        assertFalse(Files.exists(dest.resolve("results")));
    }

    @Test void missingOriginalRuntimeIsAnActionableSkip() throws IOException {
        Path counts=write("counts.tsv","sample_id\tA\tB\nS1\t2\t1\nS2\t1\t2\n");
        Path design=write("cov.tsv","sample_id\tgroup\nS1\tfirst\nS2\tsecond\n");
        Path dest=dir.resolve("out");
        assertEquals(3,run("fit","--counts",counts.toString(),"--covariates",design.toString(),"--formula","group",
                "--python",dir.resolve("absent").toString(),"--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SCCODA_PYTHON"));
        assertFalse(Files.exists(dest.resolve("results")));
    }

    @Test void checksManifestFieldsAndEveryOriginalOutputChecksum() throws IOException {
        Path work=Files.createDirectory(dir.resolve("fit"));
        StringBuilder hashes=new StringBuilder();
        for (String name : List.of("effects.tsv","intercepts.tsv","effect-statistics.tsv","posterior.nc")) {
            Path data=work.resolve(name); Files.writeString(data,"test output\n");
            if (!hashes.isEmpty()) hashes.append(',');
            hashes.append('"').append(name).append("\":\"").append(FollowupSupport.hash(data)).append('"');
        }
        Path report=work.resolve("run.json");
        Files.writeString(report,"{\"status\":\"completed-with-warnings\",\"warnings\":[\"single chain\"],\"sample_count\":2,"
                +"\"cell_type_count\":2,\"reference_cell_type\":\"A\",\"sampling\":{\"chains\":1},\"outputs_sha256\":{"+hashes+"}}");
        var warnings=new ArrayList<String>();
        SccodaCli.verifyFit(work,new HashMap<>(),warnings);
        assertTrue(warnings.get(0).contains("single chain"));
        Files.writeString(work.resolve("posterior.nc"),"changed");
        assertTrue(assertThrows(IOException.class,()->SccodaCli.verifyFit(work,new HashMap<>(),warnings)).getMessage().contains("posterior.nc"));
        Files.writeString(report,"{}");
        assertThrows(IOException.class,()->SccodaCli.verifyFit(work,new HashMap<>(),warnings));
    }
}
