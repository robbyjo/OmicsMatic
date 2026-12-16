/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class VerifyBamIdOriginalTest {
    @TempDir Path temp;
    final ByteArrayOutputStream buffer=new ByteArrayOutputStream();
    final PrintStream sink=new PrintStream(buffer);

    int run(String... args) { return VerifyBamIdCli.run(args,sink,sink); }

    @Test void routesIdentifyEditionsAndBothModes() {
        assertEquals(0,run("--help"));
        String help=buffer.toString();
        for (String field:new String[]{"1.1.1","1.1.3","FREEMIX","site|self|best","depthSM.tsv","--min-af"})
            assertTrue(help.contains(field),field);
        assertEquals(2,run("verify2"));
    }

    @Test void refusesIncompatibleEditionAndScientificOptions() throws Exception {
        for (String[] pair:new String[][]{{"--runtime-version","2.0.0"},{"--mode","chip"},{"--min-af","1.1"},
                {"--ignore-rg","maybe"},{"--min-baseq","94"}}) {
            Path out=temp.resolve(pair[0].substring(2));
            assertEquals(2,run("estimate-original",pair[0],pair[1],"--out",out.toString()));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("FAIL2"));
            assertFalse(Files.exists(out.resolve("selfSM.tsv")));
        }
    }

    @Test void checksMissingBamIndexAndBinaryInOrder() throws Exception {
        Path bam=temp.resolve("reads.bam"), vcf=Files.createFile(temp.resolve("sites.vcf"));
        for (String name:new String[]{"bam","index","runtime"}) {
            if (name.equals("index")) Files.createFile(bam);
            if (name.equals("runtime")) Files.createFile(temp.resolve("reads.bai"));
            Path out=temp.resolve(name);
            assertEquals(3,run("estimate-original","--bam",bam.toString(),"--vcf",vcf.toString(),
                    "--executable",temp.resolve("not-installed").toString(),"--out",out.toString()));
            String text=Files.readString(out.resolve("WARNINGS.md"));
            assertTrue(text.contains("SKIP3"));
            assertTrue(text.contains(switch(name) {
                case "bam" -> "Missing --bam";
                case "index" -> "samtools index";
                default -> "verifybamid_original_install.py";
            }));
        }
    }

    @Test void release111RequiresAnAdjacentIndex() throws Exception {
        Path out=temp.resolve("old-index");
        assertEquals(2,run("estimate-original","--runtime-version","1.1.1","--bai","custom.bai","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("adjacent"));
    }

    @Test void rejectsTwoFrequencyThresholdsAndProtectsOldOutput() throws Exception {
        Path out=temp.resolve("output");
        assertEquals(2,run("estimate-original","--min-af","0.1","--min-maf","0.2","--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Supply one"));
        assertEquals(2,run("estimate-original","--out",out.toString()));
        assertFalse(Files.exists(out.resolve("selfSM.tsv")));
    }
}
