/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MendelianRandomizationOriginalTest {
    @TempDir Path root;
    final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    int run(String op,String...args){try(var out=new PrintStream(messages)){return MendelianRandomizationOriginal.run(op,args,out,out);}}
    private Path input() throws IOException {
        Path f=root.resolve("assoc.tsv");
        Files.writeString(f,"variant_id\tbeta_exposure\tse_exposure\tbeta_outcome\tse_outcome\nv1\t0.2\t0.03\t0.04\t0.02\n");
        return f;
    }
    @Test void namesSupportedModelsAndLabeledLd() {
        assertEquals(0,run("ivw-original","--help"));
        assertTrue(messages.toString().contains("mvlasso-original"));
        assertTrue(messages.toString().contains("signed effect-allele"));
    }
    @Test void validatesDistributionAndResamplingOptions() {
        assertThrows(IllegalArgumentException.class,()->MendelianRandomizationOriginal.validate(Map.of("input","x","alpha","1")));
        assertThrows(IllegalArgumentException.class,()->MendelianRandomizationOriginal.validate(Map.of("input","x","weighting","unknown")));
        assertThrows(IllegalArgumentException.class,()->MendelianRandomizationOriginal.validate(Map.of("input","x","model","automatic")));
        assertThrows(IllegalArgumentException.class,()->MendelianRandomizationOriginal.validate(Map.of("input","x","lambda","0")));
        assertThrows(IllegalArgumentException.class,()->MendelianRandomizationOriginal.validate(Map.of("input","x","iterations","0")));
    }
    @Test void rejectsLDForMedianAndLasso() throws Exception {
        assertEquals(2,run("median-original","--input",input().toString(),"--ld","unused","--out",root.resolve("m").toString()));
        assertEquals(2,run("mvlasso-original","--ld","unused","--out",root.resolve("l").toString()));
    }
    @Test void missingPrivateRuntimeSkipsWithoutReturningAResult() throws Exception {
        Path out=root.resolve("skip");
        assertEquals(3,run("ivw-original","--input",input().toString(),"--library",root.resolve("no-lib").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_original.py"));
        assertFalse(Files.exists(out.resolve("estimates.tsv")));
    }
    @Test void rejectsMalformedDataAndPreservesExistingResultDirectory() throws Exception {
        Path f=root.resolve("duplicate.tsv");
        Files.writeString(f,"variant_id\tbeta_exposure\tse_exposure\tbeta_outcome\tse_outcome\nv\t1\t1\t1\t1\nv\t2\t1\t1\t1\n");
        Path fail=root.resolve("fail");
        assertEquals(2,run("ivw-original","--input",f.toString(),"--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("original-fit.rds")));
        Path marker=fail.resolve("untouched");Files.writeString(marker,"previous");
        assertEquals(2,run("ivw-original","--input",f.toString(),"--out",fail.toString()));
        assertEquals("previous",Files.readString(marker));
    }
}
