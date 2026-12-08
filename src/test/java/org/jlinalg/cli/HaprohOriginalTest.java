/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class HaprohOriginalTest {
    @TempDir Path dir;
    final ByteArrayOutputStream output=new ByteArrayOutputStream();

    int run(String... args) {
        try(var stream=new PrintStream(output)) { return HaprohOriginal.run(args,stream,stream); }
    }

    @Test void bundledVerifierAndVersionArePresent() throws Exception {
        assertEquals(0,run("--version"));
        assertTrue(output.toString().contains("0.70"));
        assertEquals(0,run("--help"));
        assertTrue(output.toString().contains("GTbinary"));
        for(String file:List.of("call_original.py","source-files.json","LICENSE"))
            try(var in=HaprohOriginal.class.getResourceAsStream("/org/jlinalg/omics/haproh/"+file)) {
                assertNotNull(in);
                assertTrue(in.readAllBytes().length>100);
            }
    }

    @Test void invalidAutosomesAndUnsafeSampleIdAreActionableFailures() throws IOException {
        assertEquals(2,run("--iid","person","--chroms","22,22","--out",dir.resolve("duplicates").toString()));
        assertTrue(Files.readString(dir.resolve("duplicates/WARNINGS.md")).contains("distinct autosomes"));
        assertEquals(2,run("--iid","../person","--out",dir.resolve("name").toString()));
        assertTrue(Files.readString(dir.resolve("name/WARNINGS.md")).contains("sample ID"));
        assertEquals(2,run("--iid","person","--error-rate","1.2","--out",dir.resolve("rate").toString()));
    }

    @Test void missingInputsRetainWarningAndNoScientificProducts() throws IOException {
        String target=dir.resolve("samples").toString();
        assertEquals(3,run("--iid","I1178","--target",target,"--meta",dir.resolve("absent.tsv").toString(),
                "--reference",dir.resolve("chr").toString(),"--chroms","20","--out",dir.resolve("missing").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("absent.tsv"));
        assertFalse(Files.exists(dir.resolve("missing/I1178_roh_full.csv")));
    }

    @Test void missingRuntimeReturnsPrivateInstallationInstructions() throws IOException {
        Path target=dir.resolve("samples"), meta=Files.writeString(dir.resolve("meta.tsv"),"metadata");
        for(String ext:List.of(".geno",".snp",".ind")) Files.writeString(Path.of(target+ext),ext);
        Path reference=Files.writeString(dir.resolve("chr20.hdf5"),"reference");
        Path out=dir.resolve("skipped");
        assertEquals(3,run("--iid","I1178","--target",target.toString(),"--meta",meta.toString(),
                "--reference",reference.toString(),"--chroms","20","--out",out.toString(),
                "--lowmem","true","--seed","0","--python",dir.resolve("missing-python").toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install_runtime.sh"));
        assertFalse(Files.exists(out.resolve(".runtime")));
        assertEquals("reference",Files.readString(reference));
    }
}
