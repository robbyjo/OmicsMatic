/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FinemapCliTest {
    @TempDir Path root;
    private Path write(String name,String content) throws IOException {
        return Files.writeString(root.resolve(name),content);
    }
    @Test void consensusUsesVariantIdsAndStrictThreshold() throws Exception {
        var finemap=new LinkedHashMap<String,Double>();
        finemap.put("rs1",0.99); finemap.put("rs2",0.97); finemap.put("rs3",0.98);
        Path out=root.resolve("consensus");
        int absent=FinemapTables.consensus(write("susie","rsid\tpip\n1\trs2\t0.91\n2\trs1\t0.9\n"),finemap,out);
        assertEquals(1,absent);
        assertEquals(List.of("rsid\tfinemap_pip\tsusie_pip\tminimum_pip\tabove_0.9",
                "rs1\t0.99\t0.9\t0.9\tfalse","rs2\t0.97\t0.91\t0.91\ttrue","rs3\t0.98\tNA\tNA\tNA"),Files.readAllLines(out));
        assertThrows(IOException.class,()->FinemapTables.consensus(write("bad","rsid pip\nrs4 0.95\n"),finemap,out));
    }
    @Test void adjustedLdRetainsItsDiagonalAndChecksSymmetry() throws Exception {
        Path matrix=write("matrix",".88 -.24\n-.24 .77\n");
        FinemapTables.denseLd(matrix,2,true);
        assertThrows(IOException.class,()->FinemapTables.denseLd(matrix,2,false));
        assertThrows(IOException.class,()->FinemapTables.denseLd(write("broken","1 -.24\n.24 1\n"),2,false));
    }
    @Test void marginalsAreMatchedOnBothAllelesAndEveryInputId() throws Exception {
        var z=FinemapTables.variants(write("z","rsid chromosome position allele1 allele2 maf beta se\nv 1 2 G A .3 -.1 .02\n"),true);
        String header="index rsid chromosome position allele1 allele2 prob\n";
        assertEquals(Map.of("v",0.8),FinemapTables.marginal(write("snp",header+"1 v 1 2 G A .8\n"),z));
        assertThrows(IOException.class,()->FinemapTables.marginal(write("wrong",header+"1 v 1 2 A G .8\n"),z));
        assertThrows(IOException.class,()->FinemapTables.marginal(write("empty",header),z));
    }
    @Test void unavailableRuntimePublishesActionAndSkips() throws Exception {
        Path out=root.resolve("skip");
        assertEquals(3,FinemapCli.run(new String[]{"--profile","ukb","--samples","1200","--z","z","--bcor","ld",
                "--executable",root.resolve("absent").toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("install.py"));
        assertFalse(Files.exists(out.resolve("results")));
    }
}
