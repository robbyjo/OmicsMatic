/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PescaCliTest {
    @TempDir Path dir;

    private Map<String,String> inputs() throws Exception {
        var opts = new HashMap<>(Map.of("sigmasq1","1","sigmasq2","3","totnsnp","20"));
        for (String key : PescaCli.LISTS) {
            String name = key+" data.txt";
            Files.writeString(dir.resolve(name),key.startsWith("z") ? "SNP BP A2 A1 Z N\nrs1 12 T A -1 200\nrs2 16 G C 2.5 200\n" : "1 -.5\n-.5 1\n");
            Path list = dir.resolve(key+".list");
            Files.writeString(list,name+"\n");
            opts.put(key,list.toString());
        }
        return opts;
    }

    int run(Map<String,String> opts) {
        var args = new ArrayList<>(List.of("posterior-original","--out",dir.resolve("output").toString()));
        opts.forEach((k,v) -> args.addAll(List.of("--"+k,v)));
        try (var sink = new PrintStream(new ByteArrayOutputStream())) {
            return PescaCli.run(args.toArray(String[]::new),sink,sink);
        }
    }

    @Test void orderedListsWithSpacesAndDistinctAlleleCodes() throws Exception {
        Map<String,String> opts = inputs();
        Files.writeString(dir.resolve("zscore2 data.txt"),"SNP BP A0 A1 Z\nrs1 12 A T 1\nrs2 16 C G -2.5\n");
        assertEquals(2,PescaLoci.load(opts).sites());
    }

    @Test void mismatchedMarkerOrderAndNonfiniteLdFail() throws Exception {
        Map<String,String> opts = inputs();
        Files.writeString(dir.resolve("zscore2 data.txt"),"SNP BP A0 A1 Z\nrs2 16 C G -2.5\nrs1 12 A T 1\n");
        assertEquals(2,run(opts));
        assertTrue(Files.readString(dir.resolve("output/WARNINGS.md")).contains("order differs"));
        Files.writeString(dir.resolve("ld1 data.txt"),"1 NaN\n-.5 1\n");
        Files.copy(dir.resolve("zscore1 data.txt"),dir.resolve("zscore2 data.txt"),java.nio.file.StandardCopyOption.REPLACE_EXISTING);
        assertThrows(java.io.IOException.class,()->PescaLoci.load(opts));
    }

    @Test void editionAndPriorFamiliesAreExplicit() throws Exception {
        Map<String,String> opts = inputs();
        for (String key : List.of("p00","p01","p10","p11")) opts.put(key,".25");
        assertThrows(java.io.IOException.class,()->PescaCli.parameters(false,PescaCli.OLD,opts));
        assertTrue(PescaCli.parameters(false,PescaCli.NEW,opts).contains("--p01"));
        opts.put("f00","0");
        assertThrows(java.io.IOException.class,()->PescaCli.parameters(false,PescaCli.NEW,opts));
        for (String key : List.of("p00","p01","p10","p11")) opts.remove(key);
        opts.putAll(Map.of("f01","-1","f10","-2","f11","3"));
        assertTrue(PescaCli.parameters(false,PescaCli.NEW,opts).contains("mvb"));
        assertFalse(PescaCli.parameters(false,PescaCli.OLD,opts).contains("--dist"));
    }

    @Test void missingPrerequisiteSkipsWithoutScientificOutput() throws Exception {
        Map<String,String> opts = inputs();
        opts.put("exe",dir.resolve("no-pesca-here").toString());
        assertEquals(3,run(opts));
        assertTrue(Files.readString(dir.resolve("output/WARNINGS.md")).contains("pesca_original_install.py"));
        assertFalse(Files.exists(dir.resolve("output/result.txt")));
    }

    @Test void checkedOutputRejectsTruncationAndInvalidProbabilities() throws Exception {
        var inputs = new PescaLoci(Map.of(),1,1);
        Path output = dir.resolve("result.txt");
        String header = "SNP\tBP\tA0_GWAS1\tA1_GWAS1\tZ_GWAS1\tA0_GWAS2\tA1_GWAS2\tZ_GWAS2\tP_GWAS1_ONLY\tP_GWAS2_ONLY\tP_BOTH\n";
        Files.writeString(output,header);
        assertThrows(java.io.IOException.class,()->inputs.verifyOutput(dir,false,Map.of()));
        Files.writeString(output,header+"rs1 1 A T 1 T A -1 .5 .2 .6\n");
        assertThrows(java.io.IOException.class,()->inputs.verifyOutput(dir,false,Map.of()));
    }
}
