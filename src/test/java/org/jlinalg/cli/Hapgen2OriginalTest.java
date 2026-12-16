/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Hapgen2OriginalTest {
    @TempDir Path root;
    private Path file(String name,String text) throws IOException {
        return Files.writeString(root.resolve(name),text);
    }

    @Test void combinedHelpAndMissingExecutableAreActionable() throws Exception {
        Path output=root.resolve("output"); var bytes=new ByteArrayOutputStream();
        try (var text=new PrintStream(bytes)) {
            assertEquals(0,Hapgen2Original.run(new String[]{"--help"},text,text));
            assertTrue(bytes.toString().contains("simulate-original --haps"));
            assertTrue(bytes.toString().contains("traits"));
            assertEquals(3,Hapgen2Original.run(new String[]{"simulate-original","--exe",root.resolve("absent").toString(),"--out",output.toString()},text,text));
            assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("HAPGEN2_BINARY"));
            assertFalse(Files.exists(output.resolve("result.controls.gen")));
            assertEquals(2,Hapgen2Original.run(new String[]{"invalid"},text,text));
        }
    }

    @Test void acceptsOrderedPanelAndInclusiveRegion() throws Exception {
        Path leg=file("legend","id position a0 a1\nrs1 10 A C\nrs2 20 A G\nrs3 30 C T\n");
        Path haps=file("haps","0 0 1 0\n1 0 1 0\n1 1 0 1\n");
        Path map=file("map","position rate cm\n10 2 0\n30 0 0.04\n");
        var ref=Hapgen2Tables.reference(haps,leg,map,20,30,Set.of(20));
        assertEquals(3,ref.get("legend_markers"));
        assertEquals(2,ref.get("interval_markers"));
        assertEquals(4,ref.get("reference_haplotypes"));
        assertEquals(1,Hapgen2Tables.tags(file("tags","10\n30\n"),leg,20,30));
        assertThrows(IOException.class,()->Hapgen2Tables.tags(file("other","17\n"),leg,20,30));
    }

    @Test void detectsInconsistentHaplotypesAndMonomorphicOrMissingRisk() throws Exception {
        Path leg=file("legend","id pos a0 a1\nrs1 10 A C\nrs2 30 A T\n");
        Path haps=file("haps","0 0 0 0\n0 1 0 1\n");
        Path map=file("map","pos rate cm\n10 2 0\n30 0 0.00004\n");
        assertThrows(IOException.class,()->Hapgen2Tables.reference(haps,leg,map,0,30,Set.of(10)));
        assertThrows(IOException.class,()->Hapgen2Tables.reference(haps,leg,map,0,30,Set.of(21)));
        Files.writeString(haps,"0 1 0 1\n00 1\n");
        assertThrows(IOException.class,()->Hapgen2Tables.reference(haps,leg,map,0,30,Set.of(30)));
        Files.writeString(haps,"0 1 0 1\n");
        assertThrows(IOException.class,()->Hapgen2Tables.reference(haps,leg,map,0,30,Set.of(10)));
    }

    @Test void noSelectedVariantsReturnsSkipAndDescendingMapFails() throws Exception {
        Path leg=file("legend","id pos a0 a1\nrs1 10 A C\nrs2 30 A T\n");
        Path haps=file("haps","0 0 1 0\n0 1 0 1\n");
        Path map=file("map","pos rate cm\n10 2 1\n30 0 0\n");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->Hapgen2Tables.reference(haps,leg,map,31,40,Set.of()));
        assertThrows(IOException.class,()->Hapgen2Tables.reference(haps,leg,map,0,30,Set.of(10)));
    }

    @Test void acceptsEntireFourColumnIgsrMapIncludingBothFilterIndicators() throws Exception {
        Path legend=file("legend","id pos a0 a1\nrs1 10 A C\nrs2 30 A T\n");
        Path haps=file("haps","1 0 1 0\n0 1 0 1\n");
        Path map=file("map","Position(bp)\tRate(cM/Mb)\tMap(cM)\tFiltered\n 9 2 0 1\n20 1 .01 0\n 40 0 .02 1\n");
        var result=Hapgen2Tables.reference(haps,legend,map,0,30,Set.of(10));
        assertEquals(3,result.get("map_knots"));
        assertEquals(4,result.get("map_columns"));
        Files.writeString(map,"position rate cm Filtered\n10 2 0 9\n30 0 .02 0\n");
        assertThrows(IOException.class,()->Hapgen2Tables.reference(haps,legend,map,0,30,Set.of(10)));
    }

    @Test void validatesZeroCaseGenotypeRowsAndRefusesIncompleteProduct() throws Exception {
        file("result.controls.sample","ID_1 ID_2 missing pheno\n0 0 0 B\nsample1 sample1 0 0\n");
        file("result.cases.sample","ID_1 ID_2 missing pheno\n0 0 0 B\n");
        file("result.controls.gen","snp_0 rs1 10 A C 1 0 0\n");
        file("result.cases.gen","snp_0 rs1 10 A C\n");
        Hapgen2Tables.outputs(root,"",true,false,1,1,0,-1);
        Files.delete(root.resolve("result.controls.gen"));
        Exception e=assertThrows(IOException.class,()->Hapgen2Tables.outputs(root,"",true,false,1,1,0,-1));
        assertTrue(e.getMessage().contains("Missing original scientific product"));
    }
}
