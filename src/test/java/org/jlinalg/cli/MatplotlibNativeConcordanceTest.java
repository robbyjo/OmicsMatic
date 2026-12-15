/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MatplotlibNativeConcordanceTest {
    @TempDir Path dir;
    final String header="gene\tcosine\tinteraction_p_adj\tbin_p_adj\tage_p_adj\n";

    @Test void stockInclusiveMarkerBoundariesAndPaletteEndpoints() {
        assertEquals(10,MatplotlibNativeConcordance.marker("interaction",0,.001).diameter());
        assertEquals(Math.sqrt(75),MatplotlibNativeConcordance.marker("bin",-1.1,.01).diameter());
        assertEquals(Math.sqrt(50),MatplotlibNativeConcordance.marker("age",-1.3,.05).diameter());
        assertEquals(0,MatplotlibNativeConcordance.marker("age",-1.3,Math.nextUp(.05)).diameter());
        assertEquals(0,MatplotlibNativeConcordance.marker("age",-1.3,Double.NaN).diameter());
        assertEquals("#3b4cc0",MatplotlibNativeFigure.hex(MatplotlibNativeFigure.coolwarm(-1)));
        assertEquals("#dddcdc",MatplotlibNativeFigure.hex(MatplotlibNativeFigure.coolwarm(0)));
        assertEquals("#b40426",MatplotlibNativeFigure.hex(MatplotlibNativeFigure.coolwarm(1)));
    }

    @Test void literalStudyHeadersMissingTestsAndXmlLabels() throws Exception {
        Path f=dir.resolve("summary.tsv");
        Files.writeString(f,"Gene\tCosine Similarity\tInteraction_PR(>F)_corrected\tC(manual_bin_cma_v2)_PR(>F)_corrected\tC(Age_group)_PR(>F)_corrected\n"+
                "A&B\t-1\t0.01\tNA\t1\n");
        var warnings=new ArrayList<String>();
        MatplotlibNativeConcordance.run(Map.of("summary",f.toString(),"markers","all"),dir,new HashMap<>(),warnings);
        var markers=Files.readAllLines(dir.resolve("markers.tsv"));
        assertEquals(4,markers.size());
        assertTrue(markers.get(2).endsWith("NA\t0.0\tmissing"));
        assertTrue(Files.readString(dir.resolve("spatial-concordance.svg")).contains("A&amp;B"));
        assertEquals(1,warnings.size());
    }

    @Test void sampleMeansPrecedeGroupMedianAndZeroFillFollowsCentering() throws Exception {
        Path summary=dir.resolve("summary.tsv"), profile=dir.resolve("profile.tsv");
        Files.writeString(summary,header+"GENE\t0.25\t.1\t.1\t.1\n");
        Files.writeString(profile,"gene\tsample\tgroup\tbin\texpression\n"+
                "GENE\ta\tf\t1\t0\nGENE\ta\tf\t1\t4\nGENE\tb\tf\t1\t8\nGENE\tc\tf\t2\t1\n"+
                "GENE\td\tp\t2\t9\nGENE\td\tp\t3\t1\n");
        var warnings=new ArrayList<String>();
        MatplotlibNativeConcordance.run(Map.of("summary",summary.toString(),"profiles",profile.toString(),
                "group-a","f","group-b","p"),dir,new HashMap<>(),warnings);
        String[] fields=Files.readAllLines(dir.resolve("bars.tsv")).get(1).split("\t");
        assertEquals(-.5,Double.parseDouble(fields[5]),1e-15);
        assertEquals(.25,Double.parseDouble(fields[6]));
        assertTrue(Files.readAllLines(dir.resolve("profiles.tsv")).contains("GENE\tf\t1\t2\t5.0\t2.0\tfalse"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("2 absent profile bins")));
    }

    @Test void rejectInvalidValuesAndDuplicateGenes() throws Exception {
        Path file=dir.resolve("summary.tsv");
        for (String rows:List.of("g\t1.1\t0\t0\t0\n","g\t0\t2\t0\t0\n","g\t0\t0\t0\t0\ng\t1\t0\t0\t0\n")) {
            Files.writeString(file,header+rows);
            assertThrows(java.io.IOException.class,()->MatplotlibNativeConcordance.run(Map.of("summary",file.toString()),dir,new HashMap<>(),new ArrayList<>()));
        }
    }
}
