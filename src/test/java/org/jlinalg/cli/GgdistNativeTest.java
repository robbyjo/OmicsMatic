/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GgdistNativeTest {
    @TempDir Path temp;
    @Test void logCoordinatesAndInverseLimitsRetainOriginalGroupLabels() throws Exception {
        Path input=temp.resolve("v.csv.gz");
        try (var gz=new GZIPOutputStream(Files.newOutputStream(input))) {
            gz.write("model,raw\n\"A,B\",1\n\"A,B\",10000\n\"A,B\",NA\nx,10\n".getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        var dir=Files.createDirectory(temp.resolve("out"));
        var warnings=new ArrayList<String>();
        GgdistNative.run("pointinterval",Map.of("input",input.toString(),"value","raw","group","model","lower","10",
                "upper","1000","scale","log10","widths","0.5"),dir,new HashMap<>(),warnings);
        assertEquals(List.of("group\twidth\tmedian\tlower\tupper","A,B\t0.5\t2.0\t1.5\t2.5","x\t0.5\t1.0\t1.0\t1.0"),
                Files.readAllLines(dir.resolve("intervals.tsv")));
        assertTrue(Files.readString(dir.resolve("intervals-data-scale.tsv")).contains("A,B\t0.5\t100.0\t"));
        assertEquals(1,warnings.size()); assertFalse(Files.exists(dir.resolve("slab.tsv")));
    }
    @Test void clippingAndCensoringAreDistinctAndInclusive() throws Exception {
        Path file=Files.writeString(temp.resolve("v.tsv"),"value\n1\n5\n10\n15\n21\n25\n");
        var dir=Files.createDirectory(temp.resolve("plots"));
        var opts=Map.of("input",file.toString(),"lower","5","limit-upper","21","limit-lower","5","widths","1");
        var warnings=new ArrayList<String>();
        GgdistNative.run("eye",opts,dir,new HashMap<>(),warnings);
        assertTrue(Files.readString(dir.resolve("intervals.tsv")).contains("all\t1.0\t10.0\t5.0\t21.0"));
        assertEquals(502,Files.readAllLines(dir.resolve("slab.tsv")).size());
        assertEquals(1,warnings.size());
    }
    @Test void defaultHistogramWithConstantMeasurementPreservesInfiniteMass() throws Exception {
        Path file=Files.writeString(temp.resolve("v.tsv"),"value\n7\n7\n");
        Path dir=Files.createDirectory(temp.resolve("hist"));
        GgdistNative.run("slabinterval",Map.of("input",file.toString()),dir,new HashMap<>(),new ArrayList<>());
        assertEquals(List.of("group\tx\tpdf\tcdf","all\t7.0\t0.0\t0.0","all\t7.0\tInf\t1.0","all\t7.0\t0.0\t1.0"),Files.readAllLines(dir.resolve("slab.tsv")));
    }
    @Test void swarmCensorsPositionsAndPreservesObservationColors() throws Exception {
        Path file=Files.writeString(temp.resolve("dots.tsv"),"value\tpaint\n1\t#123456\n2\t#24aBC0\n10\t#000000\n");
        Path out=Files.createDirectory(temp.resolve("dots"));
        var warnings=new ArrayList<String>();
        GgdistDots.run(Map.of("input",file.toString(),"color","paint","limit-upper","2","bin-width-npc","0.05",
                "axis-min","0","axis-max","3"),out,new HashMap<>(),warnings);
        var result=Files.readString(out.resolve("dots.tsv"));
        assertTrue(result.contains("#123456") && result.contains("#24aBC0"));
        assertFalse(result.contains("#000000")); assertEquals(1,warnings.size());
    }

    @Test void invalidBoundsAndNonNumericValuesProduceActionableFailure() throws Exception {
        Path file=Files.writeString(temp.resolve("v.tsv"),"value\nbanana\n");
        Path out=temp.resolve("bad");
        assertEquals(2,GgdistCli.run(new String[]{"eye","--input",file.toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("data row 1"));
        assertFalse(Files.exists(out.resolve("intervals.tsv")));
        assertThrows(IllegalArgumentException.class,()->GgdistData.Transform.parse(Map.of("limit-lower","2","limit-upper","1")));
    }
}
