/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.apache.commons.csv.CSVFormat;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import javax.imageio.ImageIO;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class HaploviewPlotTest {
    @TempDir Path tmp;
    private static final String HEADER="L1\tL2\tD'\tLOD\tr^2\tCIlow\tCIhi\tDist\tT-int\n";

    private Path write(String name,String data) throws Exception {
        return Files.writeString(tmp.resolve(name),data);
    }

    private int run(String directory,Path ld,Path info,String... opts) {
        var args=new ArrayList<>(List.of("plot","--ld",ld.toString(),"--info",info.toString(),"--out",tmp.resolve(directory).toString()));
        args.addAll(List.of(opts));
        return HaploviewCli.run(args.toArray(String[]::new),System.out,System.err);
    }

    private List<Map<String,String>> read(String path) throws Exception {
        try(var in=Files.newBufferedReader(tmp.resolve(path));var t=CSVFormat.TDF.builder()
                .setHeader().setSkipHeaderRecord(true).get().parse(in)) {
            return t.getRecords().stream().map(r->r.toMap()).toList();
        }
    }

    @Test void originalColorAndTextEncodingsAreIndependent() throws Exception {
        Path markers=write("m.info","rs1 100\nrs2 105\nrs3 201\n");
        Path ld=write("p.LD",HEADER+"rs2\trs1\t1\t2\t0.299\t0\t1\t5\t-\n"
                +"rs1\trs3\t0.5\t2.01\t1\t0\t1\t101\t-\n"+"rs2\trs3\t0.49\t4\t0\t0\t1\t96\t-\n");
        assertEquals(0,run("map",ld,markers,"--color","standard","--values","rsq","--format","both","--highlight","rs2"));
        var t=read("map/map-cells.tsv");
        assertEquals(List.of("#C0C0F0","#FFDFDF","#FFE0E0"),t.stream().map(r->r.get("fill")).toList());
        assertEquals(List.of("29","","0"),t.stream().map(r->r.get("label")).toList());
        assertEquals("rs1",t.get(0).get("L1"));
        var points=read("map/map-markers.tsv");
        assertEquals(List.of("false","true","false"),points.stream().map(r->r.get("highlighted")).toList());
        assertTrue(Integer.parseInt(points.get(1).get("track_x"))<Integer.parseInt(points.get(1).get("marker_x")));
        var image=ImageIO.read(tmp.resolve("map/map.png").toFile());
        for(var r:t) assertEquals(Integer.decode(r.get("fill")).intValue(),image.getRGB(Integer.parseInt(r.get("center_x")),Integer.parseInt(r.get("center_y"))-14)&0xffffff);
        assertTrue(Files.readString(tmp.resolve("map/map.svg")).contains("<svg"));
    }

    @Test void sparsePairsKeepMarkerOrderMissingValuesAndOriginalBlockNumbers() throws Exception {
        Path info=write("markers.tsv","marker\tchrom\tpos\tincluded\nA\t1\t1\ttrue\nB\t1\t5\tfalse\nC\t1\t10\ttrue\nD\t1\t11\ttrue\n");
        Path ld=write("x.LD",HEADER+"A\tC\t0.7\t1\t.\t0\t1\t9\t-\n");
        Path block=write("x.GABRIEL","BLOCK 1.  MARKERS: 1 3\n11 (0.5)\n");
        assertEquals(0,run("s",ld,info,"--color","rsq","--blocks",block.toString()));
        assertEquals(List.of("1","3","4"),read("s/map-markers.tsv").stream().map(r->r.get("ordinal")).toList());
        assertEquals(".",read("s/map-cells.tsv").get(0).get("fill"));
        assertTrue(Files.readString(tmp.resolve("s/WARNINGS.md")).contains("2 pair(s) absent"));
        assertTrue(Files.readString(tmp.resolve("s/WARNINGS.md")).contains("1 row(s)"));
    }

    @Test void markerAnnotationsAndShortZoomAreExplicit() throws Exception {
        Path info=write("test.info","A 10 focal\nB 10\n");
        Path ld=write("test.LD",HEADER+"A\tB\t0.99\t2\t0.4\t0\t1\t0\t-\n");
        assertEquals(0,run("out",ld,info,"--zoom","small","--color","standard"));
        var r=read("out/map-cells.tsv").get(0);
        assertEquals("#FFFFFF",r.get("fill"));assertEquals("",r.get("label"));
        assertEquals("true",read("out/map-markers.tsv").get(0).get("highlighted"));
        assertTrue(Files.readString(tmp.resolve("out/WARNINGS.md")).contains("positions coincide"));
    }

    @Test void invalidPanelsAndDuplicateOrMismatchedPairsFailAtomically() throws Exception {
        Path info=write("m.info","A 1\nB 2\n");
        String one="A\tB\t1\t2\t1\t0\t1\t1\t-\n";
        Path ld=write("repeated.LD",HEADER+one+one);
        assertEquals(2,run("dup",ld,info));
        assertFalse(Files.exists(tmp.resolve("dup/map.svg")));
        assertTrue(Files.readString(tmp.resolve("dup/WARNINGS.md")).contains("Duplicate LD pair"));
        Path wrong=write("wrong.LD",HEADER+one.replace("\t1\t-\n","\t9\t-\n"));
        assertEquals(2,run("dist",wrong,info));
        assertEquals(3,run("skip",tmp.resolve("absent.LD"),info));
        Path valid=write("ok.LD",HEADER+one);
        assertEquals(2,run("bad-highlight",valid,info,"--highlight","other"));
    }
}
