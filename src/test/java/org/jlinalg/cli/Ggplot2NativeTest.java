/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class Ggplot2NativeTest {
    @TempDir Path root;
    private void data(String s)throws IOException{Files.writeString(root.resolve("input.tsv"),s);}
    private int run(String label,String geom,String... extra)throws IOException{
        var a=new ArrayList<>(List.of("render","--input",root.resolve("input.tsv").toString(),"--geom",geom,"--out",root.resolve(label).toString()));
        a.addAll(List.of(extra));try(var sink=new PrintStream(OutputStream.nullOutputStream())){return Ggplot2Cli.run(a.toArray(String[]::new),sink,sink);}
    }
    private List<Map<String,String>> read(String file)throws IOException{
        var rows=new ArrayList<Map<String,String>>();
        try(var reader=Files.newBufferedReader(root.resolve(file));
            var records=org.apache.commons.csv.CSVFormat.TDF.builder().setHeader().setSkipHeaderRecord(true).get().parse(reader)){
            for(var record:records) rows.add(record.toMap());
        }
        return rows;
    }
    @Test void boxesUseTypeSevenAndPreserveObservationOrderOfOutliers() throws Exception{
        data("g\tv\nA\t100\nA\t0\nA\t1\nA\t2\nA\t3\nA\t4\nA\t-80\nB\t2\nB\t6\n");
        assertEquals(0,run("boxes","boxplot","--x","g","--y","v","--x-levels","B,A"));
        var a=read("boxes/layer.tsv");assertEquals(2,a.size());assertEquals("2.0",a.get(1).get("middle"));assertEquals("0.5",a.get(1).get("lower"));
        assertEquals("3.5",a.get(1).get("upper"));assertEquals("0.0",a.get(1).get("ymin"));assertEquals("4.0",a.get(1).get("ymax"));
        assertEquals(List.of("100.0","-80.0"),read("boxes/outliers.tsv").stream().map(r->r.get("value")).toList());
        assertEquals(960,ImageIO.read(root.resolve("boxes/figure.png").toFile()).getWidth());
    }
    @Test void transformAndScaleLimitsPrecedeStatistics()throws Exception{
        data("g\tv\nA\t1\nA\t4\nA\t16\nA\t64\nA\t256\n");
        assertEquals(0,run("limited","boxplot","--x","g","--y","v","--y-transform","log2","--y-limits","1,64"));
        var a=read("limited/layer.tsv").get(0);assertEquals("3.0",a.get("middle"));assertEquals("4",a.get("n"));
        assertTrue(Files.readString(root.resolve("limited/WARNINGS.md")).contains("1 rows"));
    }
    @Test void pointIntervalsAndFactorTileBoundariesUseDataCoordinates()throws Exception{
        data("gene\tcl\tval\nC\tONE\t0.4\nA\tTWO\t0.2\n");
        assertEquals(0,run("tiles","tile","--x","gene","--x-levels","C,A","--y","cl","--fill","val","--fill-low","white","--fill-high","#447241","--tile-border","white"));
        var first=read("tiles/layer.tsv").get(0);assertEquals("0.5",first.get("xmin"));assertEquals("1.5",first.get("ymax"));assertEquals("0.4",first.get("fill_value"));assertEquals("#447241",first.get("fill"));assertEquals("#FFFFFF",first.get("colour"));
        data("x\ty\txl\txh\tyl\tyh\n1\t3\t0.5\t2\t2.5\t4\n");
        assertEquals(0,run("point","point","--x","x","--y","y","--xmin","xl","--xmax","xh","--ymin","yl","--ymax","yh"));
        assertEquals("0.5",read("point/layer-2.tsv").get(0).get("x"));assertEquals("4.0",read("point/layer-3.tsv").get(0).get("yend"));
    }
    @Test void lineOrderingAndFacetsKeepTiesStable()throws Exception{
        data("x\ty\tg\tp\n2\t5\tB\tb\n1\t8\tA\ta\n2\t2\tB\tb\n0\t4\tB\tb\n");
        assertEquals(0,run("line","line","--x","x","--y","y","--group","g","--facet","p"));
        assertEquals(List.of("2","4","1","3"),read("line/layer.tsv").stream().map(r->r.get("input_row")).toList());
        assertEquals(List.of("a","b"),read("line/panels.tsv").stream().map(r->r.get("facet")).toList());
    }
    @Test void indexedViolinGridVersionAndRankAreExplicit()throws Exception{
        data("g\ty\nA\t1\nA\t3\nB\t2\nB\t5\nB\t8\nB\t19\nC\t6\n");
        for(String release:List.of("4.0.3","3.4.2")) {
            assertEquals(0,run(release,"violin","--x","g","--y","y","--stat-version",release));
            var layer=read(release+"/layer.tsv");assertEquals(release.equals("4.0.3")?1030:1024,layer.size());
            assertEquals(1,layer.stream().mapToDouble(r->Double.parseDouble(r.get("violinwidth"))).max().orElseThrow(),1e-12);
            assertTrue(Files.readString(root.resolve(release+"/WARNINGS.md")).contains("fewer than two"));
            if(release.equals("4.0.3"))assertEquals(.3421307,Double.parseDouble(layer.get(0).get("density")),1e-7);
        }
    }
    @Test void rawLogOnePlusCoordinatesAndSourceUnitTicks()throws Exception{
        data("x\ty\n-0.5\t0\n0\t1\n1\t3\n3\t15\n");
        assertEquals(0,run("raw","point","--x","x","--y","y","--x-transform","log1p","--y-transform","log1p"));
        var layer=read("raw/layer.tsv");
        double[] x={-.5,0,1,3},y={0,1,3,15};
        for(int i=0;i<x.length;i++) {
            assertEquals(Math.log1p(x[i]),Double.parseDouble(layer.get(i).get("x")),1e-14);
            assertEquals(Math.log1p(y[i]),Double.parseDouble(layer.get(i).get("y")),1e-14);
        }
        var axis=new Ggplot2Table.Axis("x","x",List.of("0","100"),Map.of("x-transform","log1p"),false);
        assertEquals(List.of(0d,25d,50d,75d,100d),Ggplot2Figure.tickValues(axis,0,Math.log1p(100)));
        var log2=new Ggplot2Table.Axis("x","x",List.of("1","32"),Map.of("x-transform","log2"),false);
        assertEquals(List.of(1d,2d,4d,8d,16d,32d),Ggplot2Figure.tickValues(log2,0,5));
        var reverse=new Ggplot2Table.Axis("x","x",List.of("0","10"),Map.of("x-transform","reverse"),false);
        assertEquals(List.of(0d,2.5,5d,7.5,10d),Ggplot2Figure.tickValues(reverse,-10,0));
        for(String invalid:List.of("-1","-2")) {
            data("x\ty\n"+invalid+"\t4\n");
            assertEquals(2,run("invalid"+invalid,"point","--x","x","--y","y","--x-transform","log1p"));
            assertFalse(Files.exists(root.resolve("invalid"+invalid+"/figure.png")));
        }
    }
    @Test void numericGroupAndFacetOrderUsesNumericValues()throws Exception{
        data("x\ty\tg\tf\n1\t3\t10\t10\n1\t2\t2\t2\n2\t4\t2.0\t2\n");
        assertEquals(0,run("grouped","point","--x","x","--y","y","--group","g","--facet","f"));
        assertEquals(List.of("2","1","1"),read("grouped/layer.tsv").stream().map(r->r.get("group")).toList());
        assertEquals(List.of("2","10"),read("grouped/panels.tsv").stream().map(r->r.get("facet")).toList());
        assertEquals(0,run("ordered","point","--x","x","--y","y","--group","g","--facet","f","--facet-levels","10,2"));
        assertEquals(List.of("10","2"),read("ordered/panels.tsv").stream().map(r->r.get("facet")).toList());
    }
    @Test void missingOrInvalidInputsHaveActionableStatuses()throws Exception{
        assertEquals(3,run("missing","boxplot","--x","x","--y","y"));data("g\ty\nA\t1\nA\t2\n");
        assertEquals(2,run("bad","boxplot","--x","g","--y","y","--x-levels","Z"));assertFalse(Files.exists(root.resolve("bad/figure.png")));
        assertEquals(2,run("unsupported","density2d","--x","g","--y","y"));
    }

    @Test void weightedProportionsExportTotalPointsAndPaletteInAppearanceOrder()throws Exception{
        data("cell\tk\tn\nZ\t1\t2\nZ\t2\t6\nA\t1\t3\nA\t1\t1\n");
        assertEquals(0,run("bars","bar","--x","cell","--weight","n","--x-order","appearance",
                "--fill","k","--fill-levels","1,2","--fill-values","#ADD8E6,#68838B","--position","fill",
                "--total-points","true","--total-headroom","1.25","--total-breaks","0,5,10","--bar-labels","true"));
        var points=read("bars/layer-2.tsv");
        assertEquals(List.of("Z","A"),points.stream().map(p->p.get("x_level")).toList());
        assertEquals(List.of("0.8","0.4"),points.stream().map(p->p.get("y")).toList());
        var bars=read("bars/bars.tsv");
        assertEquals(3,bars.size());
        assertEquals("2",bars.get(2).get("bar_rows"));
        assertEquals("NA",bars.get(2).get("input_row"));
        assertEquals("4.0",read("bars/layer.tsv").get(2).get("count"));
        var image=ImageIO.read(root.resolve("bars/figure.png").toFile());
        int[] pixels=image.getRGB(0,0,image.getWidth(),image.getHeight(),null,0,image.getWidth());
        for(int rgb:new int[]{0xADD8E6,0x68838B,0xEE0000})
            assertTrue(Arrays.stream(pixels).filter(v->(v&0xffffff)==rgb).count()>10);
    }
    @Test void perPanelTotalsShareASingleScale()throws Exception{
        data("x\tn\tp\nA\t3\tB\nA\t1\tA\nA\t2\tB\n");
        assertEquals(0,run("panel","col","--x","x","--y","n","--facet","p","--position","fill","--total-points","true"));
        var totals=read("panel/layer-2.tsv");
        assertEquals(List.of("1.0","5.0"),totals.stream().map(p->p.get("total")).toList());
        assertTrue(totals.stream().allMatch(p->p.get("multiplier").equals("5.5")));
        assertEquals("2",read("panel/bars.tsv").get(0).get("input_row"));
    }
    @Test void invalidBarRequestsLeaveNoPartialOutput()throws Exception{
        data("x\tn\nB\t-1\nA\t2\n");
        assertEquals(2,run("neg","col","--x","x","--y","n","--position","fill","--total-points","true"));
        assertEquals(2,run("opt","bar","--x","x","--total-label","Total"));
        assertEquals(2,run("order","bar","--x","x","--x-order","appearance","--x-levels","A,B"));
        assertEquals(2,run("ticks","bar","--x","x","--position","fill","--total-points","true","--total-breaks","1,0"));
        assertEquals(2,run("y","bar","--x","x","--y","n"));
        assertEquals(2,run("other","point","--x","x","--y","n","--position","stack"));
        data("x\tn\nZ\tInfinity\n");
        assertEquals(2,run("weight","bar","--x","x","--weight","n"));
        for(String name:List.of("neg","opt","order","ticks","y","other","weight")){
            assertTrue(Files.readString(root.resolve(name).resolve("WARNINGS.md")).contains("FAIL2"),name);
            for(String path:List.of("bars.tsv","layer.tsv","layer-2.tsv","figure.png"))
                assertFalse(Files.exists(root.resolve(name).resolve(path)),name);
        }
    }
}
