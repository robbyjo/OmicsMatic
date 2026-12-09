/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LdHeatmapNativeTest {
    @TempDir Path root;
    Path file(String name,String data) throws Exception {return Files.writeString(root.resolve(name),data);}
    int run(String output, String... args) {
        var cmd=new ArrayList<>(Arrays.asList(args));
        cmd.add("--out"); cmd.add(root.resolve(output).toString());
        return LdHeatmapCli.run(cmd.toArray(String[]::new),System.out,System.err);
    }
    @Test void suppliedUpperTriangleAndMapKeepOrderAndLabels() throws Exception {
        var matrix=file("matrix.csv",",\"v,a\",b,c\n\"v,a\",1,0.25,\nb,0.95,1,0.5\nc,0.88,0.3,1\n");
        var pos=file("pos.tsv","marker\tposition\nv,a\t200\nb\t100\nc\t900\n");
        assertEquals(0,run("plot","plot","--matrix",matrix.toString(),"--positions",pos.toString()));
        assertEquals("marker\tv,a\tb\tc\nv,a\tNA\t0.25\tNA\nb\tNA\tNA\t0.5\nc\tNA\tNA\tNA\n",Files.readString(root.resolve("plot/ld.tsv")));
        var pairs=Files.readAllLines(root.resolve("plot/pairs.tsv"));
        assertEquals("v,a\tb\t0.25\t15\t\"#CBCBCB\"\tNA",pairs.get(1));
        assertEquals("v,a\tc\tNA\tNA\tNA\tNA",pairs.get(2));
        var svg=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(root.resolve("plot/heatmap.svg").toFile());
        assertEquals(23,svg.getElementsByTagName("rect").getLength());
        assertEquals("none",svg.getElementsByTagName("rect").item(1).getAttributes().getNamedItem("fill").getNodeValue());
        assertTrue(svg.getDocumentElement().getTextContent().contains("Physical map"));
        assertTrue(Files.readString(root.resolve("plot/WARNINGS.md")).contains("missing"));
    }
    @Test void flippedSvgUsesSuppliedPaletteAndPhysicalMap() throws Exception {
        var p=file("region.csv",",a,b,c\na,1,0,1\nb,0,1,0.5\nc,1,0.5,1\n");
        var colors=file("colors.txt","#a50026\n#ffffbf\n");
        var pos=file("region.tsv","marker\tposition\na\t100\nb\t1750\nc\t3200\n");
        assertEquals(0,run("flip","plot","--matrix",p.toString(),"--positions",pos.toString(),
                          "--colors",colors.toString(),"--flip","true"));
        var svg=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(root.resolve("flip/heatmap.svg").toFile());
        var heat=(org.w3c.dom.Element)svg.getElementsByTagName("g").item(0);
        assertTrue(heat.getAttribute("transform").startsWith("matrix("));
        assertEquals("#FFFFBF",heat.getElementsByTagName("rect").item(0).getAttributes().getNamedItem("fill").getNodeValue());
        assertEquals("#A50026",heat.getElementsByTagName("rect").item(1).getAttributes().getNamedItem("fill").getNodeValue());
        assertTrue(svg.getDocumentElement().getTextContent().contains("3.1 kb"));
    }
    @Test void originalRightClosedPaletteLimits() {
        assertEquals(0,LdHeatmapSvg.bin(1,20)); assertEquals(19,LdHeatmapSvg.bin(0,20));
        assertEquals(9,LdHeatmapSvg.bin(.5,20)); assertEquals(10,LdHeatmapSvg.bin(Math.nextDown(Math.nextDown(.5)),20));
        assertEquals(-1,LdHeatmapSvg.bin(1.01,20)); assertEquals(-1,LdHeatmapSvg.bin(Double.NaN,20));
    }
    @Test void genotypeLikelihoodMatchesGeneticsWithMissingCalls() throws Exception {
        var a=new int[]{0,0,1,2,2,1,-1,-1,0,1}; var b=new int[]{2,1,1,0,0,-1,1,0,0,1};
        var input=new StringBuilder("sample\ta\tb\tfixed\n");
        for (int i=0;i<a.length;i++) input.append("s").append(i).append('\t').append(a[i]<0 ? "." : a[i])
                .append('\t').append(b[i]<0 ? "NA" : b[i]).append("\t2\n");
        var g=file("geno.tsv",input.toString());
        var p=file("positions.csv","marker,position\na,5000\nb,400\nfixed,20\n");
        for (String measure:List.of("r2","dprime")) {
            assertEquals(0,run(measure,"genotypes","--genotypes",g.toString(),"--positions",p.toString(),"--measure",measure));
            String[] fields=Files.readAllLines(root.resolve(measure+"/pairs.tsv")).get(1).split("\t");
            assertArrayEquals(new String[]{"b","a"},Arrays.copyOf(fields,2));
            assertEquals(measure.equals("r2") ? 0.3886081342088355 : 0.99963896452376655,Double.parseDouble(fields[2]),1e-12);
            assertEquals("7",fields[5]);
            assertTrue(Files.readString(root.resolve(measure+"/WARNINGS.md")).contains("fixed"));
        }
    }
    @Test void zeroJointCallsRetainOriginalNumberAndWarn() throws Exception {
        var g=file("disjoint.tsv","sample\ta\tb\ns1\t0\tNA\ns2\t1\tNA\ns3\t2\tNA\ns4\tNA\t0\ns5\tNA\t1\ns6\tNA\t2\n");
        assertEquals(0,run("flat","genotypes","--genotypes",g.toString(),"--measure","dprime"));
        String[] fields=Files.readAllLines(root.resolve("flat/pairs.tsv")).get(1).split("\t");
        assertEquals(0.9998166,Double.parseDouble(fields[2]),1e-7);
        assertEquals("0",fields[5]);
        assertTrue(Files.readString(root.resolve("flat/WARNINGS.md")).contains("no jointly typed individuals"));
        assertTrue(Files.readString(root.resolve("flat/analysis-status.json")).contains("completed-with-warnings"));
    }
    @Test void malformedSquareAndMapFailTransactionally() throws Exception {
        var a=file("bad.csv",",a,b\nb,1,0.2\na,0.2,1\n");
        assertEquals(2,run("reorder","plot","--matrix",a.toString()));
        assertFalse(Files.exists(root.resolve("reorder/ld.tsv")));
        a=file("good.tsv","marker\ta\tb\na\t1\t0.1\nb\t0.1\t1\n");
        var p=file("wrong.csv","marker,position\nb,123\na,456\n");
        assertEquals(2,run("bad-map","plot","--matrix",a.toString(),"--positions",p.toString()));
        assertFalse(Files.exists(root.resolve("bad-map/heatmap.svg")));
    }
    @Test void missingInputSkipsAndOutOfScaleRetainsValue() throws Exception {
        assertEquals(3,run("no-input","plot","--matrix",root.resolve("absent.csv").toString()));
        assertTrue(Files.readString(root.resolve("no-input/WARNINGS.md")).contains("Restore"));
        var p=file("outside.csv",",a,b\na,1,1.125\nb,0.5,1\n");
        assertEquals(0,run("outside","plot","--matrix",p.toString()));
        assertTrue(Files.readString(root.resolve("outside/pairs.tsv")).contains("1.125\tNA\tNA"));
        assertTrue(Files.readString(root.resolve("outside/heatmap.svg")).contains("Assumed 1 kb"));
    }
    @Test void onePolymorphicMarkerSkipsAndInvalidHardCallFails() throws Exception {
        var g=file("one.tsv","sample\ta\tb\ns1\t1\tNA\ns2\t2\t0\n");
        assertEquals(3,run("one","genotypes","--genotypes",g.toString()));
        g=file("hard.tsv","sample\ta\tb\ns1\t1\t0.4\n");
        assertEquals(2,run("hard","genotypes","--genotypes",g.toString()));
    }
}
