/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class LocusComparePlotTest {
    @TempDir Path tmp;
    private static final String ONE="id\tp\tchr\tpos\nb\t.08\t1\t16\na\t.0002\t1\t12\n";
    private static final String TWO="rsid\tpval\na\t.4\nb\t.06\n";
    private final List<String> warnings=new ArrayList<>();
    private final Map<String,Object> meta=new HashMap<>();

    private Path plot(String a,String b,String... options) throws IOException {
        var d=Files.createTempDirectory(tmp,"locus");
        var opts=new HashMap<String,String>();
        opts.put("second",Files.writeString(d.resolve("b.tsv"),b).toString());
        for (int i=0;i<options.length;i+=2) opts.put(options[i],options[i+1]);
        LocusComparePlot.run(Files.writeString(d.resolve("a.tsv"),a),d,opts,meta,warnings);
        return d;
    }
    private String[] row(Path d,String id) throws IOException {
        return Files.readAllLines(d.resolve("matched.tsv")).stream().skip(1).filter(s->s.startsWith(id+"\t"))
                .findFirst().orElseThrow().split("\t");
    }
    @Test void upstreamUsesMinimumSumAndDrawsThreePanels() throws Exception {
        var d=plot(ONE,TWO);
        assertEquals("b",meta.get("lead"));
        assertEquals("purple",row(d,"b")[10]);
        assertEquals("12",row(d,"a")[8]);
        assertEquals(-Math.log10(.4),Double.parseDouble(row(d,"a")[6]),1e-13);
        String s=Files.readString(d.resolve("plot.svg"));
        assertEquals(3,s.split("<title>b</title>",-1).length-1);
    }
    @Test void figureProfileUsesFirstPositionThenMinimumProduct() throws Exception {
        var d=plot(ONE+"c\t1e-6\t1\t16\n",TWO+"c\t1e-8\n","profile","figure5f");
        assertEquals("a",meta.get("lead"));
        assertEquals(2,meta.get("matched_rows"));
        assertTrue(Files.readString(d.resolve("exclusions.tsv")).contains("REPEATED_POSITION"));
    }
    @Test void figureUnderflowKeepsInputOrder() throws Exception {
        var d=plot(ONE.replace(".08","1e-300").replace(".0002","1e-309"),
                TWO.replace(".4","1e-100").replace(".06","1e-101"),"profile","figure5f");
        assertEquals("b",meta.get("lead"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("underflow")));
        assertEquals("1",row(d,"b")[11]);
    }
    @Test void duplicatedKeysKeepAllProducts() throws Exception {
        var d=plot(ONE+"b\t.5\t1\t16\n",TWO+"b\t.1\n");
        assertEquals(5,meta.get("matched_rows"));
        assertEquals(2L,meta.get("matched_ids"));
        assertEquals(6,Files.readAllLines(d.resolve("matched.tsv")).size());
        assertTrue(warnings.stream().anyMatch(s->s.contains("repeated")));
    }
    @Test void sameMarkerCanBeChosenExplicitly() throws Exception {
        plot(ONE,TWO,"lead","a");
        assertEquals("a",meta.get("lead"));
        assertThrows(IOException.class,()->plot(ONE,TWO,"profile","figure5f","lead","a"));
    }
    @Test void recordsMissingAndUnpairedRows() throws Exception {
        var d=plot(ONE+"x\tNA\t1\t19\ny\t.1\t1\t23\n",TWO+"z\t.12\n");
        var lines=Files.readAllLines(d.resolve("exclusions.tsv"));
        assertEquals(4,lines.size());
        assertEquals(2,lines.stream().filter(s->s.endsWith("UNMATCHED")).count());
        assertTrue(lines.stream().anyMatch(s->s.endsWith("MISSING")));
    }
    @Test void conflictingCoordinatesFail() {
        assertThrows(IOException.class,()->plot(ONE,ONE.replace("16","17")));
        assertThrows(IOException.class,()->plot(ONE.replace("1\t12","2\t12"),TWO));
        assertThrows(IOException.class,()->plot(ONE.replace("pos","other"),TWO));
        assertThrows(IOException.class,()->plot(ONE+"a\t.25\t1\t90\n",TWO));
    }
    @Test void noOverlapAndBadScoresFail() {
        assertThrows(IOException.class,()->plot(ONE,"id\tp\nx\t.12\n"));
        for (var v:List.of("-1","NaN","Infinity","1.001","abc"))
            assertThrows(IOException.class,()->plot(ONE,TWO.replace(".06",v)));
        assertThrows(IOException.class,()->plot(ONE,"id\tlogp\na\t-1\n","metric2","logp"));
    }
    @Test void handlesZeroPAndDirectLogs() throws Exception {
        var d=plot(ONE.replace(".08","0"),"id\tlogp\na\t400\nb\t24\n","metric2","logp");
        assertEquals(-Math.log10(Double.MIN_NORMAL),Double.parseDouble(row(d,"b")[5]),1e-12);
        assertEquals("a",meta.get("lead"));
        assertTrue(warnings.stream().anyMatch(s->s.contains("zero P")));
        assertEquals("NA",row(d,"a")[4]);
    }
    @Test void twoSidedZAndCustomColumns() throws Exception {
        var d=plot("key\tstat\na\t-1.959963984540054\nb\t0\n",TWO,"metric1","z","value1","stat","id1","key");
        assertEquals(-Math.log10(.05),Double.parseDouble(row(d,"a")[5]),1e-12);
        assertEquals(0,Double.parseDouble(row(d,"b")[5]),1e-12);
        assertFalse((boolean)meta.get("regional_panels"));
    }
    @Test void ldRightClosedEdgesAndMissingLabels() throws Exception {
        StringBuilder a=new StringBuilder("id\tp\nlead\t.001\nmissing\t.9\n");
        StringBuilder ld=new StringBuilder("SNP_A\tSNP_B\tR2\nother\tmissing\t1\n");
        double[] vals={0,.2,.20001,.4,.6,.8,.9,1};
        String[] colors={"blue4","blue4","skyblue","skyblue","darkgreen","orange","red","red"};
        for (int i=0;i<vals.length;i++) {
            a.append(i).append("\t.1\n");
            ld.append("lead\t").append(i).append("\t").append(vals[i]).append("\n");
        }
        Path p=Files.writeString(tmp.resolve("ld.tsv"),ld);
        var d=plot(a.toString(),a.toString(),"ld",p.toString());
        for (int i=0;i<vals.length;i++) assertEquals(colors[i],row(d,""+i)[10]);
        assertEquals("NA",row(d,"missing")[9]);
        assertEquals("blue4",row(d,"missing")[10]);
        assertTrue(warnings.stream().anyMatch(s->s.contains("LD unavailable")));
    }
    @Test void badLdFails() throws Exception {
        for (String v:List.of("1.1","-0.1",".1\nb\ta\t.2")) {
            Path p=Files.writeString(tmp.resolve("ld.tsv"),"SNP_A\tSNP_B\tR2\nb\ta\t"+v+"\n");
            assertThrows(IOException.class,()->plot(ONE,TWO,"ld",p.toString()));
        }
    }
    @Test void labelsBecomeTextOnlyAndSinglePositionIsValid() throws Exception {
        String a="id\tp\tchr\tpos\n<bad>&\t1\t1\t1\n";
        var d=plot(a,a,"title1","<script>fail</script>");
        var svg=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(d.resolve("plot.svg").toFile());
        assertEquals(0,svg.getElementsByTagName("script").getLength());
        assertFalse(Files.readString(d.resolve("plot.svg")).contains("NaN"));
    }
}
