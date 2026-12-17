/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GentrainReviewTest {
    @TempDir Path dir;
    private Path file(String name,String text) throws Exception {return Files.writeString(dir.resolve(name),text);}
    @Test void retainsObservationCoordinatesMissingCallsAndModelCenters() throws Exception {
        var ids=file("ids","x&y\nnot-present\n");
        var calls=file("calls.tsv","marker\tsample\tgenotype\ttheta\tr\nx&y\ts<1\tBA\t.25\t1\nx&y\ts2\tAB\t.75\t3\nx&y\ts3\tNC\t.5\tNaN\nx&y\ts4\tNA\t.4\t2\n");
        var model=file("clusters.tsv","marker\taa_n\taa_theta_mean\taa_r_mean\tab_n\tab_theta_mean\tab_r_mean\tbb_n\tbb_theta_mean\tbb_r_mean\nx&y\t0\t0\t0\t100\t0.5\t4\t3\t0.95\t2\n");
        var w=new ArrayList<String>();
        GentrainReview.run(Map.of("calls",calls.toString(),"loci",ids.toString(),"clusters",model.toString()),dir,new HashMap<>(),w);
        assertTrue(w.stream().anyMatch(s->s.contains("no plottable")));
        assertTrue(w.stream().anyMatch(s->s.contains("lacked normalized")));
        assertTrue(w.stream().anyMatch(s->s.contains("absent from the supplied")));
        var row=Files.readAllLines(dir.resolve("cluster-summary.tsv")).stream().filter(s->s.startsWith("x&y\tAB\t")).findFirst().orElseThrow().split("\t");
        assertEquals("2",row[2]);assertEquals("2",row[3]);assertEquals(0.5,Double.parseDouble(row[4]));
        assertEquals(Math.sqrt(0.125),Double.parseDouble(row[5]),1e-12);assertEquals(2,Double.parseDouble(row[6]));
        assertEquals(Math.sqrt(2),Double.parseDouble(row[7]),1e-12);assertEquals("100",row[8]);assertEquals("4.0",row[10]);
        assertTrue(Files.readString(dir.resolve("points.tsv")).contains("x&y\ts3\tNC\t0.5\tNA\tfalse"));
        var doc=DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(dir.resolve("cluster-00001.svg").toFile());
        var circles=doc.getElementsByTagName("circle");var xy=new ArrayList<String>();
        for (int i=0;i<circles.getLength();i++) {
            var circle=(org.w3c.dom.Element)circles.item(i);
            if (circle.getAttribute("class").equals("sample")) xy.add(circle.getAttribute("cx")+","+circle.getAttribute("cy"));
        }
        assertEquals(List.of("215.0,298.75","485.0,136.25","296.0,217.5"),xy);
        assertEquals("x&y genotype clusters",doc.getElementsByTagName("title").item(0).getTextContent());
        assertFalse(Files.exists(dir.resolve("cluster-00002.svg")));
    }

    @Test void handlesFinalReportAllelePairsAndRejectsDuplicates() throws Exception {
        var ids=file("ids","xyz\n");
        String header="[Header]\nversion,1\n[Data]\nSNP Name,Sample ID,Theta,R,Allele1 - AB,Allele2 - AB\n";
        var p=file("report.csv",header+"xyz,s1,0.1,1,A,A\nxyz,s2,0.3,2,-,-\n");
        var opts=Map.of("calls",p.toString(),"loci",ids.toString());var result=Files.createDirectory(dir.resolve("valid"));
        GentrainReview.run(opts,result,new HashMap<>(),new ArrayList<>());
        assertTrue(Files.readString(result.resolve("points.tsv")).contains("xyz\ts2\tNC"));
        Files.writeString(p,header+"xyz,s1,0.1,1,A,A\nxyz,s1,0.3,2,-,-\n");
        assertTrue(assertThrows(java.io.IOException.class,()->GentrainReview.run(opts,dir,new HashMap<>(),new ArrayList<>())).getMessage().contains("Repeated"));
    }
    @Test void quotedLocusMatchesAcrossNormalizedCallsAndModel() throws Exception {
        String locus="\"quoted,marker\"";
        var ids=file("ids",locus+"\n");
        String cell="\"\"\"quoted,marker\"\"\"";
        var calls=file("calls.csv","marker,sample,genotype,theta,r\n"+cell+",s,AA,0.05,0.8\n");
        var model=file("model.tsv","marker\taa_n\taa_theta_mean\taa_r_mean\tab_n\tab_theta_mean\tab_r_mean\tbb_n\tbb_theta_mean\tbb_r_mean\n"+cell+"\t1\t0.1\t0.9\t0\t0\t0\t0\t0\t0\n");
        var w=new ArrayList<String>();
        GentrainReview.run(Map.of("calls",calls.toString(),"loci",ids.toString(),"clusters",model.toString()),dir,new HashMap<>(),w);
        assertTrue(w.isEmpty());assertTrue(Files.readString(dir.resolve("cluster-00001.svg")).contains("class='model-center'"));
    }

    @Test void refusesRawCartesianIntensitiesAndOutOfRangeTheta() throws Exception {
        var ids=file("ids","rs\n");var p=file("calls","marker\tsample\tX Raw\tY Raw\tgenotype\nrs\ts\t100\t200\tAA\n");
        var o=Map.of("calls",p.toString(),"loci",ids.toString());
        assertThrows(java.io.IOException.class,()->GentrainReview.run(o,dir,new HashMap<>(),new ArrayList<>()));
        file("calls","marker\tsample\ttheta\tr\tgenotype\nrs\ts\t1.2\t2\tAA\n");
        assertTrue(assertThrows(java.io.IOException.class,()->GentrainReview.run(o,dir,new HashMap<>(),new ArrayList<>())).getMessage().contains("normalized theta"));
    }
}
