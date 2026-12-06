/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.*;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class GisticWorkflowTest {
    @TempDir Path dir;
    Path input(String name,String body) throws Exception {return Files.writeString(dir.resolve(name),body);}
    int cli(String... args) {return GisticCli.run(args,System.out,System.err);}
    @Test void markersKeepInputOrderInclusiveTiesUnitsAndMissingDenominators() throws Exception {
        Path seg=input("seg","Sample\tChromosome\tStart.bp\tEnd.bp\tNum.Markers\tSeg.CN\nA\tchr1\t1\t3\t1\t0.3\nB\t1\t1\t2\t1\t-0.4\nA\t1\t4\t4\t1\t0.1\n");
        Path mk=input("mk","marker\tchromosome\tposition\nm1\t1\t4\nm2\t1\t2\nm3\tchr1\t2\nm4\t1\t5\nm5\t2\t1\n");
        Path out=dir.resolve("profile");
        assertEquals(0,cli("marker-profile","--segments",seg.toString(),"--markers",mk.toString(),"--unit","copy-change","--out",out.toString()));
        var rows=Files.readAllLines(out.resolve("marker-profile.tsv"));
        assertEquals("m1\t1\t4\t2\t1\t0\t0\t0.0\t0.0\t\t",rows.get(1));
        assertEquals("m2\t1\t2\t2\t2\t1\t1\t0.5\t0.5\t0.3\t0.4",rows.get(2));
        assertEquals("m4\t1\t5\t2\t0\t0\t0\t\t\t\t",rows.get(4));
        assertEquals(6,rows.size());
        Path bad=input("overlap","A\t1\t1\t10\t2\t0.5\nA\tchr1\t10\t20\t3\t-1\n");
        Path rejected=dir.resolve("rejected");
        assertEquals(2,cli("marker-profile","--segments",bad.toString(),"--markers",mk.toString(),"--unit","log2","--out",rejected.toString()));
        assertFalse(Files.exists(rejected.resolve("marker-profile.tsv")));
    }
    @Test void strictArmThresholdAndPartialDenominators() throws Exception {
        Path arm=input("broad","Arm\t# Genes\tAmp frequency\tAmp z-score\tAmp q-value\tDel frequency\tDel z-score\tDel q-value\n1p\t4\t0.5\t1\t0.24999999999999999999\t0.5\t1\t0.25\n2p\t2\t0.1\t0\tNA\t0.5\t1\t0\n");
        Path partial=input("subset","total\tDescriptor\tchrom\tstart\tend\tgap\tA\tB\tC\n68\t11p13\tchr11\t100\t110\t10\t2\t0\tNA\n");
        Path out=dir.resolve("r");
        assertEquals(0,cli("report","--broad",arm.toString(),"--threshold-matrix",partial.toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("arm-summary.tsv")).endsWith("0.25\t2\t1\t2\t1\t1\t0\t2\n"));
        assertTrue(Files.readString(out.resolve("partial-matrix-summary.tsv")).endsWith("11p13\tchr11\t100\t110\t10\t68\t3\t2\t1\t1\n"));
    }
    @Test void plotPreservesSourceOffsetsAnnotationsAndSignedDirections() throws Exception {
        Path s=input("fig","Type\tChromosome\tPosition\tPosition_offset\tqvalue(-log10)\tG-score\taverage_amplitude\tfrequency\nAmp\t1\t40\t40\t2\t3\t1\t0.5\nDel\t2\t12\t112\t1\t2\t1\t0.5\nChr\t1\t100\t100\t50\tNA\tNA\tNA\nChr\t2\t50\t150\t125\tNA\tNA\tNA\nGene_del\t2\t12\t112\t100\t0\tA&B\t0\n");
        Path out=dir.resolve("plot");
        assertEquals(0,cli("plot","--scores",s.toString(),"--out",out.toString()));
        var xml=javax.xml.parsers.DocumentBuilderFactory.newInstance().newDocumentBuilder().parse(out.resolve("scores.svg").toFile());
        assertEquals("svg",xml.getDocumentElement().getNodeName());
        String body=Files.readString(out.resolve("scores.svg"));assertTrue(body.contains("A&amp;B"));assertTrue(body.contains("data-direction=\"DEL\""));
        Path missing=dir.resolve("missing");
        assertEquals(3,cli("plot","--scores",dir.resolve("absent").toString(),"--out",missing.toString()));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
    }
}
