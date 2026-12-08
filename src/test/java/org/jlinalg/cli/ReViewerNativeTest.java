/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ReViewerNativeTest {
    @TempDir Path root;
    static final String FLANK="<path d=\"M 10 22 h 10 v 18 h -10 l 5 -4 Z\" fill=\"url(#BlueWhiteBlue)\"/>";
    private static String text(int x,int y,String value) {
        return "<text x=\""+x+"\" y=\""+y+"\">"+value+"</text>";
    }
    private static String rect(int x,int y,int width,int height,String color,String opacity) {
        return "<rect x=\""+x+"\" y=\""+y+"\" width=\""+width+"\" height=\""+height+"\" fill=\""+color+"\" opacity=\""+opacity+"\"/>";
    }
    static String plot() {
        String unit="url(#OrangeWhiteOrange)";
        return "<svg xmlns=\"http://www.w3.org/2000/svg\"><defs/>"
                +"<line x1=\"20\" x2=\"60\" y1=\"11\" marker-end=\"url(#arrow)\"/>"+text(40,11,"2 units")+text(40,11,"2 units")+FLANK
                +rect(20,22,20,18,unit,"1")+text(25,31,"A")+text(35,31,"C")
                +rect(40,22,20,18,unit,"1")+text(45,31,"A")+text(55,31,"C")
                +rect(20,45,40,10,"#fc8d62","1")+rect(30,60,20,10,"#fc8d62","0.7")
                +rect(50,60,10,10,"#cdcdcd","0.7")+text(55,65,"T")+"</svg>";
    }
    int run(String op,String key,String content,String dest) throws IOException {
        String suffix=key.equals("svg")?".svg":".sam";
        Path p=Files.writeString(root.resolve(dest+suffix),content);
        var args=new ArrayList<>(List.of(op,"--"+key,p.toString(),"--out",root.resolve(dest).toString()));
        if (key.equals("reads")) args.addAll(List.of("--locus","L"));
        return ReViewerCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    @Test void displayedDepthAndGrayLettersAreHaplotypeSpecific() throws IOException {
        assertEquals(0,run("pileup-summary","svg",plot(),"fit"));
        var rows=Files.readAllLines(root.resolve("fit/alleles.tsv"));
        assertEquals("1\t1\tAC\t2\t4\t6\t1.5\t4\t2\t1",rows.get(1));
        assertEquals("1\t1\t3\t4\tC\t1\t0\t1\t0\t0\t0\t1\t0",Files.readAllLines(root.resolve("fit/positions.tsv")).get(4));
    }
    @Test void emptyHaplotypeHasNoInventedZeroGenotype() throws IOException {
        String empty=plot().replace("</svg>",FLANK.replace("10 22","10 122")+"</svg>");
        assertEquals(0,run("pileup-summary","svg",empty,"fit"));
        assertEquals(List.of("haplotype\tvisible_repeats","1\t1","2\t0"),Files.readAllLines(root.resolve("fit/haplotypes.tsv")));
        assertTrue(Files.readString(root.resolve("fit/WARNINGS.md")).contains("zero-copy"));
    }
    @Test void disagreedCopyLabelAndIncompleteReferenceFailAtomically() throws IOException {
        assertEquals(2,run("pileup-summary","svg",plot().replace("2 units","3 units"),"bad-count"));
        assertEquals(2,run("pileup-summary","svg",plot().replace(text(45,31,"A"),""),"bad-glyph"));
        assertFalse(Files.exists(root.resolve("bad-glyph/alleles.tsv")));
    }
    @Test void xmlWithExternalEntitiesIsRejected() throws IOException {
        String xml="<!DOCTYPE svg [<!ENTITY e SYSTEM \"file:///missing\">]>"+plot();
        assertEquals(2,run("pileup-summary","svg",xml,"untrusted"));
        assertFalse(Files.exists(root.resolve("untrusted/positions.tsv")));
    }
    static String sam(String tag) {
        return "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\nr1\t4\t*\t0\t0\t*\t*\t0\t0\tAACGTCA\tIIIIIII\tXG:Z:"+tag+"\n";
    }
    @Test void graphOperationsTrackNodeVisitsAndIndependentReferenceAndQueryOffsets() throws IOException {
        assertEquals(0,run("graph-evidence","reads",sam("L,3,0[2M]1[1M1X1I]1[1D1M1S]"),"graph"));
        assertEquals("1\t1\t2\t2\t1\t1\t1\t1",Files.readAllLines(root.resolve("graph/nodes.tsv")).get(2));
        var events=Files.readAllLines(root.resolve("graph/events.tsv"));
        assertEquals("1\tr1\t0\t1\t1\t1\t3\tX\t1\tG",events.get(1));
        assertEquals("1\tr1\t0\t1\t2\t0\t5\tD\t1\t.",events.get(3));
        assertEquals("1\tr1\t0\t1\t2\t2\t6\tS\t1\tA",events.get(4));
    }
    @Test void graphEvidenceDoesNotUseLinearCigarOrPartialConsumption() throws IOException {
        assertEquals(2,run("graph-evidence","reads",sam("L,0,1[3M]"),"truncated"));
        assertFalse(Files.exists(root.resolve("truncated/nodes.tsv")));
        assertEquals(2,run("graph-evidence","reads",sam("L,0,1[7Q]"),"unknown"));
        assertEquals(0,run("graph-evidence","reads",sam("elsewhere,0,1[7M]"),"absent"));
        assertTrue(Files.readString(root.resolve("absent/WARNINGS.md")).contains("No graph alignments"));
    }
    @Test void missingSvgGivesRecoverableSkip() {
        Path dest=root.resolve("skip");
        int rc=ReViewerCli.run(new String[]{"pileup-summary","--svg",root.resolve("missing.svg").toString(),"--out",dest.toString()},System.out,System.err);
        assertEquals(3,rc);assertTrue(Files.exists(dest.resolve("WARNINGS.md")));
    }
}
