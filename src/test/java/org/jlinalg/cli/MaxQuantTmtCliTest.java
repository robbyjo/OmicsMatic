/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MaxQuantTmtCliTest {
    @TempDir Path dir;

    private String write(String name,String text) throws IOException {
        return Files.writeString(dir.resolve(name),text).toString();
    }
    private String run(int code,String... args) throws IOException {
        var all = new ArrayList<>(List.of(args));
        Path out = dir.resolve("out");
        all.addAll(List.of("--out",out.toString()));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes)) {
            assertEquals(code,MaxQuantTmtCli.run(all.toArray(String[]::new),stream,stream),bytes::toString);
        }
        assertFalse(Files.exists(out.resolve("run")));
        if (code!=0) {
            String flag = code==3?"SKIP3":"FAIL2";
            assertTrue(bytes.toString().contains(flag));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(flag));
            for (String name : List.of("corrected.tsv","response.tsv","protein-groups.tsv","peptides.tsv",
                    "linked-evidence.tsv","spectra.tsv","summary.tsv","assignments.tsv"))
                assertFalse(Files.exists(out.resolve(name)),name);
        }
        return bytes.toString();
    }

    private String settings() {
        StringBuilder b = new StringBuilder("""
                <MaxQuantParams>
                <maxQuantVersion>1.6.14.0</maxQuantVersion>
                <lcmsRunType>Reporter ion MS2</lcmsRunType>
                <reporterNormalization>0</reporterNormalization>
                <reporterBasePeakRatio>0</reporterBasePeakRatio>
                <reporterFraction>0</reporterFraction>
                <reporterMassTolerance>0.003</reporterMassTolerance>
                <reporterPif>0.75</reporterPif>
                <isobaricLabels>
                """);
        for (String s : List.of("126C","127N","127C","128N","128C","129N","129C","130N","130C","131N"))
            b.append("<IsobaricLabelInfo><internalLabel>TMT10plex-Lys").append(s).append("</internalLabel>")
                    .append("<terminalLabel>TMT10plex-Nter").append(s).append("</terminalLabel><tmtLike>True</tmtLike>")
                    .append("<correctionFactorM2>0</correctionFactorM2><correctionFactorP2>0</correctionFactorP2>")
                    .append("<correctionFactorM1>0</correctionFactorM1><correctionFactorP1>10</correctionFactorP1>")
                    .append("</IsobaricLabelInfo>");
        return b+"</isobaricLabels></MaxQuantParams>";
    }
    private String msms() {
        return "id\tPeptide ID\tEvidence ID\tPIF\t"+String.join("\t",Arrays.copyOf(MaxQuantRollup.NAMES,10))+"\n";
    }
    private String row(int id,String pif) {
        return id+"\t5\t7\t"+pif+"\t100".repeat(10)+"\n";
    }
    private void spectra(int status,String xml,String rows) throws IOException {
        run(status,"spectra","--msms",write("msms.txt",msms()+rows),"--mqpar",write("mqpar.xml",xml));
    }
    @Test void pifCutoffAndMissingness() throws IOException {
        spectra(0,settings(),row(1,"0.75")+row(2,"0.749")+row(3,"NaN")+row(4,""));
        var lines = Files.readAllLines(dir.resolve("out/spectra.tsv"));
        assertEquals(5,lines.size());
        assertTrue(lines.get(1).contains("\tKEEP\t"));
        assertTrue(lines.get(2).contains("\tLOW_PIF\t"));
        assertTrue(lines.get(3).contains("\tMISSING_PIF\t"));
        assertTrue(lines.get(4).contains("\tMISSING_PIF\t"));
        var data = Files.readAllLines(dir.resolve("out/linked-evidence.tsv")).get(1).split("\t");
        assertEquals(100,Double.parseDouble(data[2]),1e-8);
        assertEquals(110,Double.parseDouble(data[12]),1e-8);
        assertEquals(99,Double.parseDouble(data[14]),1e-8);
        assertEquals("1",data[22]);
    }
    @Test void outOfPanelSignalStaysInDenominator() throws IOException {
        var m=MaxQuantSpectra.profile(Path.of(write("test.xml",settings()))).response();
        assertEquals(100.0/110,m[9][9],1e-12);
        assertEquals(10.0/110,m[2][0],1e-12);
        assertEquals(0,m[1][0]);
    }
    @Test void duplicateId() throws IOException { spectra(2,settings(),row(0,"0.8")+row(0,"0.8")); }
    @Test void badPif() throws IOException { spectra(2,settings(),row(0,"1.1")); }
    @Test void inconsistentPeptide() throws IOException {
        spectra(2,settings(),row(1,"0.9")+row(2,"1").replace("\t5\t","\t8\t"));
    }
    @Test void incorrectRelease() throws IOException { spectra(2,settings().replace("1.6.14.0","2.5"),row(1,"1")); }
    @Test void noSilentChannelPermutation() throws IOException {
        spectra(2,settings().replace("127N","128N"),row(1,"1"));
    }
    @Test void duplicateProfile() throws IOException {
        spectra(2,settings().replace("<isobaricLabels>","<reporterPif>0.5</reporterPif><isobaricLabels>"),"");
    }
    @Test void excludesDocumentType() throws IOException {
        spectra(2,"<!DOCTYPE MaxQuantParams>"+settings(),row(1,"1"));
    }
    @Test void noPifPasses() throws IOException {
        spectra(0,settings(),row(1,"NaN"));
        assertTrue(Files.readString(dir.resolve("out/analysis-status.json")).contains("NO_RESULT"));
    }
    @Test void numericalCorrection() throws IOException {
        var matrix = write("matrix","channel\ta\tb\na\t8\t2\nb\t1\t9\n");
        var measurements = write("input","id\ta\tb\nm1\t8\t0\nm2\t8\t0.3\n");
        run(0,"correct","--input",measurements,"--matrix",matrix);
        var result = Files.readAllLines(dir.resolve("out/corrected.tsv"));
        assertEquals(10,Double.parseDouble(result.get(1).split("\t")[1]),1e-10);
        assertEquals(10.2,Double.parseDouble(result.get(2).split("\t")[1]),1e-10);
        assertEquals(0,Double.parseDouble(result.get(2).split("\t")[2]),1e-10);
    }
    @Test void differentLabels() throws IOException {
        run(2,"correct","--input",write("ids","id\ta\tb\nx\t1\t2\n"),
                "--matrix",write("other","channel\tb\ta\nb\t1\t0\na\t0\t1\n"));
    }
    @Test void duplicateChannels() throws IOException {
        run(2,"correct","--input",write("ids","id\ta\ta\nx\t1\t2\n"),
                "--matrix",write("other","channel\ta\tb\na\t1\t0\nb\t0\t1\n"));
    }
    @Test void missingMeasurements() throws IOException {
        run(3,"aggregate","--peptides",dir.resolve("unknown").toString(),"--groups",write("a","x"),"--peptides-used","unique");
    }

    private void pipeline(int status,String links) throws IOException {
        // The first evidence row has a deliberately wrong published signal. Its linked match must replace it.
        String header = "\t"+String.join("\t",MaxQuantRollup.NAMES)+"\n";
        String features = "id\tPeptide ID\tMS/MS IDs\tType"+header
                +"7\t5\t"+links+"\tMULTI-MSMS"+"\t99".repeat(30)+"\n"
                +"8\t5\t\tMULTI-MATCH-MSMS"+"\t3".repeat(20)+"\t1".repeat(10)+"\n";
        String peptides = "id\tProtein group IDs\tUnique (Groups)\tEvidence IDs\n5\t9\tyes\t7;8\n";
        String groups = "id\tProtein IDs\tReverse\tPotential contaminant\tOnly identified by site\t"+
                "Peptide IDs\tPeptide is razor\tUnique peptides\tRazor + unique peptides\n9\tg\t\t\t\t5\tTrue\t1\t1\n";
        run(status,"aggregate","--peptides-used","unique","--msms",write("msms",msms()+row(1,"0.8")+row(2,"0.3")),
                "--mqpar",write("mqpar",settings()),"--groups",write("groups",groups),
                "--peptides",write("peptides",peptides),"--evidence",write("evidence",features));
    }
    @Test void fullReconstruction() throws IOException {
        pipeline(0,"2;1");
        String[] g=Files.readAllLines(dir.resolve("out/protein-groups.tsv")).get(1).split("\t");
        assertEquals(103,Double.parseDouble(g[8]),1e-9);
        assertEquals(113,Double.parseDouble(g[18]),1e-9);
        assertEquals("2",g[28]);
    }
    @Test void missingLink() throws IOException { pipeline(2,"1"); }
    @Test void swappedLink() throws IOException { pipeline(2,"1;9"); }

    @Test void singleMeasuredChannelRetainsInput() throws IOException {
        String match = "1\t5\t7\t1\t100"+"\t0".repeat(9)+"\n";
        spectra(0,settings(),match);
        String[] v=Files.readAllLines(dir.resolve("out/spectra.tsv")).get(1).split("\t");
        assertEquals(100,Double.parseDouble(v[5]));
        for (int i=6;i<15;i++) assertEquals(0,Double.parseDouble(v[i]));
    }
    @Test void syntax() throws IOException { run(2,"spectra"); }
}
