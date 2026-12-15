/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ZcallCallerTest {
    @TempDir Path temp;
    private static final String HEADER = "Name\tChr\tPosition\tfam.a.GType\tfam.a.X\tfam.a.Y\tb.GType\tb.X\tb.Y\n";

    @Test void reportCallsOnlyMissingAndHonorsAxisTies() throws IOException {
        Path report = temp.resolve("wide.tsv.gz");
        String rows = "m1\t2\t18\tNC\t1\t2\tBA\t0\t0\n"
                +"m2\tX\t20\tNC\t1\t1\tNC\t2\t2\n"
                +"m3\tX\t25\tNC\t0\t0\tNC\tNaN\t0\n"
                +"m4\tX\t29\tNC\t2\t2\tBB\t0\t0\n";
        try (var out = new GZIPOutputStream(Files.newOutputStream(report))) {
            out.write((HEADER+rows).getBytes(StandardCharsets.UTF_8));
        }
        Path cutoffs = Files.writeString(temp.resolve("cuts"), "SNP\tTx\tTy\nm2\t1\t1\nm4\tNA\t1\nm1\t1\t1\nm3\t1\t1\n");
        Path result = temp.resolve("out");
        assertEquals(0, ZcallCli.run(new String[]{"call","--report",report.toString(),"--thresholds",cutoffs.toString(),"--out",result.toString()},System.out,System.err));
        assertEquals(List.of("2 m1 0 18 B B B A","X m2 0 20 A A A B","X m3 0 25 0 0 0 0","X m4 0 29 0 0 B B"), Files.readAllLines(result.resolve("calls.tped")));
        assertEquals("fam.a fam.a 0 0 -9 -9", Files.readAllLines(result.resolve("calls.tfam")).get(0));
        assertEquals(4, Files.readAllLines(result.resolve("rescued.tsv")).size());
        assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("1 no-calls lacked usable intensities"));
    }
    @Test void malformedReportAndMissingPrerequisitesProduceActionableStatuses() throws IOException {
        Path cutoffs = Files.writeString(temp.resolve("cuts"),"SNP\tTx\tTy\nm\t1\t1\n");
        Path report = temp.resolve("none");
        Path missing = temp.resolve("skipped");
        assertEquals(3, ZcallCli.run(new String[]{"call","--report",report.toString(),"--thresholds",cutoffs.toString(),"--out",missing.toString()},System.out,System.err));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("SKIP3"));
        Files.writeString(report,HEADER+"other\tX\t2\tAA\t0\t0\tNC\t0\t0\n");
        Path bad = temp.resolve("failed");
        assertEquals(2, ZcallCli.run(new String[]{"call","--report",report.toString(),"--thresholds",cutoffs.toString(),"--out",bad.toString()},System.out,System.err));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("No threshold row for marker other"));
        assertFalse(Files.exists(bad.resolve("calls.tped")));
        Files.writeString(report,HEADER.replace("fam.a.Y","b.Y"));
        assertThrows(IOException.class, () -> new ZcallReport(report));
    }

    @Test void bothEditionsUseTheirPublishedCutoffBoundaries() {
        assertEquals("BB", ZcallCaller.classify(1,2,1,1));
        assertEquals("AB", ZcallGtc.classify(1,2,1,1));
        for (double[] xy : new double[][]{{0,0},{1,0},{0,1},{1,1},{2,2},{2,1}}) {
            assertEquals(ZcallCaller.classify(xy[0],xy[1],1,1), ZcallGtc.classify(xy[0],xy[1],1,1));
        }
    }
    private Path gtc(String name) throws IOException {
        ByteBuffer b = ByteBuffer.allocate(168).order(ByteOrder.LITTLE_ENDIAN);
        b.put(new byte[]{'g','t','c',5}).putInt(5);
        int[][] table = {{1,2},{400,38},{1000,146},{1001,154},{1002,162}};
        for (int[] field : table) b.putShort((short)field[0]).putInt(field[1]);
        b.putInt(2);
        for (float scale : new float[]{1,2}) {
            b.putInt(1);
            for (float param : new float[]{0,0,scale,scale,0,0,0,0,0,0,0,0}) b.putFloat(param);
        }
        b.putInt(2).putShort((short)40).putShort((short)4);
        b.putInt(2).putShort((short)4).putShort((short)4);
        b.putInt(2).put((byte)0).put((byte)3);
        return Files.write(temp.resolve(name), b.array());
    }

    @Test void gtcUsesSortedManifestGroupsAndChecksMarkerOrder() throws IOException {
        Path a = gtc("test.one.gtc");
        Path list = Files.writeString(temp.resolve("list"),a.getFileName()+"\n");
        Path csv = Files.writeString(temp.resolve("bpm.csv"),"Name,Chromosome,Position,NormID\nm1,X,8,100\nm2,3,10,9\n");
        Path cuts = Files.writeString(temp.resolve("cuts"),"SNP\tTx\tTy\nm1\t20\t1\nm2\t1\t1\n");
        Path ok = temp.resolve("ok");
        String[] argv = {"call-gtc","--gtc-list",list.toString(),"--manifest",csv.toString(),"--thresholds",
                cuts.toString(),"--emit-intensities","true","--out",ok.toString()};
        assertEquals(0,ZcallCli.run(argv,System.out,System.err));
        assertEquals(List.of("test test 0 0 -9 -9 A B B B"),Files.readAllLines(ok.resolve("calls.ped")));
        assertEquals(List.of("X\tm1\t0\t8","3\tm2\t0\t10"), Files.readAllLines(ok.resolve("calls.map")));
        assertEquals("test\tm1\tNC\t20.0\t2.0",Files.readAllLines(ok.resolve("intensities.tsv")).get(1));
        Files.writeString(cuts,"SNP\tTx\tTy\nm2\t1\t1\nm1\t20\t1\n");
        Path bad = temp.resolve("bad");
        argv[argv.length-1] = bad.toString();
        assertEquals(2,ZcallCli.run(argv,System.out,System.err));
        assertFalse(Files.exists(bad.resolve("calls.ped")));
        assertTrue(Files.readString(bad.resolve("WARNINGS.md")).contains("marker order"));
    }

    @Test void corruptAndNonDiploidFieldsAreRejected() throws IOException {
        Path path = gtc("truncated.gtc");
        byte[] original = Files.readAllBytes(path);
        Files.write(path,java.util.Arrays.copyOf(original,167));
        assertThrows(IOException.class, () -> new ZcallGtcData(path,2,2));
        original[167] = 4;
        Files.write(path,original);
        var data = new ZcallGtcData(path,2,2);
        assertThrows(IOException.class, () -> data.genotype(1));
        ByteBuffer.wrap(original).order(ByteOrder.LITTLE_ENDIAN).putInt(16,146);
        Files.write(path,original);
        assertThrows(IOException.class, () -> new ZcallGtcData(path,2,2));
    }
}
