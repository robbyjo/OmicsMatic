/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class BclFastqCliTest {
    @TempDir Path dir;
    Path fixture() throws Exception {
        Path root=Files.createDirectory(dir.resolve("run"));
        String xml="<RunInfo><Run Number='9'><Instrument>INST</Instrument><Flowcell>FC</Flowcell><Reads>";
        int[] lengths={2,3,3,2};
        for(int i=0;i<4;i++) xml+="<Read Number='"+(i+1)+"' NumCycles='"+lengths[i]+"' IsIndexedRead='"+(i==1||i==2?"Y":"N")+"'/>";
        Files.writeString(root.resolve("RunInfo.xml"),xml+"</Reads><FlowcellLayout LaneCount='1' SurfaceCount='1' SwathCount='1' TileCount='1'/></Run></RunInfo>");
        String[] clusters={"ACAAAGGGNT","GTAATGGACC","TTCCCAAAGG","ACTTTTTTCC","ACAAAGGGAC"};
        Path loc=root.resolve("Data/Intensities/L001");Files.createDirectories(loc);
        try(var f=new DataOutputStream(Files.newOutputStream(loc.resolve("s_1_1101.clocs")))){
            f.writeByte(1);integer(f,3);f.writeByte(0);f.writeByte(5);
            for(int i=0;i<5;i++){f.writeByte(10+i);f.writeByte(40+i);}
            f.writeByte(0);
        }
        Path lane=root.resolve("Data/Intensities/BaseCalls/L001");Files.createDirectories(lane);
        try(var f=new DataOutputStream(Files.newOutputStream(lane.resolve("s_1_1101.filter")))){
            integer(f,0);integer(f,3);integer(f,5);f.write(new byte[]{1,1,1,1,0});
        }
        for(int c=0;c<10;c++){
            Path p=Files.createDirectory(lane.resolve("C"+(c+1)+".1")).resolve("s_1_1101.bcl.gz");
            try(var f=new DataOutputStream(new GZIPOutputStream(Files.newOutputStream(p)))){
                integer(f,5);
                for(String cluster:clusters){int base="ACGT".indexOf(cluster.charAt(c));f.writeByte(base<0?0:120+base);}
            }
        }
        return root;
    }
    private static void integer(DataOutputStream f,int n)throws IOException{f.writeInt(Integer.reverseBytes(n));}
    Path sheet(String text)throws IOException{
        Path p=dir.resolve("SampleSheet.csv");Files.writeString(p,"[Data]\nSample_ID,index,index2\n"+text);return p;
    }
    int run(Path root,Path sheet,String out,String... more) {
        var args=new ArrayList<>(List.of("--run",root.toString(),"--sample-sheet",sheet.toString(),"--out",dir.resolve(out).toString()));
        args.addAll(List.of(more));return BclFastqCli.run(args.toArray(String[]::new),System.out,System.err);
    }
    String fastq(String filename)throws IOException{
        try(var g=new GZIPInputStream(Files.newInputStream(dir.resolve("out/results/"+filename)))){return new String(g.readAllBytes(),java.nio.charset.StandardCharsets.US_ASCII);}
    }
    @Test void pairedDualIndexFiltersAndPreservesObservedIndexAndNoCall() throws Exception {
        Path root=fixture(),s=sheet("A,AAA,CCC\nB,CCC,TTT\n");
        assertEquals(0,run(root,s,"out","--i5-orientation","reverse-complement"));
        assertEquals("@INST:9:FC:1:1101:1260:1040 2:N:0:AAA+GGG\nNT\n+\n#?\n"+
                     "@INST:9:FC:1:1101:1261:1041 2:N:0:AAT+GGA\nCC\n+\n??\n",fastq("A_S1_L001_R2_001.fastq.gz"));
        assertTrue(fastq("B_S2_L001_R1_001.fastq.gz").contains("CCC+AAA\nTT"));
        assertTrue(fastq("Undetermined_S0_L001_R1_001.fastq.gz").contains("TTT+TTT\nAC"));
        assertTrue(Files.readString(dir.resolve("out/results/tiles.tsv")).contains("1\t1101\t5\t4\t3\t1\tmeasured"));
    }
    @Test void cbclUsesTileOffsetsQualityBinsAndRawCoordinatesForPfOnlyCalls() throws Exception {
        Path root=Files.createDirectory(dir.resolve("run")), s=sheet("S,,\n");
        Files.writeString(root.resolve("RunInfo.xml"),"<RunInfo><Run Number='1'><Instrument>A</Instrument><Flowcell>F</Flowcell><Reads><Read Number='1' NumCycles='2' IsIndexedRead='N'/></Reads><FlowcellLayout LaneCount='1' SurfaceCount='1' SwathCount='1' TileCount='2'/></Run></RunInfo>");
        Path lane=root.resolve("Data/Intensities/BaseCalls/L001"), cycle=Files.createDirectories(lane.resolve("C1.1"));
        byte[][] compressed=new byte[2][];
        byte[][] raw={{1},{(byte)0x6c,0}};
        for(int i=0;i<raw.length;i++) {
            var out=new ByteArrayOutputStream();
            try(var gz=new GZIPOutputStream(out)){gz.write(raw[i]);}
            compressed[i]=out.toByteArray();
        }
        try(var f=new DataOutputStream(Files.newOutputStream(cycle.resolve("L001_1.cbcl")))){
            f.writeShort(Short.reverseBytes((short)1));integer(f,81);f.writeByte(2);f.writeByte(2);integer(f,4);
            int[] qs={0,11,25,37};for(int i=0;i<4;i++){integer(f,i);integer(f,qs[i]);}
            integer(f,2);
            for(int i=0;i<2;i++){integer(f,1101+i);integer(f,i==0?1:3);integer(f,raw[i].length);integer(f,compressed[i].length);}
            f.writeByte(1);for(byte[] c:compressed)f.write(c);
        }
        Path second=Files.createDirectory(lane.resolve("C2.1")).resolve("L001_1.cbcl");
        try(var f=new DataOutputStream(Files.newOutputStream(second))){
            var bytes=new ByteArrayOutputStream();
            try(var gz=new GZIPOutputStream(bytes)){gz.write(new byte[]{(byte)0xcd,(byte)0xef});}
            f.writeShort(Short.reverseBytes((short)1));integer(f,65);f.writeByte(2);f.writeByte(2);integer(f,4);
            int[] qs={0,11,25,37};for(int i=0;i<4;i++){integer(f,i);integer(f,qs[i]);}
            integer(f,1);integer(f,1102);integer(f,4);integer(f,2);integer(f,bytes.size());f.writeByte(0);f.write(bytes.toByteArray());
        }
        try(var f=new DataOutputStream(Files.newOutputStream(lane.resolve("s_1_1102.filter")))){
            integer(f,0);integer(f,3);integer(f,4);f.write(new byte[]{1,0,1,1});
        }
        try(var f=new DataOutputStream(Files.newOutputStream(root.resolve("Data/Intensities/s.locs")))){
            integer(f,1);integer(f,Float.floatToIntBits(1));integer(f,4);
            for(int i=0;i<4;i++){integer(f,Float.floatToIntBits(i==0?1083.949951171875f:i));integer(f,Float.floatToIntBits(i+1));}
        }
        assertEquals(0,run(root,s,"out","--tiles","1102"));
        assertEquals("@A:1:F:1:1102:11839:1010 1:N:0:1\nAC\n+\nFF\n"+
                     "@A:1:F:1:1102:1020:1030 1:N:0:1\nGT\n+\n,F\n"+
                     "@A:1:F:1:1102:1030:1040 1:N:0:1\nNG\n+\n#F\n",fastq("S_S1_L001_R1_001.fastq.gz"));
        try (var invalid = new RandomAccessFile(second.toFile(), "rw")) {
            invalid.seek(24); // Quality for bin 1, after the first complete bin entry.
            invalid.writeInt(0);
        }
        assertEquals(2,run(root,s,"invalid-map","--tiles","1102"));
        assertFalse(Files.exists(dir.resolve("invalid-map/results")));
    }
    @Test void ambiguousIndexesAndMissingOrientationFail() throws Exception {
        Path root=fixture(),s=sheet("A,AAA,CCC\nB,AAT,CCA\n");
        assertEquals(2,run(root,s,"bad","--i5-orientation","sequenced"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("collision"));
        assertEquals(2,run(root,s,"unspecified"));
        assertFalse(Files.exists(dir.resolve("unspecified/results")));
    }
    @Test void missingFilterRequiresOptInAndTruncatedCyclesWithholdOutput() throws Exception {
        Path root=fixture(),s=sheet("A,AAA,CCC\n");
        Path lane=root.resolve("Data/Intensities/BaseCalls/L001");
        Files.delete(lane.resolve("s_1_1101.filter"));
        assertEquals(2,run(root,s,"strict","--i5-orientation","reverse-complement"));
        assertEquals(0,run(root,s,"assumed","--i5-orientation","reverse-complement","--assume-pass","true"));
        assertTrue(Files.readString(dir.resolve("assumed/WARNINGS.md")).contains("treated as passing"));
        Files.write(lane.resolve("C8.1/s_1_1101.bcl.gz"),new byte[]{1,2,3});
        assertEquals(2,run(root,s,"truncated","--i5-orientation","reverse-complement","--assume-pass","true"));
        assertFalse(Files.exists(dir.resolve("truncated/results")));
    }
}
