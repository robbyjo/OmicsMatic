/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class ImputedPanelCliTest {
    @TempDir Path dir;
    static final String ROW="s1 rs1 1 A G 0.1 G 0.9\n";
    private Path run(int expected, String mode, String text, String... flags) throws IOException {
        Path file=dir.resolve("input"), out=dir.resolve("output");
        if (text!=null) Files.writeString(file,text);
        var args=new ArrayList<>(List.of(mode,"--input",file.toString(),"--out",out.toString()));
        args.addAll(List.of(flags));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(expected,ImputedPanelCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected!=0) {
            assertTrue(log.toString().contains(expected==3?"SKIP3":"FAIL2"));
            for (String name:List.of("extract.txt","keep.tsv","variants.tsv","samples.tsv"))
                assertFalse(Files.exists(out.resolve(name)));
        }
        return out;
    }
    @Test void strictAndRepeatedRs() throws IOException {
        var out=run(0,"mfi",ROW+"s2 rs1 2 A G 0.01 G 0.9\ns3 rs1 3 A G 0.2 G 0.7\n"
                +"s4 rs1 4 A G 0.010000000000000001 G 0.700000000000000001\n","--chrom","22");
        assertEquals(List.of("s1","s4"),Files.readAllLines(out.resolve("extract.txt")));
        var lines=Files.readAllLines(out.resolve("variants.tsv"));
        assertEquals(5,lines.size());
        assertTrue(lines.get(2).endsWith("\tmaf"));
        assertTrue(lines.get(3).endsWith("\tinfo"));
        assertFalse(Files.exists(out.resolve("keep.tsv")));
    }
    @Test void missingStatisticsRemainVisible() throws IOException {
        var out=run(0,"mfi","a rs1 1 A G NA . .\n","--chrom","1");
        assertTrue(Files.readString(out.resolve("variants.tsv")).contains("missing_info,missing_maf"));
        assertEquals(0,Files.size(out.resolve("extract.txt")));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("No variants passed"));
    }
    @Test void absentInput() throws IOException { run(3,"mfi",null,"--chrom","1"); }
    @Test void duplicateSnpId() throws IOException { run(2,"mfi",ROW+ROW,"--chrom","1"); }
    @Test void invalidChromosome() throws IOException { run(2,"mfi",ROW,"--chrom","X"); }
    @ParameterizedTest
    @ValueSource(strings={"0.6 G 1","0.1 G 1.1","0.2 G","-0.2 G 0.9","0.1 T 0.9","0.1 G NaN"})
    void badMetric(String fields) throws IOException { run(2,"mfi","a rs1 1 A G "+fields+"\n","--chrom","1"); }

    // BGEN layout 2 without compression. Three samples have genotypes 0, 1 and 2 respectively.
    private void fixture(String mfi) throws IOException {
        ByteBuffer b=ByteBuffer.allocate(120).order(ByteOrder.LITTLE_ENDIAN);
        b.putInt(20).putInt(20).putInt(1).putInt(3).putInt(0x6e656762).putInt(8);
        for (String s:List.of("s1","rs1","1")) b.putShort((short)s.length()).put(s.getBytes(java.nio.charset.StandardCharsets.US_ASCII));
        b.putInt(1).putShort((short)2).putInt(1).put((byte)'A').putInt(1).put((byte)'G');
        b.putInt(19).putInt(3).putShort((short)2).put(new byte[]{2,2,2,2,2,0,8,-1,0,0,-1,0,0});
        Files.write(dir.resolve("data.bgen"),Arrays.copyOf(b.array(),b.position()));
        Files.writeString(dir.resolve("data.mfi"),mfi);
        Files.writeString(dir.resolve("data.sample"),"ID_1 ID_2 missing\n0 0 0\nF a 0\nF b 0\nF c 0\n");
    }
    private Path qc(int code,String profile,String source,String... flags) throws IOException {
        var args=new ArrayList<>(List.of("--sample",dir.resolve("data.sample").toString(),"--profile",profile,
                "--maf-source",source,"--id-field","rsid"));
        args.addAll(List.of(flags));
        return run(code,"qc","chrom\tbgen\tmfi\n1\tdata.bgen\tdata.mfi\n",args.toArray(String[]::new));
    }
    @Test void dosageAndOxfordIds() throws IOException {
        fixture(ROW.replace("0.1","0.0001"));
        var out=qc(0,"r038-hrc","dosage","--hard-gap","0.1");
        assertEquals(List.of("rs1"),Files.readAllLines(out.resolve("extract.txt")));
        assertEquals(List.of("F\ta","F\tb","F\tc"),Files.readAllLines(out.resolve("keep.tsv")));
        assertTrue(Files.readString(out.resolve("variants.tsv")).contains("\t0.5\t3\t1\t1\t1\t0\t"));
    }
    @Test void panelBoundary() throws IOException {
        fixture(ROW.replace("0.1","0.0001").replace("0.9","0.3"));
        assertTrue(Files.readString(qc(0,"r038-topmed","panel","--hard-gap","0.1")
                .resolve("variants.tsv")).contains("info,maf"));
    }
    @Test void excluded() throws IOException {
        fixture(ROW);
        Path omit=Files.writeString(dir.resolve("omit"),"a\n");
        var out=qc(0,"r040-ukb","panel","--omit",omit.toString());
        assertEquals(List.of("F\tb","F\tc"),Files.readAllLines(out.resolve("keep.tsv")));
        assertTrue(Files.readString(out.resolve("variants.tsv")).contains("\t0.25\t2\tNA\tNA\tNA\tNA\tNA\tkeep"));
    }
    @Test void alleleOrder() throws IOException { fixture(ROW.replace("A G","G A")); qc(2,"r040-ukb","panel"); }
    @Test void additionalMfi() throws IOException { fixture(ROW+ROW); qc(2,"r040-ukb","dosage"); }
    @Test void noHardGap() throws IOException { fixture(ROW); qc(2,"r038-hrc","panel"); }
    @Test void extraGap() throws IOException { fixture(ROW); qc(2,"r040-ukb","dosage","--hard-gap","0.1"); }
}
