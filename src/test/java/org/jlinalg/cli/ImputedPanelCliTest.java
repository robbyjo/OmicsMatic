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
            for (String name:List.of("extract.txt","keep.tsv","variants.tsv","samples.tsv","panel-bridge.tsv"))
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
        assertFalse(Files.exists(out.resolve("panel-bridge.tsv")));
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
    private static final String HEADER="chrom\tvariants\tbgen_sha256\tmfi_sha256\tprofile\tid_field\tmaf_source"
            +"\tsample_sha256\tsamples_sha256\tvariants_sha256\tkeep_sha256\textract_sha256";
    private static String hash(Path file) throws IOException {
        try {
            return HexFormat.of().formatHex(java.security.MessageDigest.getInstance("SHA-256").digest(Files.readAllBytes(file)));
        } catch (java.security.NoSuchAlgorithmException e) {
            throw new AssertionError(e);
        }
    }
    private String bridgeRow(Path out,String shard,String chrom,int variants,String profile,String field,
                             String maf,boolean sample) throws IOException {
        return String.join("\t",chrom,Integer.toString(variants),hash(dir.resolve(shard+".bgen")),
                hash(dir.resolve(shard+".mfi")),profile,field,maf,sample?hash(dir.resolve("data.sample")):"NA",
                hash(out.resolve("samples.tsv")),hash(out.resolve("variants.tsv")),
                hash(out.resolve("keep.tsv")),hash(out.resolve("extract.txt")));
    }
    @Test void dosageAndOxfordIds() throws IOException {
        fixture(ROW.replace("0.1","0.0001"));
        var out=qc(0,"r038-hrc","dosage","--hard-gap","0.1");
        assertEquals(List.of("rs1"),Files.readAllLines(out.resolve("extract.txt")));
        assertEquals(List.of("F\ta","F\tb","F\tc"),Files.readAllLines(out.resolve("keep.tsv")));
        assertTrue(Files.readString(out.resolve("variants.tsv")).contains("\t0.5\t3\t1\t1\t1\t0\t"));
        assertEquals(List.of(HEADER,bridgeRow(out,"data","1",1,"r038-hrc","rsid","dosage",true)),
                Files.readAllLines(out.resolve("panel-bridge.tsv")));
    }
    @Test void panelBoundary() throws IOException {
        fixture(ROW.replace("0.1","0.0001").replace("0.9","0.3"));
        Path out=qc(0,"r038-topmed","panel","--hard-gap","0.1");
        assertTrue(Files.readString(out.resolve("variants.tsv")).contains("info,maf"));
        assertEquals(0,Files.size(out.resolve("extract.txt")));
        assertEquals(List.of(HEADER,bridgeRow(out,"data","1",1,"r038-topmed","rsid","panel",true)),
                Files.readAllLines(out.resolve("panel-bridge.tsv")));
    }
    @Test void excluded() throws IOException {
        fixture(ROW);
        Path omit=Files.writeString(dir.resolve("omit"),"a\n");
        var out=qc(0,"r040-ukb","panel","--omit",omit.toString());
        assertEquals(List.of("F\tb","F\tc"),Files.readAllLines(out.resolve("keep.tsv")));
        assertTrue(Files.readString(out.resolve("variants.tsv")).contains("\t0.25\t2\tNA\tNA\tNA\tNA\tNA\tkeep"));
        assertEquals(List.of(HEADER,bridgeRow(out,"data","1",1,"r040-ukb","rsid","panel",true)),
                Files.readAllLines(out.resolve("panel-bridge.tsv")));
    }
    private void embedded(List<String> samples) throws Exception {
        var markers=new ArrayList<BgenLayout2.Variant>();
        for (int j=2;j<=5;j++) markers.add(new BgenLayout2.Variant("s"+j,"rs"+j,"2",j,"A","G"));
        BgenLayout2.write(dir.resolve("extra.bgen"),samples,markers,"",8,"zlib",false,(index,block)-> {
            block.add(1,0,0);
            block.add(128.0 / 255,127.0 / 255,0);
            block.add(0,0,1);
        });
        Files.writeString(dir.resolve("extra.mfi"),"s2 rs2 2 A G NA . 0.700000000000000001\n"
                +"s3 rs3 3 A G 0 G 0.70\ns4 rs4 4 A G NA NA .\ns5 rs5 5 A G 0.00001 G 0.8\n");
    }
    @Test void p250StrictInfoIgnoresMafAndRetainsManifestOrder() throws Exception {
        fixture(ROW.replace("0.1","0"));
        embedded(List.of("F_a","F_b","F_c"));
        Path omit=Files.writeString(dir.resolve("omit"),"a\n");
        Path out=run(0,"qc","chrom\tbgen\tmfi\n2\textra.bgen\textra.mfi\n1\tdata.bgen\tdata.mfi\n",
                "--profile","p250-ukb","--id-field","snpid","--sample",dir.resolve("data.sample").toString(),
                "--omit",omit.toString());
        assertEquals(List.of("s2","s5","s1"),Files.readAllLines(out.resolve("extract.txt")));
        assertEquals(List.of("F\tb","F\tc"),Files.readAllLines(out.resolve("keep.tsv")));
        assertEquals(List.of(HEADER,bridgeRow(out,"extra","2",4,"p250-ukb","snpid","none",true),
                bridgeRow(out,"data","1",1,"p250-ukb","snpid","none",true)),
                Files.readAllLines(out.resolve("panel-bridge.tsv")));
        var lines=Files.readAllLines(out.resolve("variants.tsv"));
        assertTrue(lines.get(1).endsWith("\t2\tNA\tNA\tNA\tNA\tNA\tkeep"));
        assertTrue(lines.get(2).endsWith("\tinfo"));
        assertTrue(lines.get(3).endsWith("\tmissing_info"));
        String warning=Files.readString(out.resolve("WARNINGS.md"));
        for (String flag:List.of("bt-java","--min-mac 400","--correction firth-approx","--p-threshold"))
            assertTrue(warning.contains(flag));
    }
    @Test void embeddedOnlyHasNoSampleFileHash() throws Exception {
        embedded(List.of("a","b","c"));
        Path out=run(0,"qc","chrom\tbgen\tmfi\n2\textra.bgen\textra.mfi\n",
                "--profile","p250-ukb","--id-field","rsid");
        assertEquals(List.of("rs2","rs5"),Files.readAllLines(out.resolve("extract.txt")));
        assertEquals(List.of(HEADER,bridgeRow(out,"extra","2",4,"p250-ukb","rsid","none",false)),
                Files.readAllLines(out.resolve("panel-bridge.tsv")));
    }
    @Test void rejectMixedPairedAndIndividualIds() throws Exception {
        fixture(ROW);
        embedded(List.of("F_a","b","F_c"));
        run(2,"qc","chrom\tbgen\tmfi\n2\textra.bgen\textra.mfi\n",
                "--profile","p250-ukb","--id-field","rsid","--sample",dir.resolve("data.sample").toString());
    }
    @Test void p250NoEligibleParticipantsSkips() throws IOException {
        fixture(ROW);
        Path omit=Files.writeString(dir.resolve("omit"),"a\nb\nc\n");
        run(3,"qc","chrom\tbgen\tmfi\n1\tdata.bgen\tdata.mfi\n",
                "--profile","p250-ukb","--id-field","rsid","--sample",dir.resolve("data.sample").toString(),
                "--omit",omit.toString());
    }
    @Test void p250RejectsMafOption() throws IOException {
        fixture(ROW);
        qc(2,"p250-ukb","dosage");
    }
    @Test void p250RejectsHardGap() throws IOException {
        fixture(ROW);
        run(2,"qc","chrom\tbgen\tmfi\n1\tdata.bgen\tdata.mfi\n",
                "--profile","p250-ukb","--id-field","rsid","--sample",dir.resolve("data.sample").toString(),
                "--hard-gap","0.1");
    }
    @Test void alleleOrder() throws IOException { fixture(ROW.replace("A G","G A")); qc(2,"r040-ukb","panel"); }
    @Test void additionalMfi() throws IOException { fixture(ROW+ROW); qc(2,"r040-ukb","dosage"); }
    @Test void noHardGap() throws IOException { fixture(ROW); qc(2,"r038-hrc","panel"); }
    @Test void extraGap() throws IOException { fixture(ROW); qc(2,"r040-ukb","dosage","--hard-gap","0.1"); }
}
