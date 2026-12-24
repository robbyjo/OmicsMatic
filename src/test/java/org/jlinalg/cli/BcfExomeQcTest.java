/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.tribble.readers.TabixReader;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class BcfExomeQcTest {
    private static final String PAPER = "p154-paper", RELEASE = "deeprvat-1.0.0";
    private static final String REF = "0/0:10:10,0", HET = "0|1:10:5,5", ALT = "1/1:10:0,10";
    private static final String MISSING = "./.:.:.", LOW = "0/0:6:6,0";
    private static final String HEADER = "##fileformat=VCFv4.2\n##reference=GRCh38\n"
            + "##contig=<ID=1,length=248956422>\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "##FORMAT=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">\n"
            + "##FORMAT=<ID=AD,Number=R,Type=Integer,Description=\"Allele depths\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT";
    @TempDir Path dir;

    private static String header(int n) {
        var text = new StringBuilder(HEADER);
        for (int i=0; i<n; i++) text.append("\tS").append(i);
        return text.append('\n').toString();
    }

    private static String row(int n, int pos, String alt, String... first) {
        var calls = new ArrayList<>(Arrays.asList(first));
        while (calls.size() < n) calls.add(REF);
        return "1\t" + pos + "\t.\tA\t" + alt + "\t.\tPASS\t.\tGT:DP:AD\t"
                + String.join("\t",calls) + "\n";
    }

    private void input(String text) throws IOException {
        Files.writeString(dir.resolve("input.vcf"),text);
    }

    private List<String> options(String policy, String dest) {
        var args = new ArrayList<>(List.of("--method","exome-qc","--version","1.10.2",
                "--policy",policy,"--withdrawals","none","--build","GRCh38",
                "--input",dir.resolve("input.vcf").toString(),"--out",dir.resolve(dest).toString()));
        if (policy.equals(PAPER)) args.addAll(List.of("--balance","alt-total"));
        return args;
    }

    private static void change(List<String> args, String option, String value) {
        args.set(args.indexOf(option)+1,value);
    }

    private static void invoke(List<String> args, int expected) {
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes,true,UTF_8)) {
            assertEquals(expected,BcfStudyCli.run(args.toArray(String[]::new),stream,stream),
                    () -> args + "\n" + bytes.toString(UTF_8));
        }
    }

    private Path run(List<String> args) throws IOException {
        invoke(args,0);
        Path out = Path.of(args.get(args.indexOf("--out")+1));
        assertTrue(Files.size(out.resolve("variants.vcf.gz.tbi")) > 0);
        assertFalse(Files.readString(out.resolve("WARNINGS.md")).isBlank());
        return out;
    }

    private static List<String> lines(Path file) throws IOException {
        if (!file.toString().endsWith(".gz")) return Files.readAllLines(file);
        try (var in = new GZIPInputStream(Files.newInputStream(file))) {
            return new String(in.readAllBytes(),UTF_8).lines().toList();
        }
    }

    private static Map<String,String> statuses(Path out, boolean sites) throws IOException {
        var table = lines(out.resolve(sites ? "sites.tsv.gz" : "samples.tsv"));
        var labels = Arrays.asList(table.get(0).split("\t"));
        int key = labels.indexOf(sites ? "pos" : "sample"), status = labels.indexOf("status");
        assertTrue(key >= 0 && status >= 0, table.get(0));
        var result = new LinkedHashMap<String,String>();
        for (String row : table.subList(1,table.size())) {
            var f = row.split("\t",-1);
            assertNull(result.put(f[key],f[status]),"duplicate audit row");
        }
        return result;
    }

    private static List<String[]> vcf(Path out) throws IOException {
        return lines(out.resolve("variants.vcf.gz")).stream().filter(s -> !s.startsWith("##"))
                .map(s -> s.split("\t",-1)).toList();
    }

    private void reject(List<String> args) {
        invoke(args,2);
        for (String file : List.of("sites.tsv.gz","samples.tsv","variants.vcf.gz","variants.vcf.gz.tbi"))
            assertFalse(Files.exists(dir.resolve("out").resolve(file)), file);
    }

    @Test void balanceDefinitionsAndHomozygoteRescueArePolicySpecific() throws IOException {
        input(header(20)
                + row(20,1,"C","0/1:20:17,3")     // 15% of total, 3/17 of reference
                + row(20,2,"AT","0/1:10:9,1")     // 10% of total
                + row(20,3,"AT","0/1:12:10,2")    // 20% of reference
                + row(20,4,"AT","0/1:13:10,3")
                + row(20,5,"C",ALT,"0/1:20:19,1")
                + row(20,6,"G",ALT)
                + row(20,7,"C","0/1:23:20,3"));   // 15% of reference
        assertEquals(List.of("FAIL","FAIL","PASS","PASS","PASS","PASS","FAIL"),
                List.copyOf(statuses(run(options(PAPER,"total")),true).values()));
        var ref = options(PAPER,"ref");
        change(ref,"--balance","alt-ref");
        assertEquals(List.of("PASS","PASS","PASS","PASS","PASS","PASS","FAIL"),
                List.copyOf(statuses(run(ref),true).values()));
        assertEquals(List.of("PASS","FAIL","FAIL","PASS","FAIL","PASS","FAIL"),
                List.copyOf(statuses(run(options(RELEASE,"release")),true).values()));
    }

    @Test void strictSiteMissingnessAndFinalCoverageHaveDifferentBoundaries() throws IOException {
        String atSeven = "0/0:7:7,0";
        input(header(20)
                + row(20,1,"C",HET,MISSING,MISSING)
                + row(20,2,"C",HET,LOW,LOW)
                + row(20,3,"C",HET,atSeven,atSeven)
                + row(20,4,"C",HET,atSeven,atSeven,atSeven)
                + row(20,5,"AT",HET,"0/0:9:9,0","0/0:9:9,0")
                + row(20,6,"AT",HET));
        Path paper = run(options(PAPER,"paper"));
        assertEquals(Map.of("1","FAIL","2","FAIL","3","PASS","4","FAIL","5","FAIL","6","PASS"),
                statuses(paper,true));
        assertEquals(List.of("3","6"),vcf(paper).stream().skip(1).map(a -> a[1]).toList());
        Path release = run(options(RELEASE,"release"));
        assertEquals(Map.of("1","FAIL","2","PASS","3","PASS","4","PASS","5","PASS","6","PASS"),
                statuses(release,true));
    }

    @Test void acrossShardsTenPercentSampleMissingnessPassesOnlyPaperPolicy() throws IOException {
        for (int shard=0; shard<2; shard++) {
            StringBuilder text = new StringBuilder(header(20));
            for (int pos=5*shard+1; pos<=5*shard+5; pos++) {
                String a = pos==1 ? MISSING : REF, b = pos==2 || pos==6 ? MISSING : REF;
                text.append(row(20,pos,"C",HET,a,b));
            }
            Files.writeString(dir.resolve("s"+shard+".vcf"),text);
        }
        Path paths = Files.writeString(dir.resolve("paths.txt"),"s0.vcf\ns1.vcf\n");
        for (String policy : List.of(PAPER,RELEASE)) {
            var opts = options(policy,policy);
            opts.set(opts.indexOf("--input"),"--inputs");
            change(opts,"--inputs",paths.toString());
            Path out = run(opts);
            var samples = statuses(out,false);
            assertEquals(20,samples.size());
            assertEquals("PASS",samples.get("S0"));
            assertEquals(policy.equals(PAPER) ? "PASS" : "FAIL",samples.get("S1"));
            assertEquals("FAIL",samples.get("S2"));
            var rows = vcf(out);
            assertEquals(11,rows.size());
            assertEquals(policy.equals(PAPER),Arrays.asList(rows.get(0)).contains("S1"));
            assertFalse(Arrays.asList(rows.get(0)).contains("S2"));
        }
    }

    @Test void depthMasksRetainPhaseAndOriginalAlleleDepths() throws IOException {
        StringBuilder text = new StringBuilder(header(20));
        text.append(row(20,1,"C",HET,"0/1:6:3,3","1|0:7:3,4"));
        text.append(row(20,2,"AT",HET,REF,"0/1:9:4,5","1|0:10:4,6"));
        text.append(row(20,3,"G",HET,REF,REF,LOW));
        text.append(row(20,4,"C",HET,REF,REF,REF,"0/1:.:7,3"));
        for (int pos=5; pos<=12; pos++) text.append(row(20,pos,"C",HET));
        input(text.toString());
        Path out = run(options(PAPER,"paper"));
        var data = vcf(out);
        assertEquals(13,data.size());
        assertEquals("GT:DP:AD",data.get(1)[8]);
        assertEquals(HET,data.get(1)[9]);
        assertTrue(data.get(1)[10].startsWith("./.:"));
        assertEquals("1|0:7:3,4",data.get(1)[11]);
        assertTrue(data.get(2)[11].startsWith("./.:"));
        assertEquals("1|0:10:4,6",data.get(2)[12]);
        assertTrue(data.get(3)[12].startsWith("./.:"));
        assertTrue(data.get(4)[13].startsWith("./.:"));
        try (var tabix = new TabixReader(out.resolve("variants.vcf.gz").toString())) {
            var rows = tabix.query("1",1,2);
            assertEquals(String.join("\t",data.get(2)), rows.next());
            assertNull(rows.next());
        }
        var release = vcf(run(options(RELEASE,"release")));
        assertTrue(release.get(1)[10].startsWith("./.:"));
        assertTrue(release.get(2)[11].startsWith("./.:"));
        assertEquals(LOW,release.get(3)[12]);
    }

    @Test void withdrawalsStayOutOfPublishedIdentifiersAndNoOverwrite() throws IOException {
        input(header(21).replace("\tS20\n","\tWithdrawnSample\n") + row(21,1,"C",HET));
        var opts = options(PAPER,"out");
        change(opts,"--withdrawals",Files.writeString(dir.resolve("removed.txt"),"WithdrawnSample\n").toString());
        Path out = run(opts);
        assertEquals(20,statuses(out,false).size());
        assertFalse(Files.readString(out.resolve("samples.tsv")).contains("WithdrawnSample"));
        assertFalse(Arrays.asList(vcf(out).get(0)).contains("WithdrawnSample"));
        assertEquals(29,vcf(out).get(1).length);
        byte[] before = Files.readAllBytes(out.resolve("variants.vcf.gz"));
        invoke(opts,2);
        assertArrayEquals(before,Files.readAllBytes(out.resolve("variants.vcf.gz")));
    }

    @Test void strongHardyWeinbergDepartureLeavesEmptyIndexedResult() throws IOException {
        String[] calls = new String[50];
        Arrays.fill(calls,ALT);
        input(header(100)+row(100,1,"C",calls));
        Path out = run(options(PAPER,"out"));
        assertEquals(Map.of("1","FAIL"),statuses(out,true));
        assertEquals(1,vcf(out).size());
    }

    @ParameterizedTest
    @ValueSource(strings={"--balance","--policy","--withdrawals","--version","--build"})
    void requiredOptionsCannotBeInferred(String key) throws IOException {
        input(header(20)+row(20,1,"C",HET));
        var args = options(PAPER,"out");
        int i = args.indexOf(key);
        args.subList(i,i+2).clear();
        reject(args);
    }

    @Test void releaseDoesNotAcceptPaperBalanceOverride() throws IOException {
        input(header(20)+row(20,1,"C",HET));
        var args = options(RELEASE,"out");
        args.addAll(List.of("--balance","alt-ref"));
        reject(args);
    }

    @Test void lateMalformedOrUnsortedInputIsNotPublished() throws IOException {
        input(header(20)+row(20,10,"C",HET)+row(20,9,"G",HET));
        reject(options(PAPER,"out"));
        input(header(20)+row(20,10,"C",HET)+row(20,11,"G","0/2:10:4,6"));
        reject(options(PAPER,"out"));
    }

    @Test void shardsMustHaveIdenticalSampleOrder() throws IOException {
        Files.writeString(dir.resolve("a.vcf"),header(20)+row(20,1,"C",HET));
        Files.writeString(dir.resolve("b.vcf"),header(20).replace("\tS0\tS1\t","\tS1\tS0\t")+row(20,2,"C",HET));
        Path paths = Files.writeString(dir.resolve("shards.txt"),"a.vcf\nb.vcf\n");
        var args = options(PAPER,"out");
        args.set(args.indexOf("--input"),"--inputs");
        change(args,"--inputs",paths.toString());
        reject(args);
    }
}
