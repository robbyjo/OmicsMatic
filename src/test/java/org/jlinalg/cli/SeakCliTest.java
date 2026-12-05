/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SeakCliTest {
    @TempDir Path dir;

    private Path write(String name, String content) throws IOException {
        return Files.writeString(dir.resolve(name), content);
    }
    private int run(String op, String out, String... options) {
        var args = new ArrayList<>(List.of(op,"--out",dir.resolve(out).toString()));
        args.addAll(List.of(options));
        try (var stream = new PrintStream(new ByteArrayOutputStream())) {
            return SeakCli.run(args.toArray(String[]::new),stream,stream);
        }
    }
    private Path samples() throws IOException {
        return write("samples.tsv","sample_id\tphenotype\tage\ns1\t1\t0\ns2\t4\t1\ns3\t4\t0\ns4\t7\t1\ns5\t11\t0\ns6\t12\t1\ns7\tNA\tNA\n");
    }
    private Path scores() throws IOException {
        return write("scores.tsv","sample_id\tA\tB\ns6\t5\t1\ns5\t4\t1\ns4\t3\t0\ns3\t2\t2\ns2\t1\t0\ns1\t0\t2\ns7\tNA\tNA\n");
    }
    private List<List<String>> result(String stage) throws IOException {
        Path path=dir.resolve(stage+"/results/tests.tsv");
        var rows=new ArrayList<List<String>>();
        var lines=Files.readAllLines(path);
        for (int i=1;i<lines.size();i++) rows.add(DelimitedData.parse(lines.get(i),'\t',i+1,path));
        return rows;
    }
    @Test void matchesUnorderedSampleIdsToObservedPhenotypes() throws IOException {
        assertEquals(0,run("test-native","ok","--samples",samples().toString(),"--scores",scores().toString()));
        var rows=result("ok");
        assertEquals(List.of("A","B"),rows.stream().map(x->x.get(0)).toList());
        assertEquals("6",rows.get(0).get(1));
        assertEquals(39.5/17.5, Double.parseDouble(rows.get(0).get(10)),1e-13);
        assertEquals("reported",rows.get(0).get(12));
        assertTrue(Files.readString(dir.resolve("ok/WARNINGS.md")).contains("missing phenotype"));
    }
    @Test void scopesConditioningVariantsAndDistinguishesBothKernels() throws IOException {
        Path s=samples(),g=scores(),groups=write("sets.tsv","set_id\tfeature_id\tweight\nL\tA\t2\nL\tB\t-1\nM\tB\t1\n");
        Path cond=write("cond.tsv","sample_id\tv\ns1\t1\ns2\t1\ns3\t0\ns4\t0\ns5\t0\ns6\t1\ns7\t0\n");
        Path map=write("map.tsv","set_id\tfeature_id\nL\tv\n");
        for (String k:List.of("linear","burden"))
            assertEquals(0,run("test-native",k,"--samples",s.toString(),"--scores",g.toString(),"--sets",groups.toString(),
                    "--condition",cond.toString(),"--condition-sets",map.toString(),"--kernel",k));
        var lin=result("linear");
        assertEquals("covariate",lin.get(0).get(6));
        assertEquals("none",lin.get(1).get(6));
        assertEquals("NA",lin.get(0).get(10));
        assertNotEquals(lin.get(0).get(7),result("burden").get(0).get(7));
        assertEquals(lin.get(1).get(8),result("burden").get(1).get(8));
        assertTrue(Files.readString(dir.resolve("linear/WARNINGS.md")).contains("no mapped"));
    }
    @Test void skipsMissingInputsOrRuntimeAndFailsUnsupportedModelWithAction() throws IOException {
        Path s=samples(),g=scores();
        assertEquals(3,run("test-native","missing","--samples",s.toString(),"--scores",dir.resolve("x").toString()));
        assertEquals(3,run("test","runtime","--samples",s.toString(),"--scores",g.toString(),"--python",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("runtime/WARNINGS.md")).contains("SEAK_PYTHON"));
        assertEquals(2,run("test-native","bad","--samples",s.toString(),"--scores",g.toString(),"--trait","binary","--condition",g.toString(),"--condition-mode","g2"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("covariate"));
        assertFalse(Files.exists(dir.resolve("bad/results")));
    }
    @Test void retainsNumericallyUnreportableRowsAndPreservesExistingDestination() throws IOException {
        Path s=write("tiny.tsv","sample_id\tphenotype\tage\ns1\t1\t1\ns2\t2\t2\n");
        Path g=write("tiny-g.tsv","sample_id\tA\ns1\t1\ns2\t2\n");
        assertEquals(2,run("test-native","diagnostic","--samples",s.toString(),"--scores",g.toString(),"--covariates","age"));
        var text=Files.readString(dir.resolve("diagnostic/WARNINGS.md"));
        assertTrue(text.startsWith("FAIL2. UNREPORTABLE ANALYSIS"));
        assertEquals("unreportable",result("diagnostic").get(0).get(12));
        assertEquals(2,run("test-native","diagnostic","--samples",s.toString(),"--scores",g.toString()));
        assertEquals(text,Files.readString(dir.resolve("diagnostic/WARNINGS.md")));
    }
    @Test void verifiesEverySampleAndEveryConditionMapping() throws IOException {
        Path s=samples(),g=scores();
        Path incomplete=write("bad-g.tsv","sample_id\tA\ns1\t1\ns2\t2\n");
        assertEquals(2,run("test-native","missing-id","--samples",s.toString(),"--scores",incomplete.toString()));
        Path map=write("bad-map.tsv","set_id\tfeature_id\nunknown\tA\n");
        assertEquals(2,run("test-native","bad-map","--samples",s.toString(),"--scores",g.toString(),"--condition",g.toString(),"--condition-sets",map.toString()));
        assertFalse(Files.exists(dir.resolve("bad-map/results")));
    }
    @Test void matchesDeepRvatNpyAxesAndDetectsChangedScores() throws IOException {
        Path s=samples(),g=scores(),run=Files.createDirectory(dir.resolve("deep")),d=Files.createDirectory(run.resolve("results"));
        Files.writeString(d.resolve("samples.tsv"),"sample_id\ns6\ns5\ns4\ns3\ns2\ns1\ns7\n");
        Files.writeString(d.resolve("genes.tsv"),"gene_id\nA\nB\n");
        String desc="{'descr': '<f4', 'fortran_order': False, 'shape': (7, 2), }";
        byte[] header=(desc+" ".repeat(Math.floorMod(-11-desc.length(),64))+"\n").getBytes(StandardCharsets.US_ASCII);
        var buf=ByteBuffer.allocate(10+header.length+14*4).order(ByteOrder.LITTLE_ENDIAN);
        buf.put((byte)0x93).put("NUMPY".getBytes(StandardCharsets.US_ASCII)).put((byte)1).put((byte)0).putShort((short)header.length).put(header);
        for(float v:new float[]{5,1,4,1,3,0,2,2,1,0,0,2,Float.NaN,Float.NaN})buf.putFloat(v);
        Files.write(d.resolve("mean-burden.npy"),buf.array());
        var hashes=new LinkedHashMap<String,String>();for(String f:List.of("samples.tsv","genes.tsv","mean-burden.npy"))hashes.put(f,FollowupSupport.hash(d.resolve(f)));
        Files.writeString(d.resolve("run.json"),RegenieRuntime.json(Map.of("operation","score","status","completed","grouping","source","outputs_sha256",hashes)));
        assertEquals(0,run("test-native","from-deep","--samples",s.toString(),"--deeprvat",run.toString()));
        assertEquals(0,run("test-native","from-tsv","--samples",s.toString(),"--scores",g.toString()));
        assertEquals(result("from-tsv"),result("from-deep"));
        Files.writeString(d.resolve("genes.tsv"),"gene_id\nC\nB\n");
        assertEquals(2,run("test-native","stale","--samples",s.toString(),"--deeprvat",d.toString()));
        assertTrue(Files.readString(dir.resolve("stale/WARNINGS.md")).contains("checksum mismatch"));
    }
    @Test void transposesLabeledNativeMeansAndRejectsGeneOrderChanges() throws IOException {
        StringBuilder data=new StringBuilder("sample_id\tgene_id");
        for(int j=0;j<30;j++)data.append("\trepeat_").append(j);
        data.append("\tmean\n");
        int value=0;
        for(String sample:List.of("s2","s1"))for(String gene:List.of("G2","G1"))
            data.append(sample).append('\t').append(gene).append("\t0".repeat(30)).append('\t').append(++value).append('\n');
        Path in=write("native.tsv",data.toString()),out=dir.resolve("means.tsv");
        SeakDeepRvat.transpose(in,out,2,2,"source");
        assertEquals(List.of("sample_id\tG2\tG1","s2\t1\t2","s1\t3\t4"),Files.readAllLines(out));
        Files.writeString(in,data.toString().replace("s1\tG2","s1\twrong"));
        assertThrows(IOException.class,()->SeakDeepRvat.transpose(in,dir.resolve("new.tsv"),2,2,"source"));
    }
}
