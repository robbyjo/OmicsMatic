/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class GtexAggregateTest {
    @TempDir Path dir;

    private Path sample(String name, String body) throws IOException {
        return Files.writeString(dir.resolve(name),"gene_id\ttranscript_id(s)\texpected_count\tTPM\tFPKM\n"+body);
    }

    private GtexAggregate.Plan plan(List<Path> inputs, int chunk, boolean pq) throws IOException {
        Path list = Files.createTempFile(dir,"inputs",".txt");
        Files.write(list,inputs.stream().map(Path::toString).toList());
        return GtexAggregate.plan(Map.of("rsem-list",list.toString(),"columns","expected_count,TPM",
                "prefix","data","chunk-size",Integer.toString(chunk),"parquet",Boolean.toString(pq)));
    }

    private Path run(GtexAggregate.Plan plan) throws Exception {
        Path out = Files.createTempDirectory(dir,"out");
        GtexAggregate.write(plan,out,Files.createTempDirectory(dir,"scratch"));
        return out;
    }

    private String read(Path out, String metric) throws IOException {
        try (var in = new GZIPInputStream(Files.newInputStream(out.resolve("data.rsem_genes_"+metric+".txt.gz")))) {
            return new String(in.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8);
        }
    }

    @Test void joinsOnFeatureAndPreservesFirstAnnotationsAndSampleOrder() throws Exception {
        var a = sample("S.a.genes.results","g2\tt2\t2.75\t0\t0\ng1\tt1,t3\t1.23456789\t10\t1\n");
        var b = sample("T.genes.results","g1\tdifferent\t5\t6\t7\ng3\tt4\tNaN\t4.123456\t2\n");
        var out = run(plan(List.of(a,b),1,false));
        assertEquals("gene_id\ttranscript_id(s)\tS\tT\ng2\tt2\t2.75\t\ng1\tt1,t3\t1.2346\t5\ng3\t\t\t\n",read(out,"expected_count"));
        assertEquals("gene_id\ttranscript_id(s)\tS\tT\ng2\tt2\t0\t\ng1\tt1,t3\t10\t6\ng3\t\t\t4.1235\n",read(out,"tpm"));
    }

    @Test void repeatsFollowPandasIndexAndHdfChunkRules() throws Exception {
        var a = sample("S.one.genes.results","g\tt\t1\t2\t0\ng\tt\t3\t4\t0\n");
        var b = sample("S.two.genes.results","g\tx\t5\t6\t0\ng\tx\t7\t8\t0\n");
        assertTrue(read(run(plan(List.of(a,b),1,false)),"tpm").endsWith("S\tS\ng\tt\t2\t6\ng\tt\t4\t8\n"));
        assertThrows(IOException.class,() -> run(plan(List.of(a,b),500,false)));
        var c = sample("U.genes.results","q\tt\t1\t2\t3\n");
        assertThrows(IOException.class,() -> run(plan(List.of(a,c),1,false)));
    }

    @Test void parquetKeepsFeatureIndexAndUnroundedFloat32() throws Exception {
        var a = sample("S.genes.results","g\tt\t1.23456789\t4\t2\n");
        var out = run(plan(List.of(a),500,true));
        String file=GtexParquet.literal(out.resolve("data.rsem_genes_expected_count.parquet").toString());
        try (var con = GtexParquet.open();var st = con.createStatement()) {
            try (var rows=st.executeQuery("SELECT * FROM read_parquet("+file+")")) {
                assertTrue(rows.next()); assertEquals("t",rows.getString(1));assertEquals(1.23456789f,rows.getFloat(2));
                assertEquals("g",rows.getString(3));assertFalse(rows.next());
            }
            try (var rows=st.executeQuery("SELECT decode(value) FROM parquet_kv_metadata("+file+") WHERE decode(key)='pandas'")) {
                assertTrue(rows.next());assertTrue(rows.getString(1).contains("\"index_columns\":[\"gene_id\"]"));
            }
        }
    }

    @Test void generalFormatUsesFiveDigitsTiesToEvenAndExponentCutoffs() {
        assertEquals("1.2344",GtexAggregate.format(1.234375f));
        assertEquals("12344",GtexAggregate.format(12344.5f));
        assertEquals("12346",GtexAggregate.format(12345.5f));
        assertEquals("1e+05",GtexAggregate.format(100000f));
        assertEquals("0.0001",GtexAggregate.format(.0001f));
        assertEquals("1e-05",GtexAggregate.format(.00001f));
        assertEquals("-0",GtexAggregate.format(-0.0f));
        assertEquals("",GtexAggregate.format(Float.NaN));
    }

    @Test void isoformPercentageUsesTranscriptIndexAndGeneAnnotation() throws Exception {
        var sample=Files.writeString(dir.resolve("X.isoforms.results"),"transcript_id\tgene_id\tIsoPct\nT1\tG1\t80.01\nT2\tG1\t19.99\n");
        var list=Files.write(dir.resolve("files"),List.of(sample.toString()));
        var plan=GtexAggregate.plan(Map.of("rsem-list",list.toString(),"columns","IsoPct"));
        var out=run(plan);
        try(var in=new GZIPInputStream(Files.newInputStream(out.resolve("gtex.rsem_transcripts_isopct.txt.gz")))) {
            assertEquals("transcript_id\tgene_id\tX\nT1\tG1\t80.01\nT2\tG1\t19.99\n",new String(in.readAllBytes()));
        }
    }
}
