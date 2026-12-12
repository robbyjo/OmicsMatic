/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import io.jhdf.HdfFile;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SysviEncodeTest {
    @TempDir Path dir;

    private Path model(boolean layerNorm) throws IOException {
        String schema = """
                {"format":"OmicsMatic-SysVI-mean-v1","genes":["g1","g2"],"matrix":"X","latent_dimensions":2,
                "covariates":[{"name":"age","kind":"continuous"},
                {"name":"sex","kind":"embedding","levels":["f","m"],"weight":"w1"},
                {"name":"batch","kind":"onehot","levels":["A","B"]}],
                "operations":[{"type":"linear","cov":true,"weight":"w0","bias":"w2"},
                {"type":"batch_norm","mean":"w3","var":"w4","weight":"w5","bias":null,"eps":0.01},
                {"type":"relu"},{"type":"linear","cov":false,"weight":"w6","bias":"w7"}]}
                """;
        if (layerNorm) schema=schema.replace("\"bias\":\"w7\"}]", "\"bias\":\"w7\"},{\"type\":\"layer_norm\",\"width\":2,\"eps\":0.01,\"weight\":null,\"bias\":null}]");
        Path path = dir.resolve("encoder.h5");
        try (var h=HdfFile.write(path)) {
            h.putDataset("schema",schema.getBytes(StandardCharsets.UTF_8));
            h.putDataset("w0",new float[][]{{1,2,1,2,3,-3}});
            h.putDataset("w1",new float[][]{{-1},{3}});
            h.putDataset("w2",new float[]{1});
            h.putDataset("w3",new float[]{0});
            h.putDataset("w4",new float[]{3.99f});
            h.putDataset("w5",new float[]{2});
            h.putDataset("w6",new float[][]{{2},{-1}});
            h.putDataset("w7",new float[]{1,2});
        }
        return path;
    }

    private Path query(String layout, String secondGene, String secondBatch, boolean nonfinite) throws IOException {
        Path p=dir.resolve(layout+".h5ad");
        try (var h=HdfFile.write(p)) {
            var obs=h.putGroup("obs");
            obs.putDataset("_index",new String[]{"r","s"});
            obs.putDataset("age",new double[]{1.5,2.0});
            obs.putDataset("sex",new String[]{"m","f"});
            var batch=obs.putGroup("batch");
            batch.putDataset("categories",new String[]{"A",secondBatch});
            batch.putDataset("codes",new int[]{0,1});
            if (layout.equals("expanded")) {
                h.putGroup("var").putDataset("_index",new String[]{secondGene,"background","g1"});
                h.putDataset("X",new float[][]{{2,90,-1},{0,10,1}});
                return p;
            }
            h.putGroup("var").putDataset("_index",new String[]{"g1",secondGene});
            if (layout.equals("dense")) h.putDataset("X",new float[][]{{-1,2},{1,nonfinite ? Float.NaN:0}});
            else {
                var x=h.putGroup("X");
                boolean csr=layout.equals("csr_matrix");
                x.putAttribute("encoding-type",layout);
                x.putAttribute("shape",new int[]{2,2});
                x.putDataset("indptr",new int[]{0,3,4});
                x.putDataset("indices",new int[]{0,0,1,0});
                x.putDataset("data", csr ? new float[]{-.5f,-.5f,2,1}:new float[]{-.5f,-.5f,1,2});
            }
        }
        return p;
    }

    private int run(Path model, Path input, String output) {
        try (var ps=new PrintStream(new ByteArrayOutputStream())) {
            return SysviEncode.run(new String[]{"encode","--input",input.toString(),"--model",model.toString(),
                "--out",dir.resolve(output).toString()},ps,ps);
        }
    }

    @Test void denseCsrCscRecoverTheSamePosteriorIncludingEmbeddingsAndBatchNorm() throws Exception {
        var model=model(false);
        for (String layout: List.of("dense","csr_matrix","csc_matrix","expanded")) {
            var input=query(layout,"g2","B",false);
            assertEquals(0,run(model,input,layout));
            var rows=Files.readAllLines(dir.resolve(layout+"/latent.tsv"));
            assertEquals("cell\tlatent_1\tlatent_2",rows.get(0));
            assertEquals("r\t30.0\t-12.5",rows.get(1));
            assertEquals("s\t1.0\t2.0",rows.get(2));
            assertEquals(2,run(model,input,layout));
        }
    }

    @Test void layerNormUsesPopulationVariancePerCell() throws Exception {
        assertEquals(0,run(model(true),query("dense","g2","B",false),"ln"));
        var rows=Files.readAllLines(dir.resolve("ln/latent.tsv"));
        assertEquals(21.25/Math.sqrt(21.25*21.25+.01),Double.parseDouble(rows.get(1).split("\t")[1]),1e-6);
        assertEquals(-.5/Math.sqrt(.25+.01),Double.parseDouble(rows.get(2).split("\t")[1]),1e-6);
    }

    @Test void rejectsIncompatibleOrMissingInputsWithoutPartialOutputs() throws Exception {
        var model=model(false);
        assertEquals(2,run(model,query("dense","wrong","B",false),"genes"));
        assertEquals(2,run(model,query("csr_matrix","g2","new",false),"unknown"));
        assertEquals(3,run(model,dir.resolve("missing.h5ad"),"missing"));
        for (String name:List.of("genes","unknown","missing")) {
            assertFalse(Files.exists(dir.resolve(name+"/latent.tsv")));
            assertTrue(Files.isRegularFile(dir.resolve(name+"/WARNINGS.md")));
        }
    }
}
