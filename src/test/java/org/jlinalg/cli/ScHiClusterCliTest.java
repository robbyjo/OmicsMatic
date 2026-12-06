/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ScHiClusterCliTest {
    @TempDir Path temporary;
    private record Run(int status, String out, String err) { }
    private Run command(Path input, Path destination, String... options) {
        var args = new ArrayList<>(List.of("schicluster","impute","--input",input.toString(),
                "--out",destination.toString()));
        args.addAll(List.of(options));
        var out = new ByteArrayOutputStream();
        var err = new ByteArrayOutputStream();
        try (var stdout = new PrintStream(out); var stderr = new PrintStream(err)) {
            int status = JLinAlgCli.run(args.toArray(String[]::new),stdout,stderr);
            return new Run(status,out.toString(StandardCharsets.UTF_8),err.toString(StandardCharsets.UTF_8));
        }
    }

    /** Independent small Cooler v3 with one undirected edge and one bin having only a diagonal count. */
    private Path cooler() throws IOException {
        return cooler("reference.cool","chrT");
    }

    private Path cooler(String file, String chromosome) throws IOException {
        Path path=temporary.resolve(file);
        try (var hdf=HdfFile.write(path)) {
            hdf.putAttribute("format","HDF5::Cooler"); hdf.putAttribute("format-version",3);
            hdf.putAttribute("bin-type","fixed"); hdf.putAttribute("bin-size",100);
            hdf.putAttribute("storage-mode","symmetric-upper");
            var chroms=hdf.putGroup("chroms"); chroms.putDataset("name",new String[]{chromosome});
            chroms.putDataset("length",new int[]{250});
            var bins=hdf.putGroup("bins"); bins.putDataset("chrom",new int[]{0,0,0});
            bins.putDataset("start",new int[]{0,100,200}); bins.putDataset("end",new int[]{100,200,250});
            var index=hdf.putGroup("indexes"); index.putDataset("chrom_offset",new long[]{0,3});
            index.putDataset("bin1_offset",new long[]{0,1,1,2});
            var pixels=hdf.putGroup("pixels"); pixels.putDataset("bin1_id",new int[]{0,2});
            pixels.putDataset("bin2_id",new int[]{1,2}); pixels.putDataset("count",new int[]{5,7});
        }
        return path;
    }

    @Test void dispatcherReadsStandardCoolerAndKeepsExistingOutputOnRetry() throws Exception {
        Path input=cooler(), output=temporary.resolve("analysis");
        var run=command(input,output,"--rp","1","--pad","0");
        assertEquals(0,run.status(),run.err());
        var product=output.resolve("results/imputed.cool");
        byte[] before=Files.readAllBytes(product);
        try (var hdf=new HdfFile(product.toFile())) {
            assertArrayEquals(new long[]{0,2},(long[])hdf.getDatasetByPath("/pixels/bin1_id").getDataFlat());
            assertArrayEquals(new long[]{1,2},(long[])hdf.getDatasetByPath("/pixels/bin2_id").getDataFlat());
            assertArrayEquals(new float[]{1,1},(float[])hdf.getDatasetByPath("/pixels/count").getDataFlat(),1e-6f);
            assertArrayEquals(new long[]{0,1,1,2},(long[])hdf.getDatasetByPath("/indexes/bin1_offset").getDataFlat());
        }
        assertTrue(Files.readString(output.resolve("results/windows.tsv")).contains("chrT\t0\t3\t0\t0.0\ttrue"));
        assertEquals(2,command(input,output,"--rp","1","--pad","0").status());
        assertArrayEquals(before,Files.readAllBytes(product));
    }

    @Test void missingInputRecordsProminentSkipAndNoResults() throws Exception {
        Path output=temporary.resolve("missing");
        var run=command(temporary.resolve("absent.cool"),output);
        assertEquals(3,run.status(),run.err()); assertTrue(run.err().contains("SKIP3"));
        assertTrue(Files.readString(output.resolve("WARNINGS.md")).contains("Supply a readable input Cooler"));
        assertFalse(Files.exists(output.resolve("results")));
    }

    @Test void cutoffCanProduceAValidZeroPixelCooler() throws Exception {
        Path output=temporary.resolve("empty");
        var run=command(cooler(),output,"--min-cutoff","2");
        assertEquals(0,run.status(),run.err());
        try (var hdf=new HdfFile(output.resolve("results/imputed.cool").toFile())) {
            assertEquals(0,hdf.getDatasetByPath("/pixels/count").getSize());
            assertArrayEquals(new long[]{0,0,0,0},(long[])hdf.getDatasetByPath("/indexes/bin1_offset").getDataFlat());
        }
        Path replay=temporary.resolve("read-empty");
        var reread=command(output.resolve("results/imputed.cool"),replay,"--pad","0","--rp","1");
        assertEquals(0,reread.status(),reread.err());
        try (var hdf=new HdfFile(replay.resolve("results/imputed.cool").toFile())) {
            assertArrayEquals(new long[]{0,1,2},(long[])hdf.getDatasetByPath("/pixels/bin1_id").getDataFlat());
            assertArrayEquals(new long[]{0,1,2},(long[])hdf.getDatasetByPath("/pixels/bin2_id").getDataFlat());
            assertArrayEquals(new float[]{1,1,1},(float[])hdf.getDatasetByPath("/pixels/count").getDataFlat(),1e-6f);
        }
    }

    @Test void malformedOptionAndInconsistentResolutionProduceNoResults() throws Exception {
        Path input=cooler(), unknown=temporary.resolve("unknown"), invalid=temporary.resolve("invalid");
        var badFlag=command(input,unknown,"--unknown-parameter","2");
        assertEquals(2,badFlag.status(),badFlag.err()); assertTrue(badFlag.err().contains("FAIL2"));
        assertFalse(Files.exists(unknown.resolve("results")));
        var mismatch=command(input,invalid,"--resolution","999");
        assertEquals(2,mismatch.status(),mismatch.err());
        assertTrue(Files.readString(invalid.resolve("WARNINGS.md")).contains("differs from Cooler bin-size"));
        assertFalse(Files.exists(invalid.resolve("results")));
        Path nonAscii=temporary.resolve("non-ascii");
        var unicode=command(cooler("unicode.cool","chr\u03b1"),nonAscii);
        assertEquals(2,unicode.status(),unicode.err());
        assertTrue(Files.readString(nonAscii.resolve("WARNINGS.md")).contains("Use ASCII chromosome and assembly names"));
        assertFalse(Files.exists(nonAscii.resolve("results")));
    }
}
