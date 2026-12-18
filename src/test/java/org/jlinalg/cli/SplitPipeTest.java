/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import java.io.*;
import java.nio.file.*;
import java.util.zip.GZIPOutputStream;

import static org.junit.jupiter.api.Assertions.*;

class SplitPipeTest {
    @TempDir Path dir;

    private Path example(String select) throws IOException {
        Path dest=dir.resolve("result");
        Path genes=dir.resolve("genes.csv"), cells=dir.resolve("cells.csv.gz");
        Path matrix=dir.resolve("source.mtx");
        Files.writeString(genes,",gene_id,gene_name,genome\n0,EN1,\"a,b\",hg38\n1,EN2,\"a,b\",hg38\n");
        try (var zip=new GZIPOutputStream(Files.newOutputStream(cells))) {
            zip.write(("cell_barcode,sample,species,tscp_count,gene_count\n"
                    +"x,A,hg38,1000,2\ny,B,hg38,0,0\nz,A,hg38,201,9\n").getBytes(java.nio.charset.StandardCharsets.UTF_8));
        }
        Files.writeString(matrix,"%%MatrixMarket matrix coordinate integer general\n3 2 4\n1 1 400\n1 2 600\n2 2 0\n3 1 200\n");
        String[] args={"dge","--matrix",matrix.toString(),"--genes",genes.toString(),"--cells",cells.toString(),
                "--sample",select,"--out",dest.toString()};
        assertEquals(0,SplitPipeCli.run(args));
        return dest;
    }

    @Test void conversionAndSelection() throws IOException {
        Path dest=example("A");
        assertEquals("x\nz\n",Files.readString(dest.resolve("barcodes.tsv")));
        assertEquals("0\tEN1\ta,b\thg38\n1\tEN2\ta,b\thg38\n",Files.readString(dest.resolve("genes.tsv")));
        assertTrue(Files.readString(dest.resolve("matrix.mtx")).endsWith("2 2 3\n1 1 400\n2 1 600\n1 2 200\n"));
        assertTrue(Files.readString(dest.resolve("features.tsv")).contains("EN1\ta,b\thg38\t600\t2\n"));
        assertTrue(Files.readString(dest.resolve("samples.tsv")).contains("A\t2\t1200\t600\t1.5\t1\nB\t1\t0\t0\t0\t0\n"));
        assertTrue(Files.readString(dest.resolve("knee.tsv")).endsWith("0\tx\t1000\n1\tz\t200\n2\ty\t0\n"));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("1 molecule totals and 1 detected"));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("completed"));
    }

    @Test void unmatchedSampleIsExplicit() throws IOException {
        Path dest=example("missing");
        assertEquals(0,Files.size(dest.resolve("barcodes.tsv")));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("NO_RESULT"));
    }

    @Test void invalidMetadataDoesNotPublishPartialData() throws IOException {
        example("A");
        for (String body:new String[]{"bc_index\nx\nx\nz\n","bc_wells,cell_barcode\nx,y\n",
                "bc_index\n\"x\n","bc_index\na\tb\n","bc_index\n y\n","bc_index,umi_count\nx,-1\ny,2\nz,5\n"}) {
            Path meta=Files.writeString(dir.resolve("bad.csv"),body);
            Path dest=dir.resolve("invalid-"+body.hashCode());
            assertEquals(2,SplitPipeCli.run(new String[]{"dge","--matrix",dir.resolve("source.mtx").toString(),
                    "--cells",meta.toString(),"--genes",dir.resolve("genes.csv").toString(),"--out",dest.toString()}));
            assertFalse(Files.exists(dest.resolve("matrix.mtx")));
            assertFalse(Files.exists(dest.resolve("genes.tsv")));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("FAIL2"));
        }
    }

    @Test void missingTableIsSkipped() throws IOException {
        Path dest=dir.resolve("skip");
        String[] cmd={"qc","--input",dir.resolve("missing").toString(),"--out",dest.toString()};
        assertEquals(3,SplitPipeCli.run(cmd));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
        assertEquals(2,SplitPipeCli.run(cmd));
        assertEquals(0,SplitPipeCli.run(new String[]{"--help"}));
        assertEquals(2,SplitPipeCli.run(new String[]{"dge","--input","table"}));
    }
}
