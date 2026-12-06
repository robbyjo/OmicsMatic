/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import io.jhdf.HdfFile;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPInputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class SawCellSummaryTest {
    @TempDir Path dir;

    private Path file(String encoding,double[] values,int[] indices,long[] pointers) throws IOException {
        Path p=dir.resolve("cells.h5ad");
        try (var h=HdfFile.write(p)) {
            var obs=h.putGroup("obs"); obs.putDataset("_index",new String[]{"a","b","c"});
            obs.putDataset("x",new int[]{1,1,5}); obs.putDataset("y",new int[]{2,2,9});
            var var=h.putGroup("var"); var.putDataset("_index",new String[]{"G","G"});
            var obsm=h.putGroup("obsm"); obsm.putDataset("spatial",new double[][]{{1,2},{1,2},{5,9}});
            var x=h.putGroup("X"); x.putAttribute("encoding-type",encoding); x.putAttribute("shape",new int[]{3,2});
            x.putDataset("data",values); x.putDataset("indices",indices); x.putDataset("indptr",pointers);
            var raw=h.putGroup("raw");
            raw.putGroup("var").putDataset("_index",new String[]{"H"});
            raw.putDataset("X",new int[][]{{0},{7},{6}});
        }
        return p;
    }

    private int run(Path p,String out,String... options) {
        var a=new ArrayList<>(List.of("saw","cell-summary","--h5ad",p.toString(),"--out",dir.resolve(out).toString()));
        a.addAll(List.of(options));
        return JLinAlgCli.run(a.toArray(String[]::new),System.out,System.err);
    }

    @Test void csrAggregatesDuplicatesAndPreservesCoincidentCellsAndRepeatedGeneLabels() throws IOException {
        Path p=file("csr_matrix",new double[]{2,0,3,4,1},new int[]{1,0,1,0,1},new long[]{0,3,3,5});
        assertEquals(0,run(p,"out","--export-matrix","true"));
        assertEquals(List.of("cell_index\tcell_id\tx\ty\tdetected_genes\tumi_count","0\ta\t1.0\t2.0\t1\t5",
            "1\tb\t1.0\t2.0\t0\t0","2\tc\t5.0\t9.0\t2\t5"),Files.readAllLines(dir.resolve("out/cells.tsv")));
        assertEquals(List.of("gene_index\tgene_id\tdetected_cells\tumi_count","0\tG\t1\t4","1\tG\t2\t6"),
            Files.readAllLines(dir.resolve("out/genes.tsv")));
        try (var zipped=new GZIPInputStream(Files.newInputStream(dir.resolve("out/expression.tsv.gz")))) {
            assertEquals("cell_index\tgene_index\tumi_count\n0\t1\t5\n2\t0\t4\n2\t1\t1\n",
                new String(zipped.readAllBytes(),java.nio.charset.StandardCharsets.UTF_8));
        }
        assertEquals(2,run(p,"out"));
    }

    @Test void cscPreservesEmptyCellsAndRawDenseUsesItsOwnGeneAxis() throws IOException {
        Path p=file("csc_matrix",new double[]{4,2,3,1},new int[]{2,0,0,2},new long[]{0,1,4});
        assertEquals(0,run(p,"csc","--x-column","x","--y-column","y"));
        assertTrue(Files.readString(dir.resolve("csc/genes.tsv")).contains("1\tG\t2\t6"));
        assertEquals(0,run(p,"raw","--matrix","raw/X"));
        assertTrue(Files.readString(dir.resolve("raw/genes.tsv")).contains("0\tH\t2\t13"));
    }

    @Test void transformedCountsProduceActionableFailureAndNoScientificTables() throws IOException {
        Path p=file("csr_matrix",new double[]{0.4},new int[]{0},new long[]{0,1,1,1});
        assertEquals(2,run(p,"bad","--export-matrix","true"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("original UMI matrix"));
        assertFalse(Files.exists(dir.resolve("bad/expression.tsv.gz")));
        assertFalse(Files.exists(dir.resolve("bad/cells.tsv")));
    }

    @Test void refusesInconsistentSparsePointers() throws IOException {
        Path p=file("csr_matrix",new double[]{2,3},new int[]{0,1},new long[]{0,2,1,2});
        assertEquals(2,run(p,"bad"));
        assertTrue(Files.readString(dir.resolve("bad/WARNINGS.md")).contains("sparse pointer"));
    }

    @Test void cellBinRetainsUnsignedOverflowAndEmptyCellAndSignedCoordinates() throws Exception {
        Path p=Path.of(getClass().getResource("/saw/cellbin-unsigned.gef").toURI()), out=dir.resolve("gef");
        assertEquals(0,JLinAlgCli.run(new String[]{"saw","cell-summary","--gef",p.toString(),"--out",out.toString()},
            System.out,System.err));
        var cells=Files.readAllLines(out.resolve("cells.tsv"));
        assertEquals("0\t12\t-2.0\t1.0\t2\t65537\t2\t1\t2\t5",cells.get(1));
        assertEquals("1\t13\t-2.0\t1.0\t0\t0\t0\t0\t0\t2",cells.get(2));
        assertTrue(Files.readString(out.resolve("genes.tsv")).contains("0\tG1\t2\t65540\tSAME\t2\t65540"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 cells and 0 genes"));
    }

    @Test void inconsistentVendorMaskSerialIsReportedBeforeRunningOriginal() throws IOException {
        Path mask=Files.writeString(dir.resolve("C02533C1.barcodeToPos.h5"),"test"), out=dir.resolve("wrong-chip");
        Path r1=Files.writeString(dir.resolve("R1.fq.gz"),"one"), r2=Files.writeString(dir.resolve("R2.fq.gz"),"two");
        assertEquals(2,JLinAlgCli.run(new String[]{"saw","map-count-original","--read1",r1.toString(),"--read2",r2.toString(),
            "--annotation",mask.toString(),"--mask",mask.toString(),"--chip","C02533C2","--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("identifies chip C02533C1"));
        assertFalse(Files.exists(out.resolve("raw.gef")));
    }

    @Test void originalTissueCanReachRuntimeWithoutBarcodeReadCounts() throws IOException {
        Path gef=Files.writeString(dir.resolve("raw.gef"),"fixture"), out=dir.resolve("tissue");
        assertEquals(3,JLinAlgCli.run(new String[]{"saw","tissue-original","--input",gef.toString(),"--chip","sample",
            "--runtime-dir",dir.resolve("absent").toString(),"--out",out.toString()},System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--runtime-dir"));
    }

    @Test void originalMissingRuntimeGivesSkipAndRecoveryAction() throws IOException {
        Path bam=Files.writeString(dir.resolve("input.bam"),"test"), gtf=Files.writeString(dir.resolve("in.gtf"),"test");
        Path out=dir.resolve("original");
        assertEquals(3,JLinAlgCli.run(new String[]{"saw","count-original","--bam",bam.toString(),"--annotation",
            gtf.toString(),"--chip","example","--runtime-dir",dir.resolve("absent").toString(),"--out",out.toString()},
            System.out,System.err));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--runtime-dir"));
    }
}