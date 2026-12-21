/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class StarSoloEmptyDropsTest {
    @TempDir Path dir;
    private static final String HEADER="%%MatrixMarket matrix coordinate integer general\n%\n";
    private Path raw() { return dir.resolve("raw"); }
    private Path out(String name) { return dir.resolve(name); }
    private void write(String matrix,int n) throws IOException {
        Files.createDirectory(raw());
        Files.writeString(raw().resolve("matrix.mtx"),HEADER+matrix);
        Files.writeString(raw().resolve("features.tsv"),"g1\ng2\ng3\ng4\ng5\ng6\ng7\n");
        StringBuilder labels=new StringBuilder();
        for (int j=1;j<=n;j++) labels.append("barcode").append(j).append('\n');
        Files.writeString(raw().resolve("barcodes.tsv"),labels);
    }
    private String run(int rc,String name,String... opts) {
        var args=new ArrayList<>(List.of("emptydrops","--raw",raw().toString(),"--out",out(name).toString()));
        args.addAll(List.of(opts));
        var text=new ByteArrayOutputStream();
        try (var stream=new PrintStream(text)) {
            int actual=StarSoloToolsCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(rc,actual,text.toString());
        }
        if (rc!=0 && !name.equals("existing")) assertFalse(Files.exists(out(name).resolve("filtered")));
        return text.toString();
    }
    @Test void measuredTiesEmptyColumnsAndStandaloneOmission() throws Exception {
        write("7 5 4\n7 4 300\n4 2 3\n3 1 3\n1 4 2\n",5);
        assertTrue(run(0,"full").contains("RANK FILTER ONLY"));
        assertEquals("barcode1\nbarcode2\nbarcode4\n",Files.readString(out("full/filtered/barcodes.tsv")));
        String calls=Files.readString(out("full/calls.tsv"));
        assertTrue(calls.contains("barcode1\t1\t1\t3\tINITIAL"));
        assertTrue(calls.contains("barcode3\t3\tNA\t0\tEMPTY"));
        assertTrue(run(0,"old","--mode","standalone").contains("STANDALONE COMPATIBILITY"));
        assertEquals("barcode1\nbarcode2\n",Files.readString(out("old/filtered/barcodes.tsv")));
        assertTrue(Files.readString(out("old/calls.tsv")).contains("barcode4\t4\tNA\t302\tOMITTED_BY_STAR"));
    }
    @Test void gzipReorderedRowsAndNonContiguousColumns() throws Exception {
        write("7 4 3\n5 3 10\n2 1 80\n1 1 40\n",4);
        for (String name:List.of("matrix.mtx","features.tsv","barcodes.tsv")) {
            Path p=raw().resolve(name);
            try (var stream=new GZIPOutputStream(Files.newOutputStream(raw().resolve(name+".gz")))) {
                Files.copy(p,stream);
            }
            Files.delete(p);
        }
        run(0,"existing");
        String matrix=Files.readString(out("existing/filtered/matrix.mtx"));
        assertEquals(HEADER+"7 2 3\n1 1 40\n2 1 80\n5 2 10\n",matrix);
        run(2,"existing");
        assertEquals(matrix,Files.readString(out("existing/filtered/matrix.mtx")));
    }
    @Test void rescuesOnlyAgainstTheCorrectTestingFamily() throws Exception {
        write("7 8 8\n7 1 1000\n7 2 50\n1 3 1\n2 4 2\n3 5 3\n4 6 4\n5 7 5\n6 8 6\n",8);
        String settings="1,1,10,2,8,10,0.01,10,0.01,256";
        run(0,"test","--parameters",settings);
        assertEquals("barcode1\nbarcode2\n",Files.readString(out("test/filtered/barcodes.tsv")));
        assertTrue(Files.readString(out("test/calls.tsv")).contains("barcode2\t2\t1\t50\tRESCUED"));
        run(0,"strict","--parameters",settings.replace(",0.01,256",",0.001,256"));
        assertEquals("barcode1\n",Files.readString(out("strict/filtered/barcodes.tsv")));
    }
    @Test void goodTuringMassAndUnobservedGenes() throws Exception {
        var warnings=new ArrayList<String>();
        double[] weights=StarSoloAmbient.estimate(new int[]{1,2,3,4,5,0,0,0},
                new boolean[]{true,true,true,true,true,true,true,false},warnings);
        assertEquals(1,Arrays.stream(weights).sum(),1e-14);
        assertEquals(1.0/30,weights[5],1e-14);
        assertEquals(weights[5],weights[6]);
        assertEquals(0,weights[7]);
        assertThrows(IOException.class,()->StarSoloAmbient.estimate(new int[]{1,2,3},
                new boolean[]{true,true,true},warnings));
    }
    @Test void unsignedMtStreamsUseCanonicalDoubleOrder() {
        var rng=new StarSoloAmbient.Draws();
        rng.seed(5489);
        assertEquals((3499211612L+581869302L*0x1.0p32)*0x1.0p-64,rng.uniform());
        rng.seed(-1);
        assertEquals((419326371L+479346978L*0x1.0p32)*0x1.0p-64,rng.uniform());
    }
    @Test void invalidSparseInputsDoNotPublishCells() throws Exception {
        write("7 2 2\n1 1 42\n1 1 12\n",2);
        assertTrue(run(2,"duplicate").contains("Duplicate"));
        Files.writeString(raw().resolve("matrix.mtx"),HEADER+"7 2 1\n1 1 2.5\n");
        assertTrue(run(2,"decimal").contains("integer"));
        Files.writeString(raw().resolve("matrix.mtx"),HEADER+"7 2 2\n1 1 2\n");
        assertTrue(run(2,"truncated").contains("Truncated"));
        Files.writeString(raw().resolve("matrix.mtx"),HEADER+"7 2 1\n1 1 2\n");
        Files.writeString(raw().resolve("barcodes.tsv"),"a\na\n");
        assertTrue(run(2,"repeated").contains("duplicate barcode"));
    }
    @Test void missingAndInvalidOptionsAreDistinct() {
        assertTrue(run(3,"missing").contains("SKIP3"));
        assertTrue(run(2,"settings","--parameters","4,5").contains("ten"));
        assertTrue(run(2,"unknown","--mode","other").contains("--mode"));
        assertTrue(run(2,"fdr","--parameters","1,1,10,2,8,10,0.01,10,NaN,256").contains("FDR"));
    }
}
