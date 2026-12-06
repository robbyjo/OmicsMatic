/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import htsjdk.tribble.readers.TabixReader;

class GtexPrepareExpressionTest {
    @TempDir Path root;

    private Path text(String name, String value) throws IOException {
        return Files.writeString(root.resolve(name),value);
    }

    private static String transcript(String chr,int start,int end,String strand,String gene) {
        return chr+"\ta\ttranscript\t"+start+"\t"+end+"\t.\t"+strand+"\t.\tgene_id \""+gene+"\"; gene_name \""+gene+"\";\n";
    }

    private Map<String,String> options() throws IOException {
        String header = "#1.2\n4\t3\nName\tDescription\tS3\tS1\tS2\n";
        Path counts = text("counts.gct",header+"b\tB\t6\t10\t0\na\tA\t8\t11\t10\nz\tZ\t1000\t0\t0\ny\tY\t6\t12\t1\n");
        Path tpm = text("tpm.gct",header+"b\tB\t0.1\t0.1\t0\na\tA\t2.0\t0.2\t3\nz\tZ\t0\t0\t0\ny\tY\t4\t0.4\t0\n");
        Path gtf = text("g.gtf",transcript("chrX",31,40,"-","b")+transcript("chr10",5,9,"+","a")+
                transcript("chr2",2,3,"+","b")+transcript("chr2",8,12,"-","b")+transcript("chrM",7,8,"+","y")+
                transcript("chr2",10,13,"+","z").replace("\ttranscript\t","\tgene\t"));
        return new HashMap<>(Map.of("tpm",tpm.toString(),"counts",counts.toString(),"gtf",gtf.toString(),
                "sample-to-participant",text("map.tsv","S1\t001\nS2\t002\nS3\t003\n").toString(),
                "sample-ids",text("samples.txt","S1\nS3\n").toString(),"sample-frac-threshold","1","normalization-method","qn"));
    }

    @Test void originalGctSubsetOrderInclusiveFiltersTranscriptTssAndTabix() throws Exception {
        var o = options();
        var summary = GtexPrepareExpression.write(o,root);
        assertEquals(3,summary.get("filtered_genes"));
        assertEquals(4,summary.get("output_rows"));
        Path bed = root.resolve("gtex.expression.bed.gz");
        List<String> lines;
        try (var reader = GtexPrepMatrix.reader(bed)) { lines = reader.lines().toList(); }
        assertEquals("#chr\tstart\tend\tgene_id\t003\t001",lines.get(0));
        assertEquals(List.of("chr2\t1\t2\tb","chr2\t11\t12\tb","chr10\t4\t5\ta","chrX\t39\t40\tb"),
                lines.subList(1,lines.size()).stream().map(s -> String.join("\t",Arrays.copyOf(s.split("\t"),4))).toList());
        try (var tabix = new TabixReader(bed.toString())) {
            var rows = tabix.query("chr2",11,12);
            assertEquals(lines.get(2),rows.next());
            assertNull(rows.next());
        }
    }

    @Test void pyqtlTieMedianDtypeAndInverseNormalRanks() {
        double[][] floating = {{1,2},{1,6},{1,12},{9,100}}, integers = {{1,2},{1,6},{1,12},{9,100}};
        GtexPrepNormalization.quantiles(floating,2,GtexPrepNormalization.Storage.DOUBLE);
        GtexPrepNormalization.quantiles(integers,2,GtexPrepNormalization.Storage.INTEGER);
        assertArrayEquals(new double[]{3.5,1.5},floating[0]);
        assertArrayEquals(new double[]{3.5,3.5},floating[1]);
        assertArrayEquals(new double[]{3,1},integers[0]);
        assertArrayEquals(new double[]{3,6},integers[2]);
        double[][] tied = {{4,4,1,8},{Double.NaN,1,2,3}};
        GtexPrepNormalization.inverseNormal(tied,4);
        assertArrayEquals(new double[]{0,0,-.8416212335729142,.8416212335729142},tied[0],1e-14);
        assertTrue(Arrays.stream(tied[1]).allMatch(Double::isNaN));
    }

    @Test void tmmUsesAllGenesAndPreservesUndefinedFactors() {
        assertArrayEquals(new double[]{10,20,40},GtexPrepNormalization.effectiveLibraries(
                new double[][]{{1,2,4},{3,6,12},{6,12,24},{0,0,0}},3),1e-12);
        assertTrue(Arrays.stream(GtexPrepNormalization.effectiveLibraries(new double[][]{{4,0},{0,4}},2)).allMatch(Double::isNaN));
        assertThrows(IllegalArgumentException.class,() -> GtexPrepNormalization.effectiveLibraries(new double[][]{{0,0}},2));
    }

    @Test void originalAlignedFilterIsPositionalOnTheModeSpecificAxis() throws Exception {
        // The mask is calculated for sorted gene names a,b,z, then used positionally on z,b,a.
        var longer = new GtexPrepMatrix(List.of("z","b","a"),List.of("s"),new double[][]{{8},{9},{10}},GtexPrepNormalization.Storage.INTEGER);
        var shorter = new GtexPrepMatrix(List.of("z","a"),List.of("s"),new double[][]{{0},{12}},GtexPrepNormalization.Storage.INTEGER);
        assertArrayEquals(new boolean[]{true,false,false},GtexPrepareExpression.filter(shorter,longer,1,1,1,true));
        assertThrows(IOException.class,() -> GtexPrepareExpression.filter(shorter,longer,1,1,1,false));
        assertArrayEquals(new boolean[]{true,false,false},GtexPrepareExpression.filter(longer,shorter,1,1,1,false));
        assertThrows(IOException.class,() -> GtexPrepareExpression.filter(longer,shorter,1,1,1,true));
    }

    @Test void kidneyLibrariesPreserveOriginalTiedAbundanceAtTrimCutoff() {
        int[] observed = {85646061,72763239};
        double[] oracle = {-0x1.93cbe08834fc5p+4,-0x1.91ea3bfbfec5cp+4};
        for (int k = 0; k < observed.length; k++) {
            for (int count : new int[]{1,2,4}) {
                double x = count / (double) observed[k];
                double r = (4 / count) / 73064425.0;
                double actual = .5 * (GtexNumpyLog2.value(x) + GtexNumpyLog2.value(r));
                assertEquals(oracle[k],actual);
            }
        }
        assertEquals(-1074,GtexNumpyLog2.value(Double.MIN_VALUE));
        assertEquals(Double.NEGATIVE_INFINITY,GtexNumpyLog2.value(0.0));
    }

    @Test void originalBloodStudyTmmTrimPreservesNeighboringBinaryLogarithms() {
        // The original upper log-fold cutoff contains a group of five equal ratios.
        double ratio = 0x1.52dd0ec5b0307p+1;
        assertEquals(0x1.679146540ec0fp+0, GtexNumpyLog2.value(ratio));
        assertTrue(GtexNumpyLog2.value(Math.nextUp(ratio)) > GtexNumpyLog2.value(ratio));
        assertEquals(-0x1.342b9516f0962p+0,GtexNumpyLog2.value(0x1.bc8d706f32c4dp-2));
        assertEquals(-0x1.432604421a602p+0,GtexNumpyLog2.value(0x1.aae25eef2e99dp-2));
    }

    @Test void singlePrecisionLogarithmsUseTheOriginalFloat32Ufunc() {
        var single = GtexPrepNormalization.Storage.FLOAT;
        assertEquals(0x1.a0372p-5f, single.log2(0x1.092d1cp+0f));
        assertEquals(-0x1.e0e9dcp-2f, single.log2(0x1.71bcd2p-1f));
        assertEquals(0x1.4dc2bap+0f, single.log2(0x1.3bfe6cp+1f));
        assertEquals(Float.NEGATIVE_INFINITY, single.log2(0.0f));
        double[][] counts = new double[8201][1];
        for (int i = 0; i < counts.length; i++) counts[i][0] = i % 17 == 0 ? 16777216 : i % 31 + 1;
        assertEquals(0x1.e301e0p+32f, GtexPrepNormalization.columnSum(counts,0,0,counts.length,single));
    }

    @Test void originalFloat32EffectiveLibraries() {
        double[][] counts = {{15.25,40,1.75},{8.5,1.25,15.75},{10,80,9.5},{2,1,60},{3,14,19}};
        // Direct pyQTL 0.1.10, np.float32 input, pandas 2.2.3 and NumPy 1.26.4.
        assertArrayEquals(new double[]{48.764758037792504,130.52114711464966,87.927986334847361},
                GtexPrepNormalization.effectiveLibraries(counts,3,GtexPrepNormalization.Storage.FLOAT),2e-5);
    }

    @Test void negativeInfinityAndPandasMissingValuesRemainSourceValues() throws Exception {
        Path f = text("special.gct","#1.2\n1\t4\nName\tDescription\tA\tB\tC\tD\nx\tX\t-2\t-inf\t+inf\t#N/A\n");
        assertArrayEquals(new double[]{-2,Double.NEGATIVE_INFINITY,Double.POSITIVE_INFINITY,Double.NaN},
                GtexPrepMatrix.read(f,null).values()[0]);
        double[][] a = {{-2,Double.NEGATIVE_INFINITY,Double.POSITIVE_INFINITY,4},{2,Double.NaN,3,4}};
        GtexPrepNormalization.inverseNormal(a,4);
        assertArrayEquals(new double[]{-.2533471031357997,-.8416212335729142,.8416212335729142,.2533471031357997},a[0],1e-14);
        assertTrue(Arrays.stream(a[1]).allMatch(Double::isNaN));
    }

    @Test void filteredEmptyBedAndMissingParticipant() throws Exception {
        var o = options();
        o.put("tpm-threshold","999999");
        Map<String,Object> summary = GtexPrepareExpression.write(o,root);
        assertEquals(0,summary.get("output_rows"));
        assertFalse(((List<?>)summary.get("warnings")).isEmpty());
        assertTrue(Files.isRegularFile(root.resolve("gtex.expression.bed.gz.tbi")));
        o.put("sample-to-participant",text("bad-map.tsv","S3\t003\n").toString());
        assertTrue(assertThrows(IOException.class,() -> GtexPrepareExpression.write(o,root)).getMessage().contains("S1"));
    }

    @Test void parquetInterchangeRetainsSourceSampleOrderAndNumericTypes() throws Exception {
        var o = options();
        Path parquet = root.resolve("input.parquet");
        try (var db = GtexParquet.open()) {
            String sql = "SELECT * FROM (VALUES ('a',3,2,1),('b',6,5,4)) x(\"Name\",\"S3\",\"S1\",\"S2\")";
            GtexParquet.write(db,sql,parquet,"{\"index_columns\":[\"Name\"]}");
        }
        var m = GtexPrepMatrix.read(parquet,List.of("S1","S3"));
        assertEquals(List.of("S1","S3"),m.samples());
        assertEquals(List.of("a","b"),m.genes());
        assertEquals(GtexPrepNormalization.Storage.INTEGER,m.storage());
        assertArrayEquals(new double[]{2,3},m.values()[0]);
        o.put("parquet","true");
        GtexPrepareExpression.write(o,root);
        String file = GtexParquet.literal(root.resolve("gtex.expression.bed.parquet").toString());
        try (var db = GtexParquet.open(); var stmt = db.createStatement(); var r = stmt.executeQuery("SELECT * FROM read_parquet("+file+")")) {
            assertEquals(List.of("chr","start","end","gene_id","003","001"),
                    java.util.stream.IntStream.rangeClosed(1,6).mapToObj(i -> {
                        try { return r.getMetaData().getColumnName(i); } catch (Exception e) { throw new RuntimeException(e); }
                    }).toList());
            assertTrue(r.next());
            assertEquals("chr2",r.getString(1));
        }
    }
}
