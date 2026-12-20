/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

import static org.junit.jupiter.api.Assertions.*;

final class SusieRssInputTest {
    private static final String STATS = "variant_id\tz\nrs1\t4\nrs2\t-1.25\n";
    private static final String MATRIX = "variant_id\trs1\trs2\nrs1\t1\t-.25\nrs2\t-.25\t1\n";

    @TempDir Path dir;
    private final Map<String,Object> manifest = new LinkedHashMap<>();
    private final List<String> warnings = new ArrayList<>();

    private Path file(String name,String value) throws IOException {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                out.write(value.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path,value);
        return path;
    }

    private SusieRssInput read(Path variants,Path ld,String... flags) throws IOException {
        var opt = new HashMap<>(Map.of("variants",variants.toString(),"ld",ld.toString()));
        for (int i=0;i<flags.length;i+=2) opt.put(flags[i],flags[i+1]);
        return SusieRssInput.read(opt,manifest,warnings);
    }

    private SusieRssInput table(String variants,String ld,String... flags) throws IOException {
        return read(file("v.tsv",variants),file("ld.tsv",ld),flags);
    }

    private Path binary(String name,double... values) throws IOException {
        var bytes = ByteBuffer.allocate(values.length*Double.BYTES).order(ByteOrder.LITTLE_ENDIAN);
        for (double x : values) bytes.putDouble(x);
        return Files.write(dir.resolve(name),bytes.array());
    }

    @Test void signedOrderedZ() throws Exception {
        var input = table(STATS,MATRIX);
        assertEquals(List.of("rs1","rs2"),input.ids());
        assertArrayEquals(new double[]{4,-1.25},input.z());
        assertArrayEquals(new boolean[]{false,false},input.missing());
        assertArrayEquals(new double[]{1,-.25},input.ld()[0]);
        assertArrayEquals(new double[]{-.25,1},input.ld()[1]);
        assertTrue(warnings.isEmpty());
        assertEquals("tsv",manifest.get("ld_format"));
        assertEquals(List.of("variant_id","z"),manifest.get("summary_columns"));
        assertEquals(0,manifest.get("missing_z_count"));
        assertEquals(FollowupSupport.hash(dir.resolve("v.tsv")),manifest.get("variants_sha256"));
        assertEquals(FollowupSupport.hash(dir.resolve("ld.tsv")),manifest.get("ld_sha256"));
    }

    @Test void compressedBetaAndWeights() throws Exception {
        String summary = "variant_id\tbeta\tstandard_error\tprior_weight\nrs1\t2\t.5\t0\nrs2\t-.03\t2e-2\t3\n";
        Path stats = file("v.tsv.gz",summary);
        var input = read(stats,file("matrix.tsv.gz",MATRIX),"ld-format","tsv");
        assertArrayEquals(new double[]{4,-1.5},input.z(),1e-15);
        assertEquals(-.25,input.ld()[0][1]);
        assertEquals(FollowupSupport.hash(stats),manifest.get("variants_sha256"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("prior_weight")));
    }

    @Test void explicitMissingConventionDistinguishesAnObservedZero() throws Exception {
        String data = "variant_id\tz\tprior_weight\nrs1\tNA\t.5\nrs2\t0\t.5\n";
        assertThrows(IOException.class,() -> table(data,MATRIX));
        var input = table(data,MATRIX,"missing-z","zero");
        assertArrayEquals(new double[]{0,0},input.z());
        assertArrayEquals(new boolean[]{true,false},input.missing());
        assertEquals(1,manifest.get("missing_z_count"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("NA z")));
    }

    @ParameterizedTest @ValueSource(strings={
            "variant_id\tz\nrs1\t0\n",
            "variant_id\tz\nrs1\t2\nrs1\t3\n",
            "variant_id\tz\nrs1\t0\nrs2\t\n",
            "variant_id\tz\nrs1\t2\nrs2\t1\t.2\n",
            "variant_id\tz\nrs1\tNaN\nrs2\t0\n",
            "variant_id\tz\nrs1\t-Infinity\nrs2\t1\n",
            "variant_id\tz\nrs1\t3e-999\nrs2\t2\n",
            "variant_id\tz\nrs1\t0x1.0p2\nrs2\t2\n",
            "id\tz\nrs1\t2\nrs2\t3\n",
            "variant_id\tz\tother\nrs1\t1\t2\nrs2\t1\t2\n",
            "variant_id\tz\tprior_weight\nrs1\t1\t0\nrs2\t1\t0\n",
            "variant_id\tz\tprior_weight\nrs1\t1\t-.1\nrs2\t1\t1\n",
            "variant_id\tbeta\tstandard_error\nrs1\t1\t0\nrs2\t1\t1\n",
            "variant_id\tbeta\tstandard_error\nrs1\t1\t-.01\nrs2\t1\t1\n",
            "variant_id\tbeta\tstandard_error\nrs1\tNA\t1\nrs2\t1\t1\n",
            "variant_id\tbeta\tstandard_error\nrs1\t1\tNA\nrs2\t1\t1\n",
            "variant_id\tbeta\tstandard_error\nrs1\t1e308\t.1\nrs2\t1\t1\n"
    })
    void rejectInvalidSummariesIncludingMissingBetaOrSe(String summary) {
        assertThrows(IOException.class,() -> table(summary,MATRIX,"missing-z","zero"));
    }

    @ParameterizedTest @ValueSource(strings={
            "id\trs1\trs2\nrs1\t1\t0\nrs2\t0\t1\n",
            "variant_id\trs2\trs1\nrs1\t1\t0\nrs2\t0\t1\n",
            "variant_id\trs1\trs2\nrs2\t1\t0\nrs1\t0\t1\n",
            "variant_id\trs1\trs2\nrs1\t1\t0\nrs1\t0\t1\n",
            "variant_id\trs1\trs2\nrs1\t1\t0\n",
            "variant_id\trs1\trs2\nrs1\t1\t0\nrs2\t0\t1\n\n",
            "variant_id\trs1\trs2\nrs1\t1\nrs2\t0\t1\n",
            "variant_id\trs1\trs2\nrs1\t1\t.2\nrs2\t-.2\t1\n",
            "variant_id\trs1\trs2\nrs1\t1\t1.01\nrs2\t1.01\t1\n",
            "variant_id\trs1\trs2\nrs1\t0\t0\nrs2\t0\t1\n",
            "variant_id\trs1\trs2\nrs1\t1\tNA\nrs2\tNA\t1\n"
    })
    void rejectMisalignedOrInvalidMatrices(String text) {
        assertThrows(IOException.class,() -> table(STATS,text));
    }

    @Test void discloseRoundingAndReflectLowerTriangle() throws Exception {
        var input = table(STATS,"variant_id\trs1\trs2\nrs1\t.9999999999999\t-.2500000000001\nrs2\t-.25\t1\n");
        assertArrayEquals(new double[]{1,-.25},input.ld()[0]);
        assertEquals(2,manifest.get("ld_rounding_adjustments"));
        assertTrue(warnings.stream().anyMatch(s -> s.contains("lower triangle")));
        input = table(STATS,"variant_id\trs1\trs2\nrs1\t1\t1.0000000000003\nrs2\t1.0000000000003\t1\n");
        assertEquals(1,input.ld()[0][1]);
        assertEquals(1,input.ld()[1][0]);
        assertTrue(warnings.stream().anyMatch(s -> s.contains("nonnegative")));
    }

    @Test void signedBinaryRequiresExactCompanionOrderAndLength() throws Exception {
        Path stats = file("v.tsv",STATS);
        Path ld = binary("panel.unphased.vcor1.bin",1,-.25,-.25,1);
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> read(stats,ld,"ld-format","plink2"));
        Path ids = file("panel.unphased.vcor1.bin.vars","rs1\nrs2\n");
        var data = read(stats,ld,"ld-format","plink2");
        assertEquals(-.25,data.ld()[0][1]);
        assertEquals(FollowupSupport.hash(ids),manifest.get("ld_vars_sha256"));
        for (String wrong : List.of("rs2\nrs1\n","rs1\n","rs1\nrs2\nrs3\n")) {
            Files.writeString(ids,wrong);
            assertThrows(IOException.class,() -> read(stats,ld,"ld-format","plink2"));
        }
        Files.writeString(ids,"rs1\nrs2\n");
        for (double[] values : List.of(new double[]{1,0,0},new double[]{1,0,0,1,0},
                new double[]{1,Double.NaN,Double.NaN,1},new double[]{1,.25,.24,1})) {
            binary("panel.unphased.vcor1.bin",values);
            assertThrows(IOException.class,() -> read(stats,ld,"ld-format","plink2"));
        }
    }

    @Test void rejectSquaredAndPhasedFiles() throws Exception {
        Path stats = file("v.tsv",STATS);
        for (String name : List.of("p.unphased.vcor2.bin","p.phased.vcor1.bin")) {
            Path ld = binary(name,1,.25,.25,1);
            file(name+".vars","rs1\nrs2\n");
            assertThrows(IOException.class,() -> read(stats,ld,"ld-format","plink2"));
        }
        Path squared = file("ld.r2.tsv",MATRIX);
        assertThrows(IOException.class,() -> read(stats,squared));
    }

    @Test void missingFilesAndBadOptions() throws Exception {
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> read(dir.resolve("missing"),file("ld.tsv",MATRIX)));
        assertThrows(VariantScoreAnalysis.Unavailable.class,() -> read(file("stats.tsv",STATS),dir.resolve("missing")));
        assertThrows(IOException.class,() -> table(STATS,MATRIX,"ld-format","binary"));
        assertThrows(IOException.class,() -> table(STATS,MATRIX,"missing-z","skip"));
    }

    @Test void refusesExcessVariantsBeforeAllocation() {
        StringBuilder text = new StringBuilder("variant_id\tz\n");
        for (int i=0;i<5001;i++) text.append(i).append("\t0\n");
        IOException error = assertThrows(IOException.class,() -> table(text.toString(),MATRIX));
        assertTrue(error.getMessage().contains("5000"));
    }
}
