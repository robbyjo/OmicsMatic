/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

final class GctaNativeLdTest {
    @TempDir Path temp;

    @Test void onlyTheObservedOriginalFloatOvershootIsAccepted() {
        assertTrue(GctaWorkflowAudit.validLdMaximum(1.00001,"1.00001",true));
        assertFalse(GctaWorkflowAudit.validLdMaximum(1.00001,"1.00001",false));
        assertFalse(GctaWorkflowAudit.validLdMaximum(1.00002,"1.00002",true));
        assertFalse(GctaWorkflowAudit.validLdMaximum(1.000008,"1.000008",true));
        assertFalse(GctaWorkflowAudit.validLdMaximum(-.1,"-0.1",true));
        assertFalse(GctaWorkflowAudit.validLdMaximum(Double.NaN,"NaN",true));
    }
    private static final String TABLE = "worker/result.score.ld";
    private static final double EPS = 1e-6;

    private Map<String,Object> prepare(boolean regional) throws Exception {
        var fam = new StringBuilder();
        var bim = new StringBuilder();
        for (int i=1;i<=8;i++) fam.append("F I").append(i).append(" 0 0 1 -9\n");
        for (int j=1;j<=6;j++) bim.append("1 rs").append(j).append(" 0 ").append(1000*j).append(" A G\n");
        Files.writeString(temp.resolve("panel.fam"),fam);
        Files.writeString(temp.resolve("panel.bim"),bim);
        // SNP-major A1 dosages. For rs1..rs5 everyone carries one copy, with a second
        // copy in pairs (1,2), (1,3), (1,4), (2,3), (2,4). rs6 has 22220000.
        Files.write(temp.resolve("panel.bed"),new byte[]{
                0x6c,0x1b,1, (byte)0xa0,(byte)0xaa, (byte)0x88,(byte)0xaa, 0x28,(byte)0xaa,
                (byte)0x82,(byte)0xaa, 0x22,(byte)0xaa, 0,(byte)0xff});
        var request = new LinkedHashMap<String,Object>();
        request.put("schema_version",1);
        request.put("mode","RUN");
        request.put("profile","GCTA-1.94.1");
        request.put("model",regional ? "LD_SCORE_REGION" : "LD_SCORE");
        request.put("engine","native");
        request.put("out","fit");
        request.put("preparation_note","Synthetic eight-sample hard calls with known correlations");
        request.put("genotypes",Map.of("bed","panel.bed","bim","panel.bim","fam","panel.fam"));
        return request;
    }

    @Test void rawScoresExcludeSelfAndFoldAlleleFrequency() throws Exception {
        run(0,prepare(false));
        var rows = scores(false,6);
        // Each of the first five markers has r² = 1/9 to four peers and 1/3 to rs6.
        for (int j=0;j<6;j++) {
            var row = rows.get(j);
            assertEquals("rs"+(j+1),row[0]);
            assertEquals("1",row[1]);
            assertEquals((j+1)*1000,Integer.parseInt(row[2]));
            assertScore(row,j<5 ? .375 : .5,j<5 ? 7./45 : 1./3,5,1./3,j<5 ? 16./9 : 8./3);
        }
        verify(0);
    }

    @Test void regionReportsA1FrequencyAndMeanOfAllSnpScores() throws Exception {
        var request = prepare(true);
        request.put("ld_window_kb",1000);
        request.put("ld_region_kb",200);
        run(0,request);
        var rows = scores(true,6);
        for (int j=0;j<6;j++) {
            var row = rows.get(j);
            assertScore(row,j<5 ? .625 : .5,j<5 ? 7./45 : 1./3,5,1./3,j<5 ? 16./9 : 8./3);
            assertEquals(52./27,Double.parseDouble(row[8]),EPS);
        }
        verify(0);
    }

    @Test void adjustmentUsesSampleCountAndLeavesMaximumUnadjusted() throws Exception {
        var request = prepare(true);
        request.put("ld_adjusted",true);
        run(0,request);
        var rows = scores(true,6);
        // r² - (1-r²)/(8-2) gives -1/27 for peers and 2/9 for pairs involving rs6.
        for (int j=0;j<6;j++) {
            var row = rows.get(j);
            assertScore(row,j<5 ? .625 : .5,j<5 ? 2./135 : 2./9,5,1./3,j<5 ? 29./27 : 19./9);
            assertEquals(101./81,Double.parseDouble(row[8]),EPS);
        }
        verify(0);
    }

    @Test void extractPreservesBimOrderAndNegativeAdjustedMeans() throws Exception {
        var request = prepare(false);
        Files.writeString(temp.resolve("keep"),"rs5\nrs1\nrs4\nrs3\n");
        request.put("extract","keep");
        request.put("ld_adjusted",true);
        run(0,request);
        var rows = scores(false,4);
        assertEquals(List.of("rs1","rs3","rs4","rs5"),rows.stream().map(r->r[0]).toList());
        for (var row:rows) assertScore(row,.375,-1./27,3,1./9,8./9);
        verify(0);
    }

    @Test void zeroCutoffIncludesZeroCorrelations() throws Exception {
        var request = prepare(false);
        // Change rs6 to 22002200. It is now orthogonal to rs2..rs5.
        Path bed = temp.resolve("panel.bed");
        byte[] calls = Files.readAllBytes(bed);
        calls[13] = calls[14] = (byte)0xf0;
        Files.write(bed,calls);
        request.put("ld_rsq_cutoff",0);
        run(0,request);
        var rows = scores(false,6);
        assertScore(rows.get(5),.5,1./15,5,1./3,4./3);
        assertScore(rows.get(1),.375,4./45,5,1./9,13./9);
        verify(0);
    }

    @Test void cutoffSelectsOnRawCorrelationBeforeAdjustment() throws Exception {
        var request = prepare(false);
        request.put("ld_rsq_cutoff",.25);
        request.put("ld_adjusted",true);
        run(0,request);
        var rows = scores(false,6);
        for (int j=0;j<5;j++) assertScore(rows.get(j),.375,2./9,1,1./3,11./9);
        assertScore(rows.get(5),.5,2./9,5,1./3,19./9);
        verify(0);
    }

    @Test void descendingCoordinatesAreRejectedWithoutImplicitSorting() throws Exception {
        var request = prepare(false);
        Path bim = temp.resolve("panel.bim");
        Files.writeString(bim,Files.readString(bim).replace(" 3000 "," 1500 "));
        run(2,request);
        assertFalse(Files.exists(temp.resolve("fit").resolve(TABLE)));
    }

    @Test void boundedWorkAndStorageAreCheckedBeforeExport() throws Exception {
        var request = prepare(false);
        for (String limit:List.of("maximum_native_cells","maximum_work")) {
            request.put("out",limit);
            request.put(limit,1);
            assertTrue(run(2,request).contains(limit));
            assertFalse(Files.exists(temp.resolve(limit).resolve(TABLE)));
            request.remove(limit);
        }
    }

    @Test void unavailableBedIsSkippedWithoutAdmittingScores() throws Exception {
        var request = prepare(true);
        Files.delete(temp.resolve("panel.bed"));
        String log = run(3,request);
        assertTrue(log.contains("SKIP3"));
        assertTrue(log.contains("panel.bed"));
        assertFalse(Files.exists(temp.resolve("fit").resolve(TABLE)));
        assertEquals(false,SeuratDifferentialContracts.read(temp.resolve("fit/analysis-status.json"))
                .get("results_admitted"));
    }

    @Test void verificationRecomputesScoresFromCapturedBedAfterResealing() throws Exception {
        run(0,prepare(false));
        Path root = temp.resolve("fit");
        Files.delete(temp.resolve("panel.bed"));
        verify(0);
        // Exchange two sets of plausible LD summaries, preserving 1 + n*mean and all metadata.
        Path file = root.resolve(TABLE);
        var lines = Files.readAllLines(file);
        String[] first = fields(lines.get(1)), last = fields(lines.get(6));
        for (int i=4;i<8;i++) {
            String value=first[i];
            first[i]=last[i];
            last[i]=value;
        }
        lines.set(1,String.join(" ",first));
        lines.set(6,String.join(" ",last));
        Files.writeString(file,String.join("\n",lines)+"\n");
        GctaWorkflowCli.seal(root);
        verify(2);
    }

    private static void assertScore(String[] row,double frequency,double mean,int count,double max,double score) {
        String message = Arrays.toString(row);
        assertEquals(frequency,Double.parseDouble(row[3]),EPS,message);
        assertEquals(mean,Double.parseDouble(row[4]),EPS,message);
        assertEquals(count,Integer.parseInt(row[5]),message);
        assertEquals(max,Double.parseDouble(row[6]),EPS,message);
        assertEquals(score,Double.parseDouble(row[7]),EPS,message);
    }

    private static String[] fields(String line) {
        return line.strip().split("\\s+");
    }

    private List<String[]> scores(boolean regional,int count) throws Exception {
        var lines = Files.readAllLines(temp.resolve("fit").resolve(TABLE));
        assertEquals(count+1,lines.size());
        String header = regional ? "SNP chr bp freq mean_rsq snp_num max_rsq ldscore_SNP ldscore_region"
                : "SNP chr bp MAF mean_rsq snp_num max_rsq ldscore";
        assertArrayEquals(header.split(" "),fields(lines.get(0)));
        var result = lines.stream().skip(1).map(GctaNativeLdTest::fields).toList();
        for (var row:result) assertEquals(regional?9:8,row.length);
        return result;
    }

    private String run(int expected,Map<String,Object> request) throws Exception {
        Path file = temp.resolve("request.json");
        Files.write(file,RsemJson.bytes(request));
        return invoke(expected,"--request",file);
    }

    private void verify(int expected) {
        invoke(expected,"--verify",temp.resolve("fit"));
    }

    private static String invoke(int expected,String flag,Path file) {
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int code = GctaWorkflowCli.run(new String[]{flag,file.toString()},stream,stream);
            String text = log.toString(StandardCharsets.UTF_8);
            assertEquals(expected,code,text);
            return text;
        }
    }
}
