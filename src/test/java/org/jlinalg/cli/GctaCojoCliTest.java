/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class GctaCojoCliTest {
    @TempDir Path dir;
    private static final String HEADER = "SNP A1 A2 freq b se p N\n";
    private static final String A = "rsA A G 0.5 0.10 0.01 1 10000\n";
    private static final String B = "rsB G A 0.5 0.10 0.01 1 10000\n";
    private static final String C = "rsC A G 0.5 0.001 0.01 1 10000\n";
    private static final String D = "rsD A G 0.5 0.02 0.01 1 10000\n";
    private static final String GIVEN = "Chr\tSNP\tbp\trefA\tfreq\tb\tse\tp";
    private static final String BASE = GIVEN + "\tn\tfreq_geno";
    private static final String JOINT = BASE + "\tbJ\tbJ_se\tpJ\tLD_r";
    private static final String CONDITIONAL = BASE + "\tbC\tbC_se\tpC";

    @BeforeEach void reference() throws IOException {
        // Counts of BIM A, repeated twice. A and B have r=+0.5 before flipping
        // B to the summary effect allele G. C is orthogonal to both. D copies A.
        int[] a = {2,2,2,2,0,0,0,0};
        int[][] calls = {a, {2,2,2,0,2,0,0,0}, {2,0,0,2,2,0,0,2}, a, {2,-1,0,0,2,-1,0,0}};
        var bed = new ByteArrayOutputStream();
        bed.writeBytes(new byte[]{0x6c,0x1b,0x01});
        var bim = new StringBuilder();
        for (int i = 0; i < calls.length; i++) {
            int bp = i == 0 ? 1000 : 1000000 + i*1000;
            bim.append("1 rs").append((char)('A'+i)).append(" 0 ").append(bp).append(" A G\n");
            for (int j = 0; j < 16; j += 4) {
                int packed = 0;
                for (int k = 0; k < 4; k++) {
                    int code = switch (calls[i][(j+k)%8]) {
                        case 2 -> 0;
                        case -1 -> 1;
                        case 1 -> 2;
                        case 0 -> 3;
                        default -> throw new AssertionError();
                    };
                    packed |= code << (2*k);
                }
                bed.write(packed);
            }
        }
        var fam = new StringBuilder();
        for (int i = 0; i < 16; i++) fam.append("F I").append(i).append(" 0 0 1 -9\n");
        Files.write(dir.resolve("panel.bed"),bed.toByteArray());
        Files.writeString(dir.resolve("panel.bim"),bim);
        Files.writeString(dir.resolve("panel.fam"),fam);
    }

    private Path run(int code, String mode, String body, String... extra) throws IOException {
        var root = Files.createTempDirectory(dir,"analysis");
        var summary = root.resolve("input.ma");
        var out = root.resolve("results");
        if (body != null) Files.writeString(summary,HEADER+body);
        var args = new ArrayList<>(List.of("cojo","--mode",mode,"--bfile",dir.resolve("panel").toString(),
                "--cojo-file",summary.toString(),"--out",out.toString()));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(code,GctaWorkflowCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        String status = Files.readString(out.resolve("analysis-status.json")).replaceAll("\\s+","");
        assertTrue(status.contains("\"exit_code\":"+code),status);
        if (code != 0) {
            String marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(marker),log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            try (var paths = Files.list(out)) {
                assertFalse(paths.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return out;
    }

    private static Map<String,String[]> read(Path dir, String name, String schema) throws IOException {
        var lines = Files.readAllLines(dir.resolve(name+".tsv"));
        assertEquals(schema,lines.get(0));
        var data = new LinkedHashMap<String,String[]>();
        for (String line : lines.subList(1,lines.size())) {
            String[] f = line.split("\t",-1);
            assertEquals(schema.split("\t").length,f.length,line);
            assertNull(data.put(f[1],f),line);
        }
        return data;
    }

    @Test void jointUsesEffectOrientedLdAndEstimatedSampleSizes() throws IOException {
        var output = run(0,"joint",B+A);
        var fit = read(output,"joint",JOINT);
        assertEquals(List.of("rsA","rsB"),new ArrayList<>(fit.keySet()));
        assertEquals("G",fit.get("rsB")[3]);
        assertEquals(-.5,Double.parseDouble(fit.get("rsA")[13]),1e-12);
        // Identical marginal statistics give equal D diagonals. Solving
        // [[1,-.5],[-.5,1]] bJoint = [.1,.1] gives [.2,.2].
        double vp = .5*10000*.01*.01 + .5*.1*.1*10000/9999;
        double neff = (vp-.5*.1*.1)/(.5*.01*.01)+1;
        for (var row : fit.values()) {
            assertEquals(neff,Double.parseDouble(row[8]),1e-8);
            assertEquals(.2,Double.parseDouble(row[10]),1e-12);
            assertEquals(Math.sqrt(vp/(.5*neff*.75)),Double.parseDouble(row[11]),1e-12);
            assertTrue(Double.parseDouble(row[7]) < 1e-20);
            assertTrue(Double.parseDouble(row[12]) < 1e-50);
        }
    }

    @Test void conditionalUsesTheGivenAlleleAndFlagsAnIdenticalVariant() throws IOException {
        var given = Files.writeString(dir.resolve("given"),"rsA\n");
        var output = run(0,"condition",A+B+D,"--condition",given.toString());
        assertFalse(Files.exists(output.resolve("joint.tsv")));
        assertEquals(Set.of("rsA"),read(output,"given",GIVEN).keySet());
        var fit = read(output,"conditional",CONDITIONAL);
        assertEquals(Set.of("rsB","rsD"),fit.keySet());
        // The one-given conditional effect is bB - r*bA at equal N and frequency.
        assertEquals(.15,Double.parseDouble(fit.get("rsB")[10]),1e-12);
        for (int j=10; j<=12; j++) assertEquals("NA",fit.get("rsD")[j]);
    }

    @Test void selectionCanRecoverAnIndividuallyWeakSignal() throws IOException {
        String weak = "rsB G A 0.5 0.01 0.01 1 10000\n";
        var output = run(0,"select",C+weak+A,"--p","5e-8","--collinear","0.9");
        var fit = read(output,"joint",JOINT);
        assertEquals(Set.of("rsA","rsB"),fit.keySet());
        assertTrue(Double.parseDouble(fit.get("rsB")[7]) > .3);
        assertTrue(Double.parseDouble(fit.get("rsB")[12]) < 5e-8);
        var rest = read(output,"conditional",CONDITIONAL);
        assertEquals(Set.of("rsC"),rest.keySet());
        assertEquals(.001,Double.parseDouble(rest.get("rsC")[10]),1e-12);
    }

    @Test void distanceEqualToTheWindowHasNoCrossTerm() throws IOException {
        var extract = Files.writeString(dir.resolve("chosen"),"rsB\nrsA\n");
        var output = run(0,"joint",C+B+A,"--window-kb","1000","--extract",extract.toString(),"--chr","1");
        var fit = read(output,"joint",JOINT);
        assertEquals(Set.of("rsA","rsB"),fit.keySet());
        for (var row : fit.values()) {
            assertEquals(0,Double.parseDouble(row[13]),1e-12);
            assertEquals(.1,Double.parseDouble(row[10]),1e-12);
        }
    }

    @Test void missingCallsAreExcludedFromReferenceFrequencyBeforeFlipping() throws IOException {
        String e = "rsE G A 0.6666666666666666 0.02 0.01 0.1 10000\n";
        var fit = read(run(0,"joint",e+A),"joint",JOINT);
        assertEquals(2.0/3,Double.parseDouble(fit.get("rsE")[9]),1e-12);
        assertEquals(.02,Double.parseDouble(fit.get("rsE")[10]),1e-12);
    }

    @Test void largeFrequencyDifferenceIsRecordedAndExcluded() throws IOException {
        var output = run(0,"joint",A+C+B.replace("0.5","0.8"),"--diff-freq","0.2");
        assertEquals(Set.of("rsA","rsC"),read(output,"joint",JOINT).keySet());
        var excluded = Files.readAllLines(output.resolve("excluded.tsv"));
        assertTrue(excluded.stream().anyMatch(row -> row.startsWith("rsB\t") && row.length()>4));
    }

    @Test void missingInputsAreSkipped() throws IOException {
        run(3,"select",null);
        run(3,"condition",A+B,"--condition",dir.resolve("missing").toString());
    }

    @Test void invalidSummariesAndSingularJointFitsFailWithoutTables() throws IOException {
        run(2,"joint",A+A);
        run(2,"joint",A+B.replace("0.10","NaN"));
        run(2,"joint",A+D);
    }

    @Test void reciprocalUsesTheDesignatedSummaryForEachDirection() throws IOException {
        Path other = Files.writeString(dir.resolve("other.ma"),HEADER+A+B.replace("0.10","0.02")+D);
        Path pairs = Files.writeString(dir.resolve("pairs.tsv"),"first\tsecond\nrsA\trsB\nrsA\trsD\n");
        Path output = run(0,"reciprocal",A+B+D,"--pairs",pairs.toString(),"--other-file",other.toString());
        var lines = Files.readAllLines(output.resolve("reciprocal.tsv"));
        assertEquals(3,lines.size());
        String[] row = lines.get(1).split("\t");
        assertEquals(.15,Double.parseDouble(row[4]),1e-12);
        // The second trait has unequal effective Ns despite identical input sample counts.
        double vp = .5 + .5*.02*.02*10000/9999;
        double nA = (vp-.5*.1*.1)/.00005 + 1;
        double nB = (vp-.5*.02*.02)/.00005 + 1;
        assertEquals(.02 + .05*nA/nB,Double.parseDouble(row[7]),1e-12);
        assertEquals("YES",row[10]);
        assertTrue(lines.get(2).endsWith("\tNA"));
        run(2,"reciprocal",A+B,"--pairs",pairs.toString());
    }
}
