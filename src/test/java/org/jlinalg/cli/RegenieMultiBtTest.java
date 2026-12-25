/* Copyright (C) 2026 JLinAlg contributors
 * SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;

class RegenieMultiBtTest {
    @TempDir Path dir;
    private Path prefix, model, phenotype, index, p0, p1;
    private int serial;
    private static final int[] Y1 = {1,1,1,0,0,1,0,0};
    private static final int[] Y2 = {0,1,0,0,1,1,1,0};
    private static final String FIRST = "Y1 predictions/p0.loco\n";
    private static final String SECOND = "Y2 predictions/p1.loco\n";
    private static final String SUMMARY = "TRAIT\tN\tCASES\tCONTROLS\tTESTED\tEXCLUDED\tFIRTH_CORRECTED\tFIRTH_FAILED";

    @BeforeEach void prepare() throws IOException {
        prefix = dir.resolve("two chromosomes");
        var fam = new StringBuilder();
        var header = new StringBuilder("FID_IID");
        var offsets = new StringBuilder("2");
        for (int i = 0; i < 32; i++) {
            fam.append("A i_").append(i).append(" 0 0 1 -9\n");
            header.append(" A_i_").append(31 - i);
            offsets.append(i % 2 == 0 ? " .18" : " -.12");
        }
        Files.writeString(Path.of(prefix + ".fam"), fam);
        Files.writeString(Path.of(prefix + ".bim"), "1 rs1 0 101 A C\n2 rs2 0 202 G T\n");
        // Four repeats of BIM A1 counts 2 2 1 0 1 0 2 1 and 0 0 1 1 2 2 1 0.
        byte[] bed = new byte[3 + 2*8];
        bed[0] = 0x6c;
        bed[1] = 0x1b;
        bed[2] = 1;
        for (int b = 3; b < 11; b += 2) {
            bed[b] = bed[b+9] = (byte)0xe0;
            bed[b+1] = (byte)0x8e;
            bed[b+8] = (byte)0xaf;
        }
        Files.write(Path.of(prefix + ".bed"),bed);
        model = Files.createDirectory(dir.resolve("step one"));
        phenotype = model.resolve("phenotypes.tsv");
        writePhenotypes(false,0);
        Path predictions = Files.createDirectory(model.resolve("predictions"));
        String zeros = " 0".repeat(32) + "\n";
        p0 = Files.writeString(predictions.resolve("p0.loco"),header + "\n1" + zeros + "2" + zeros);
        p1 = Files.writeString(predictions.resolve("p1.loco"),header + "\n1" + zeros + offsets + "\n");
        index = Files.writeString(model.resolve("predictions.list"),SECOND + FIRST);
    }

    private void writePhenotypes(boolean gaps, int shift) throws IOException {
        var ph = new StringBuilder("FID IID Y1 Y2\n");
        for (int j = 0; j < 32; j++) {
            int i = (j*7) % 32;
            ph.append("A i_").append(i).append(' ')
                    .append(gaps && (i == 0 || i == 8) ? "NA" : Integer.toString(Y1[i%8] + shift)).append(' ')
                    .append(gaps && i == 3 ? "NA" : Integer.toString(Y2[i%8] + shift)).append('\n');
        }
        Files.writeString(phenotype,ph);
    }

    private void seal(String type, String coding) throws IOException {
        Files.writeString(model.resolve("regenie-model.json"), """
                {
                  "schema_version":1,"engine":"REGENIE","version":"%s",
                  "trait":"%s","binary_coding":"%s","rint":false,"missing":"per-trait",
                  "phenotype_columns":["Y1","Y2"],"covariate_columns":[],"categorical":[],
                  "genome_build":"b37","fit_allele_order":"last",
                  "files_sha256":{
                    "phenotypes.tsv":"%s","predictions.list":"%s",
                    "predictions/p0.loco":"%s","predictions/p1.loco":"%s"
                  }
                }
                """.formatted(RegenieRuntime.VERSION,type,coding,FollowupSupport.hash(phenotype),
                        FollowupSupport.hash(index),FollowupSupport.hash(p0),FollowupSupport.hash(p1)));
    }

    private Path run(int expected, String traits, String... options) throws IOException {
        Path out = dir.resolve("test" + ++serial);
        var args = new ArrayList<>(List.of("--method","bt-java","--genotypes",prefix.toString(),
                "--phenotype-columns",traits,"--out",out.toString()));
        var extra = List.of(options);
        if (!extra.contains("--allele-order")) args.addAll(List.of("--allele-order","last"));
        if (!extra.contains("--min-mac")) args.addAll(List.of("--min-mac","1"));
        if (!extra.contains("--model")) {
            args.addAll(List.of("--phenotypes",phenotype.toString()));
            if (traits.contains(",")) args.addAll(List.of("--pred-list",index.toString()));
            else args.addAll(List.of("--loco",(traits.equals("Y1") ? p0 : p1).toString()));
        }
        args.addAll(extra);
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes,true,UTF_8)) {
            assertEquals(expected,RegenieToolsCli.run(args.toArray(String[]::new),stream,stream),() -> bytes.toString(UTF_8));
        }
        if (expected != 0) {
            for (String name : List.of("results.tsv","traits.tsv","excluded.tsv","work"))
                assertFalse(Files.exists(out.resolve(name)),name);
            if (Files.exists(out) || expected == 3)
                assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(expected == 3 ? "SKIP3" : "FAIL2"));
        }
        return out;
    }

    private static Map<String,Map<String,String>> rows(Path output) throws IOException {
        var result = new HashMap<String,Map<String,String>>();
        try (var table = AnalysisFileSupport.open(output.resolve("results.tsv"),"ID","BETA","SE","CHISQ",
                "LOG10P","SCORE_LOG10P","CORRECTION")) {
            for (var row : table) {
                assertTrue(row.isConsistent());
                var fields = row.toMap();
                String key = fields.getOrDefault("TRAIT","") + fields.get("ID");
                assertNull(result.put(key,fields));
            }
        }
        return result;
    }

    @ParameterizedTest
    @ValueSource(strings = {"none","firth","firth-approx"})
    void reversedLocoListAndSharedGenotypesMatchIndividualFits(String method) throws IOException {
        String[] correction = method.equals("none") ? new String[0]
                : new String[]{"--correction",method,"--p-threshold","0.99","--firth-se","true"};
        var options = new ArrayList<>(List.of("--missing","per-trait"));
        options.addAll(List.of(correction));
        Path batch = run(0,"Y1,Y2",options.toArray(String[]::new));
        var combined = rows(batch);
        assertEquals(4,combined.size());
        int corrected = method.equals("none") ? 0 : 2;
        String totals = "\t32\t16\t16\t2\t0\t" + corrected + "\t0";
        assertEquals(List.of(SUMMARY,"Y1"+totals,"Y2"+totals),Files.readAllLines(batch.resolve("traits.tsv")));
        for (String name : List.of("Y1","Y2")) {
            var single = rows(run(0,name,correction));
            assertEquals(2,single.size());
            for (var row : single.entrySet()) {
                var actual = combined.get(name + row.getKey());
                for (String field : List.of("CHROM","GENPOS","ID","ALLELE0","ALLELE1","N","TEST","CORRECTION"))
                    assertEquals(row.getValue().get(field),actual.get(field),field);
                for (String field : List.of("A1FREQ","BETA","SE","CHISQ","LOG10P","SCORE_LOG10P"))
                    assertEquals(Double.parseDouble(row.getValue().get(field)),Double.parseDouble(actual.get(field)),1e-9,field);
            }
        }
    }

    @Test void imputesAcrossUnionAndReportsTraitSpecificCallsFrequencyAndMac() throws IOException {
        writePhenotypes(true,0);
        Path bed = Path.of(prefix + ".bed");
        byte[] packed = Files.readAllBytes(bed);
        packed[3] |= 4; // rs1 i_1 changes from two copies to missing for both traits.
        Files.write(bed,packed);
        Path result = run(0,"Y1,Y2","--missing","per-trait");
        assertEquals(List.of(SUMMARY,"Y1\t30\t14\t16\t2\t0\t0\t0","Y2\t31\t16\t15\t2\t0\t0\t0"),
                Files.readAllLines(result.resolve("traits.tsv")));
        var both = rows(result);
        // Unimputed AC and N are trait-specific. The score uses the common
        // imputation dosage 34/31 and each outcome's own intercept-only null.
        for (int t = 0; t < 2; t++) {
            var row = both.get(t == 0 ? "Y1rs1" : "Y2rs1");
            assertEquals(t == 0 ? "29" : "30",row.get("N"));
            assertEquals(t == 0 ? 30.0/58 : 34.0/60,Double.parseDouble(row.get("A1FREQ")),1e-12);
            assertEquals(t == 0 ? .13849922092363182 : .2251741649179714,Double.parseDouble(row.get("BETA")),1e-8);
            assertEquals(t == 0 ? .4865928125054295 : .4787788718627105,Double.parseDouble(row.get("SE")),1e-8);
        }
        // Y1 MACs 28,28. Y2 MACs 26,27. Equality to the cutoff must pass.
        Path filtered = run(0,"Y1,Y2","--missing","per-trait","--min-mac","27");
        assertEquals(List.of("TRAIT\tCHROM\tGENPOS\tID\tREASON","Y2\t1\t101\trs1\tLOW_MAC"),
                Files.readAllLines(filtered.resolve("excluded.tsv")));
        assertEquals(3,rows(filtered).size());
        Path complete = run(0,"Y1,Y2","--missing","complete");
        assertEquals(List.of(SUMMARY,"Y1\t29\t14\t15\t2\t0\t0\t0","Y2\t29\t16\t13\t2\t0\t0\t0"),
                Files.readAllLines(complete.resolve("traits.tsv")));
    }

    @Test void sealedModelPreservesCodingMasksAndTraitOrderAndChecksBothFiles() throws IOException {
        writePhenotypes(true,0);
        Path baseline = run(0,"Y1,Y2","--missing","per-trait");
        writePhenotypes(true,1);
        Path recoded = run(0,"Y1,Y2","--missing","per-trait","--binary-coding","1/2");
        assertEquals(rows(baseline),rows(recoded));
        Files.writeString(index,FIRST + SECOND);
        seal("binary","1/2");
        Path restored = run(0,"Y1,Y2","--model",model.toString(),"--genome-build","b37");
        assertEquals(rows(baseline),rows(restored));
        run(2,"Y2,Y1","--model",model.toString(),"--genome-build","b37");
        run(2,"Y1,Y2","--model",model.toString(),"--genome-build","b38");
        run(2,"Y1,Y2","--model",model.toString(),"--genome-build","b37","--binary-coding","1/2");
        Files.writeString(p1,Files.readString(p1).replace(".18",".16"));
        run(2,"Y1,Y2","--model",model.toString(),"--genome-build","b37");
        seal("quantitative","none");
        run(2,"Y1,Y2","--model",model.toString(),"--genome-build","b37");
    }

    @Test void malformedOrMissingPredictionCannotLeavePartialResults() throws IOException {
        Files.writeString(index,FIRST + "Y2 predictions/p0.loco\n");
        run(2,"Y1,Y2","--missing","per-trait");
        Files.writeString(index,FIRST + "Y2 predictions/absent.loco\n");
        run(3,"Y1,Y2","--missing","per-trait");
        Files.writeString(index,FIRST + SECOND);
        Files.writeString(p1,Files.readString(p1).split("\n2 ")[0] + "\n");
        run(2,"Y1,Y2","--missing","per-trait");
    }

    @Test void rejectsInvalidCodingMissingPolicyAndMixedOptions() throws IOException {
        run(2,"Y1,Y2");
        run(2,"Y1,Y2","--missing","unknown");
        run(2,"Y1,Y2","--missing","complete","--loco",p0.toString());
        run(2,"Y1,Y2","--missing","complete","--rint","true");
        run(2,"Y1,Y2","--missing","complete","--binary-coding","1/2");
        run(2,"Y1,Y2","--missing","complete","--p-threshold","0.01");
        run(2,"Y1,Y2","--missing","complete","--correction","firth","--approx-carriers","true");
    }

    @Test void screensRawCaseCountsBeforeCompleteCaseFiltering() throws IOException {
        for (int cases : new int[]{10,9}) {
            var text = new StringBuilder("FID IID Y1 Y2\n");
            for (int i = 0; i < 32; i++) {
                text.append("A i_").append(i).append(' ').append(i < cases ? 1 : 0)
                        .append(' ').append(i == 0 ? "NA" : Integer.toString(Y2[i%8])).append('\n');
            }
            // A phenotype row without a matched genotype cannot qualify the trait.
            text.append("A unmatched 1 1\n");
            Files.writeString(phenotype,text);
            Path out = run(cases == 10 ? 0 : 2,"Y1,Y2","--missing","complete");
            if (cases == 10)
                assertTrue(Files.readAllLines(out.resolve("traits.tsv")).contains("Y1\t31\t9\t22\t2\t0\t0\t0"));
        }
    }
}
