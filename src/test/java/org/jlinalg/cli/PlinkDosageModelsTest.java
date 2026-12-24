/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

final class PlinkDosageModelsTest {
    @TempDir Path dir;
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##INFO=<ID=R2,Number=1,Type=Float,Description=\"Quality\">\n"
            + "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"ALT dose\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT"
            + "\ta\tb\tc\td\te\tf\tg\th\ti\tj\tk\tl\tm\tn\to\tp\tq\n";
    private static final String ZERO = "\t0".repeat(8);
    private static final String HALF = "\t0.5" + "\t0".repeat(7);
    private static final String BOUNDARY = "1\t10\tedge\tA\tC\t.\tPASS\tR2=0.3\tDS" + HALF + HALF + "\t0\n";
    private static final String SEPARATED = "1\t20\tsep\tG\tT\t.\tPASS\tR2=0.9\tDS"
            + ZERO + "\t2".repeat(8) + "\t0\n";
    private static final String LOW_MAC = "1\t30\tlowMac\tT\tC\t.\tPASS\tR2=0.9\tDS"
            + HALF + ZERO + "\t2\n";

    @Test void separatedDosagesUseFirthInBothBinaryCodings() throws Exception {
        double first = Double.NaN;
        for (int offset : List.of(0,1)) {
            var out = fit("separated"+offset,0,SEPARATED,offset,"firth-fallback","PC");
            var row = results(out).get(0);
            assertEquals("PASS",row.get("STATUS"));
            assertEquals("Y",row.get("FIRTH"));
            assertEquals("T",row.get("A1"));
            assertEquals("16",row.get("OBS_CT"));
            double beta = Double.parseDouble(row.get("BETA"));
            assertTrue(Double.isFinite(beta) && beta > 0);
            if (offset == 0) first = beta;
            else assertEquals(first,beta,1e-10);
        }
    }

    @Test void inclusiveQualityAndMacCutoffsUseOnlyEligibleSamples() throws Exception {
        // q is the only carrier of the two extra ALT copies at lowMac, and has no PC.
        String lowR2 = BOUNDARY.replace("10\tedge","11\tlowR2").replace("R2=0.3","R2=0.29999");
        var out = fit("filter",0,BOUNDARY + lowR2 + LOW_MAC,0,"firth-fallback","PC");
        var rows = results(out);
        assertEquals(1,rows.size());
        var edge = rows.get(0);
        assertEquals("edge",edge.get("ID"));
        assertEquals("PASS",edge.get("STATUS"));
        assertEquals("N",edge.get("FIRTH"));
        assertEquals("16",edge.get("OBS_CT"));
        assertEquals(1.0/32,Double.parseDouble(edge.get("A1_FREQ")),1e-12);
        assertEquals(0,Double.parseDouble(edge.get("BETA")),1e-9);
        var ledger = Files.readAllLines(out.resolve("variant-ledger.tsv"));
        assertTrue(hasReason(ledger,"lowMac","MAC_LT_1"),ledger::toString);
        assertTrue(hasReason(ledger,"lowR2","R2_LT_0.3"),ledger::toString);
    }

    @Test void requireQualityAndAtLeastOneReportableMarker() throws Exception {
        fit("missing",2,BOUNDARY + SEPARATED.replace("R2=0.9","."),0,"firth-fallback","PC");
        fit("allFiltered",2,LOW_MAC,0,"firth-fallback","PC");
    }

    @Test void enforceModelAndCovariateRequirements() throws Exception {
        fit("noPC",2,BOUNDARY,0,"firth-fallback","none");
        fit("noFallback",2,BOUNDARY,0,"logistic","PC");
    }

    @Test void disallowRuntimeOptionsForNativeEngine() throws Exception {
        fit("home",2,BOUNDARY,0,"firth-fallback","PC","--home",dir.toString());
        fit("threads",2,BOUNDARY,0,"firth-fallback","PC","--threads","1");
    }

    private static boolean hasReason(List<String> ledger,String id,String reason) {
        return ledger.stream().map(line -> List.of(line.split("\t",-1)))
                .anyMatch(fields -> fields.contains(id) && fields.contains(reason));
    }

    private static List<Map<String,String>> results(Path out) throws Exception {
        try (var in = AnalysisFileSupport.open(out.resolve("results.tsv"),"ID","FIRTH","STATUS","BETA")) {
            return in.getRecords().stream().map(row -> row.toMap()).toList();
        }
    }

    private Path fit(String name,int expected,String markers,int offset,String model,String covariates,
                     String... extra) throws Exception {
        StringBuilder table = new StringBuilder("FID\tIID\tTRAIT\tPC\n");
        for (int i = 0; i < 17; i++)
            table.append("0\t").append((char)('a'+i)).append('\t').append(offset + (i < 8 ? 0 : 1))
                    .append('\t').append(i == 16 ? "NA" : Integer.toString(i % 8)).append('\n');
        Path vcf = Files.writeString(dir.resolve(name+".vcf"),HEADER + markers);
        Path cohort = Files.writeString(dir.resolve(name+".tsv"),table);
        Path out = dir.resolve(name);
        var args = new ArrayList<>(List.of("--task","dosage","--operation","glm","--engine","native",
                "--profile","p107","--model",model,"--vcf",vcf.toString(),"--dosage","DS",
                "--cohort",cohort.toString(),"--binary-coding",offset == 0 ? "0/1" : "1/2",
                "--covariates",covariates,"--out",out.toString(),"--no-config","--no-log"));
        args.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected,PlinkToolsCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected != 0) {
            assertTrue(log.toString().contains("FAIL2"),log::toString);
            assertFalse(Files.exists(out.resolve("results.tsv")));
        }
        return out;
    }
}
