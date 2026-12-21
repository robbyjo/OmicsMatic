/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Set;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class BurdenTableCliTest {
    @TempDir Path tmp;
    private int sequence;

    private static final String HEADER = "STUDY\tGene\tZ_score\tpval\n";
    private static final String INPUT = HEADER + "Z\tATM\t-3\t0.0001\n" + "A\tATM\t1\t0.001\n";
    private static final String MAP = "Symbol\tApproved.Symbol\n"
            + "ATM\tATM\nBRCA2\tBRCA2\nFAD1\tBRCA2\nDCX\tDCX\nMSH6\tMSH6\n";
    private static final String PAIRS = "STUDY1\tSTUDY2\tSHARED\tHIT1\tHIT2\tBOTH\tCONCORDANT";

    private String file(String data) throws IOException {
        Path p=tmp.resolve("input-"+ ++sequence +".tsv");
        if (data!=null) Files.writeString(p,data);
        return p.toString();
    }

    private static String invoke(int expected,String... args) {
        var bytes=new ByteArrayOutputStream();
        try (var stream=new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            int code=BurdenTableCli.run(args,stream,stream);
            assertEquals(expected,code,()->List.of(args)+" "+bytes.toString(StandardCharsets.UTF_8));
        }
        return bytes.toString(StandardCharsets.UTF_8);
    }

    private Path audit(int expected,String input,String map,String... options) throws IOException {
        Path dest=tmp.resolve("result-"+ ++sequence);
        var args=new ArrayList<>(List.of("audit","--input",file(input),"--map",file(map),"--out",dest.toString()));
        args.addAll(List.of(options));
        String log=invoke(expected,args.toArray(String[]::new));
        if (expected!=0) {
            String marker=expected==3 ? "SKIP3" : "FAIL2";
            assertTrue(log.contains(marker),log);
            if (expected==2 && !Files.exists(dest)) return dest;
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(marker));
            try (var files=Files.list(dest)) {
                assertFalse(files.anyMatch(p->p.toString().endsWith(".tsv")),"Partial result table admitted");
            }
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertFalse(Files.exists(dest.resolve("work")));
        return dest;
    }

    @Test void helpNamesInputAndOptionalChecks() {
        String text=invoke(0,"--help");
        for (String key:List.of("audit","--input","--map","--threshold","--rscript","--out"))
            assertTrue(text.contains(key),text);
    }

    @Test void pairCountsUseOnlyGenesTestedInBothStudiesInEncounterOrder() throws IOException {
        String input=INPUT+"M\tBRCA2\t1\t0.2\n"
                + "A\tBRCA2\t3\t0.0005\nZ\tBRCA2\t2\t0.0004\n"
                + "M\tMSH6\t1\t0.0002\nA\tMSH6\t2\t0.0004\n"
                + "Z\tDCX\t-72971065.6316161\t0\n";
        Path dest=audit(0,input,MAP);
        assertEquals(List.of(PAIRS,"Z\tA\t2\t2\t1\t1\t1","Z\tM\t1\t1\t0\t0\t0","A\tM\t2\t2\t1\t1\t1"),
                Files.readAllLines(dest.resolve("pairs.tsv")));
    }

    @Test void strictCutoffIncludesZeroPAndExcludesTheThreshold() throws IOException {
        String input=INPUT+"A\tDCX\t-3\t0\nZ\tDCX\t-1\t1\n";
        Path first=audit(0,input,MAP);
        Path second=audit(0,input,MAP,"--threshold","1");
        assertEquals(List.of(PAIRS,"Z\tA\t2\t1\t1\t0\t0"),Files.readAllLines(first.resolve("pairs.tsv")));
        assertEquals(List.of(PAIRS,"Z\tA\t2\t1\t2\t1\t0"),Files.readAllLines(second.resolve("pairs.tsv")));
    }

    @Test void onlyStrictlyAlignedSignsContributeToConcordance() throws IOException {
        String input=HEADER+"Z\tATM\t-2\t0\nA\tATM\t-4\t0\n"
                + "Z\tBRCA2\t1\t0\nA\tBRCA2\t-3\t0\n"
                + "Z\tDCX\t0\t0\nA\tDCX\t0\t0\n"
                + "Z\tMSH6\t-1\t0\nA\tMSH6\t0\t0\n";
        Path dest=audit(0,input,MAP);
        assertEquals(List.of(PAIRS,"Z\tA\t4\t4\t4\t4\t1"),Files.readAllLines(dest.resolve("pairs.tsv")));
    }

    @Test void aliasesStayDistinctAndUnmappedGenesStillJoinByRawId() throws IOException {
        String input=HEADER+"Z\tFAD1\t1\t0\nA\tBRCA2\t2\t0\n"
                + "Z\tUNLISTED\t1\t0\nA\tUNLISTED\t-1\t0\n";
        Path dest=audit(0,input,MAP);
        assertEquals(List.of(PAIRS,"Z\tA\t1\t1\t1\t1\t0"),Files.readAllLines(dest.resolve("pairs.tsv")));
        var lines=Files.readAllLines(dest.resolve("symbols.tsv"));
        assertEquals("Gene\tApproved\tSuggested.Symbol",lines.get(0));
        assertEquals(4,lines.size());
        assertEquals(Set.of("FAD1\tFALSE\tBRCA2","BRCA2\tTRUE\tBRCA2","UNLISTED\tFALSE\tNA"),
                Set.copyOf(lines.subList(1,lines.size())));
    }

    @Test void disjointStudiesStillHaveAnExplicitPair() throws IOException {
        Path dest=audit(0,HEADER+"Z\tATM\t1\t0\nA\tMSH6\t1\t0\n",MAP);
        assertEquals(List.of(PAIRS,"Z\tA\t0\t0\t0\t0\t0"),Files.readAllLines(dest.resolve("pairs.tsv")));
    }

    @Test void missingInputOrMapSkipsAnalysis() throws IOException {
        audit(3,null,MAP);
        audit(3,INPUT,null);
    }

    @Test void noStudiesOrOnlyOneStudySkipsAnalysis() throws IOException {
        audit(3,HEADER,MAP);
        audit(3,HEADER+"Z\tATM\t2\t0\nZ\tMSH6\t1\t0\n",MAP);
    }

    @Test void missingRequestedRscriptSkipsWithoutPublishingNativeResults() throws IOException {
        audit(3,INPUT,MAP,"--rscript",tmp.resolve("missing Rscript").toString());
    }

    @Test void duplicateStudyGeneFailsEvenWithDifferentScores() throws IOException {
        audit(2,INPUT+"Z\tATM\t5\t0.7\n",MAP);
    }

    @Test void missingAndDuplicateHeadersFailWithoutNameRepair() throws IOException {
        audit(2,INPUT.replace("Z_score","Z"),MAP);
        audit(2,INPUT.replace("Gene","Gene\tGene"),MAP);
        audit(2,INPUT,MAP.replace("Approved.Symbol","Approved"));
    }

    @Test void invalidNumericsAndInvalidProbabilitiesFail() throws IOException {
        for (String value:List.of("NaN","Infinity","-Infinity","NA")) {
            audit(2,INPUT.replace("-3",value),MAP);
            audit(2,INPUT.replace("0.0001",value),MAP);
        }
        for (String p:List.of("-0.001","1.0001")) audit(2,INPUT.replace("0.0001",p),MAP);
    }

    @Test void cutoffMustBeFinitePositiveAndAtMostOne() throws IOException {
        for (String cutoff:List.of("0","-0.1","1.1","NaN","Infinity"))
            audit(2,INPUT,MAP,"--threshold",cutoff);
    }
}
