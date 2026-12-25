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
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkTestMissingTest {
    @TempDir Path dir;
    private int attempt;
    private static final String SIX = "A dad 0 0 1 2\nA mom 0 0 2 2\nA child dad mom 2 2\n"
            + "B dad 0 0 1 1\nB mom 0 0 2 1\nB child dad mom 2 1\n";
    private static final String EXTRA = "A unknown 0 0 0 2\nA zero 0 0 1 0\nA na 0 0 2 NA\nA neg 0 0 1 -9\n";
    private static final String[] LEDGER = ("BIM_ROW CHR SNP BP CASE_MISSING CASE_TOTAL CONTROL_MISSING "
            + "CONTROL_TOTAL F_MISS_A F_MISS_U P LOG_P STATUS EXCLUDE").split(" ");

    private Path run(int expected, String... options) {
        Path out = dir.resolve("run-" + ++attempt);
        var args = new ArrayList<>(List.of("--task","test-missing","--bfile",dir.resolve("panel").toString(),
                "--out",out.toString()));
        args.addAll(List.of(options));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log,true,UTF_8)) {
            int rc = PlinkToolsCli.run(args.toArray(String[]::new),stream,stream);
            assertEquals(expected,rc,() -> args + "\n" + log.toString(UTF_8));
        }
        if (expected != 0) {
            assertTrue(log.toString(UTF_8).contains(expected == 3 ? "SKIP3" : "FAIL2"),log.toString(UTF_8));
            for (String file : List.of("variants.tsv","plink.missing","filtered.bed","filtered.bim","filtered.fam"))
                assertFalse(Files.exists(out.resolve(file)),file);
        }
        return out;
    }

    // Direct BED codes. A and B are homozygotes, H a heterozygote and - a no-call.
    private static byte[] bed(String... calls) {
        var bytes = new ByteArrayOutputStream();
        bytes.writeBytes(new byte[]{0x6c,0x1b,1});
        for (String row : calls) {
            for (int i=0;i<row.length();i+=4) {
                int packed = 0;
                for (int j=0;j<4 && i+j<row.length();j++) {
                    int code = "A-HB".indexOf(row.charAt(i+j));
                    assertTrue(code >= 0);
                    packed |= code << (2*j);
                }
                bytes.write(packed);
            }
        }
        return bytes.toByteArray();
    }

    private void panel(String fam, String bim, String... calls) throws IOException {
        assertEquals(bim.lines().count(),calls.length);
        for (String row : calls) assertEquals(fam.lines().count(),row.length());
        Files.writeString(dir.resolve("panel.fam"),fam);
        Files.writeString(dir.resolve("panel.bim"),bim);
        Files.write(dir.resolve("panel.bed"),bed(calls));
    }

    private static Map<String,Map<String,String>> rows(Path out, String name, String... columns)
            throws IOException {
        var result = new LinkedHashMap<String,Map<String,String>>();
        try (var table = PhmTables.open(out.resolve(name),columns)) {
            for (var r : table) {
                assertTrue(r.isConsistent());
                assertNull(result.put(r.get("SNP"),r.toMap()));
            }
        }
        return result;
    }

    private static Map<String,Map<String,String>> ledger(Path out) throws IOException {
        return rows(out,"variants.tsv",LEDGER);
    }

    private static Map<String,Map<String,String>> report(Path out) throws IOException {
        assertEquals("CHR\tSNP\tF_MISS_A\tF_MISS_U\tP",Files.readAllLines(out.resolve("plink.missing")).get(0));
        return rows(out,"plink.missing","CHR","SNP","F_MISS_A","F_MISS_U","P");
    }

    private static void check(Map<String,String> row, String status, boolean excluded, int... counts) {
        assertEquals(status,row.get("STATUS"),row.toString());
        assertEquals(Boolean.toString(excluded),row.get("EXCLUDE"),row.toString());
        int[] observed = List.of("CASE_MISSING","CASE_TOTAL","CONTROL_MISSING","CONTROL_TOTAL")
                .stream().mapToInt(k -> Integer.parseInt(row.get(k))).toArray();
        assertArrayEquals(counts,observed,row.toString());
    }

    private static void p(Map<String,String> row, double expected) {
        assertEquals(expected,Double.parseDouble(row.get("P")),expected*1e-12);
        assertEquals(Math.log(expected),Double.parseDouble(row.get("LOG_P")),1e-12);
    }

    @Test void filtersOnlyDifferentialRowsAndKeepsAllSamplesAndPackedGenotypes() throws IOException {
        String fam = SIX + EXTRA;
        String keep = "1 complete 0 10 A G\n1 empty 0 30 A G\n1 balanced 0 40 T C\n";
        String bim = keep.replace("1 empty","1 biased 0 20 C T\n1 empty");
        String complete = "AHBBAH----", empty = "------AAAA", balanced = "-AHB-HBAAB";
        panel(fam,bim,complete,"---AHBA---",empty,balanced);
        Path out = run(0,"--min-missingness-p","0.11","--pfilter","0.11","--write-bed","true");
        var rows = ledger(out);
        assertEquals(List.of("complete","biased","empty","balanced"),List.copyOf(rows.keySet()));
        check(rows.get("complete"),"NO_MISSING",false,0,3,0,3);
        check(rows.get("biased"),"OK",true,3,3,0,3);
        check(rows.get("empty"),"ALL_MISSING",false,3,3,3,3);
        check(rows.get("balanced"),"OK",false,1,3,1,3);
        p(rows.get("biased"),0.1);
        p(rows.get("balanced"),1);
        var reported = report(out);
        assertEquals(List.of("biased"),List.copyOf(reported.keySet()));
        var hit = reported.get("biased");
        assertEquals(1,Double.parseDouble(hit.get("F_MISS_A")));
        assertEquals(0,Double.parseDouble(hit.get("F_MISS_U")));
        assertEquals(0.1,Double.parseDouble(hit.get("P")),1e-12);
        assertArrayEquals(bed(complete,empty,balanced),Files.readAllBytes(out.resolve("filtered.bed")));
        assertArrayEquals(fam.strip().split("\\s+"),Files.readString(out.resolve("filtered.fam")).strip().split("\\s+"));
        assertArrayEquals(keep.strip().split("\\s+"),Files.readString(out.resolve("filtered.bim")).strip().split("\\s+"));
        assertEquals(bim,Files.readString(dir.resolve("panel.bim")));
        assertArrayEquals(bed(complete,"---AHBA---",empty,balanced),Files.readAllBytes(dir.resolve("panel.bed")));
    }

    @Test void pfilterIsInclusiveAndIndependentOfTheStrictExclusionCutoff() throws IOException {
        panel("F a 0 0 1 2\nF b 0 0 1 2\nF c 0 0 2 2\nF d 0 0 2 1\n","1 v 0 100 T C\n","AHB-");
        Path equal = run(0,"--min-missingness-p","0.25","--pfilter","0.25","--midp","false");
        var v = ledger(equal).get("v");
        check(v,"OK",false,0,3,1,1);
        p(v,0.25);
        assertTrue(report(equal).containsKey("v"));
        assertFalse(Files.exists(equal.resolve("filtered.bed")));
        Path above = run(0,"--min-missingness-p","0.26","--pfilter","0.24");
        check(ledger(above).get("v"),"OK",true,0,3,1,1);
        assertTrue(report(above).isEmpty());
        Path mid = run(0,"--midp","true","--min-missingness-p","0.2");
        check(ledger(mid).get("v"),"OK",true,0,3,1,1);
        p(ledger(mid).get("v"),0.125);
        assertEquals(0.125,Double.parseDouble(report(mid).get("v").get("P")),1e-12);
    }

    @Test void unknownSexAndAlternativeCodingChangeOnlyEligibleSamples() throws IOException {
        panel(SIX + EXTRA,"1 v 0 11 A C\n","--HBAHA---");
        var ordinary = ledger(run(0)).get("v");
        check(ordinary,"OK",false,2,3,0,3);
        assertEquals(2.0/3,Double.parseDouble(ordinary.get("F_MISS_A")),1e-12);
        check(ledger(run(0,"--allow-no-sex","true")).get("v"),"OK",false,2,4,0,3);
        panel("F a 0 0 1 1\nF b 0 0 2 1\nF c 0 0 2 0\nF d 0 0 2 0\nF e 0 0 1 -9\n",
                "1 v 0 11 A C\n","--BH-");
        check(ledger(run(0,"--binary-coding","0/1")).get("v"),"OK",false,2,2,0,2);
    }

    @Test void heterozygotesAndMaleOnlyYUseChromosomeSpecificRules() throws IOException {
        panel(SIX,"X x 0 1 C T\nY y 0 2 C T\nXY par 0 3 C T\nMT mt 0 4 C T\n",
                "HHHAH-","H--A--","HHHAH-","HHHAH-");
        var rows = ledger(run(0,"--binary-coding","1/2"));
        check(rows.get("x"),"OK",false,1,3,1,3);
        check(rows.get("y"),"OK",false,1,1,0,1);
        check(rows.get("par"),"OK",false,0,3,1,3);
        check(rows.get("mt"),"OK",false,0,3,1,3);
    }

    @Test void yRequiresBothGroupsAmongMales() throws IOException {
        panel("F a 0 0 1 2\nF b 0 0 1 2\nF c 0 0 2 1\n","1 a 0 1 A G\nY y 0 2 A G\n","-AB","-AB");
        Path out = run(0);
        check(ledger(out).get("y"),"NO_GROUP",false,1,2,0,0);
        assertEquals(List.of("a"),List.copyOf(report(out).keySet()));
    }

    private static String balancedFam(int n) {
        var fam = new StringBuilder();
        for (int i=0;i<2*n;i++) fam.append("F I").append(i).append(" 0 0 2 ").append(i<n ? 2 : 1).append('\n');
        return fam.toString();
    }

    @Test void r022ThresholdSeparatesTwoAdjacentCounts() throws IOException {
        panel(balancedFam(12),"1 eleven 0 11 A G\n1 ten 0 12 A G\n",
                "-".repeat(11)+"A".repeat(13),"-".repeat(10)+"A".repeat(14));
        var rows = ledger(run(0,"--min-missingness-p","1e-5"));
        check(rows.get("eleven"),"OK",true,11,12,0,12);
        check(rows.get("ten"),"OK",false,10,12,0,12);
        // Twice the extreme table probability at each set of fixed margins.
        p(rows.get("eleven"),24.0/2496144);
        p(rows.get("ten"),132.0/1961256);
    }

    @Test void exactLogTailSurvivesUnderflow() throws IOException {
        int n = 1024;
        panel(balancedFam(n),"1 v 0 5 A C\n","-".repeat(n)+"A".repeat(n));
        var row = ledger(run(0,"--min-missingness-p","1e-5")).get("v");
        check(row,"UNDERFLOW",true,n,n,0,n);
        assertEquals(0,Double.parseDouble(row.get("P")));
        double log = Math.log(2);
        for (int i=1;i<=n;i++) log -= Math.log((n+i)/(double)i);
        assertEquals(log,Double.parseDouble(row.get("LOG_P")),1e-9);
    }

    @Test void rejectsMalformedInputsAndUnsafeFilterRequests() throws IOException {
        String bim = "1 v 0 4 C T\n";
        panel(SIX,bim,"---AHB");
        run(2,"--write-bed","true");
        run(2,"--min-missingness-p","NaN");
        run(2,"--pfilter","1.1");
        run(2,"--midp","maybe");
        run(2,"--binary-coding","1/3");
        panel(SIX.replace("dad 0 0 1 2","dad 0 0 1 3"),bim,"---AHB");
        run(2);
        panel(SIX,bim,"---AHB");
        Files.write(dir.resolve("panel.bed"),new byte[]{108,27,1,0});
        run(2,"--write-bed","true","--min-missingness-p","0.05");
    }

    @Test void skipsUnavailablePanelOrMissingGroup() throws IOException {
        run(3);
        panel("F a 0 0 1 2\nF b 0 0 2 2\nF c 0 0 0 1\n","1 v 0 11 A C\n","-BH");
        run(3);
        check(ledger(run(0,"--allow-no-sex","true")).get("v"),"OK",false,1,2,0,1);
    }

    @Test void separateRateAndMultiplicityCriteriaHaveStrictCutoffs() throws IOException {
        panel(balancedFam(50),"1 exactly 0 10 A G\n1 above 0 11 A G\n",
                "-".repeat(6)+"A".repeat(44)+"-".repeat(5)+"A".repeat(45),
                "-".repeat(7)+"A".repeat(43)+"-".repeat(5)+"A".repeat(45));
        var gaps = ledger(run(0,"--max-missingness-gap","0.02"));
        check(gaps.get("exactly"),"OK",false,6,50,5,50);
        check(gaps.get("above"),"OK",true,7,50,5,50);
        assertEquals("0.02",gaps.get("exactly").get("ABS_GAP"));
        assertEquals("true",gaps.get("above").get("FAIL_GAP"));
        panel(SIX,"1 biased 0 1 C T\n","---AAA");
        var adjusted = ledger(run(0,"--bonferroni-tests","3","--min-missingness-p","0.2"));
        check(adjusted.get("biased"),"OK",false,3,3,0,3);
        assertEquals(.3,Double.parseDouble(adjusted.get("biased").get("ADJUSTED_P")),1e-14);
        run(2,"--bonferroni-tests","0");
        run(2,"--max-missingness-gap","1.1");
        run(2,"--min-missingness-p",".2","--write-bed","true");
    }

    @Test void duplicateSnpLabelsRemainDistinctAndBimOrderControlsFiltering() throws IOException {
        String fam = balancedFam(34);
        String bim = "1 v 0 4 A G\n1 v 0 5 A G\n";
        String keep = "H".repeat(31)+"-".repeat(4)+"A".repeat(33);
        panel(fam,bim,"-".repeat(34)+"A".repeat(34),keep);
        Path out = run(0,"--min-missingness-p","1e-5","--write-bed","true");
        assertEquals(3,Files.readAllLines(out.resolve("variants.tsv")).size());
        assertEquals("1 v 0 5 A G",Files.readString(out.resolve("filtered.bim")).strip());
        assertArrayEquals(bed(keep),Files.readAllBytes(out.resolve("filtered.bed")));
    }
}
