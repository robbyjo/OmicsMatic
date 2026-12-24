/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.math3.special.Erf;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class RemetaScoresTest {
    @TempDir Path temp;
    private static final String X = "1:100:A:G", Y = "1:110:C:T", Z = "1:120:G:C";
    private static final String HEADER =
            "Name\tChr\tPos\tRef\tAlt\tTrait\tCohort\tModel\tEffect\tLCI_Effect\tUCI_Effect\tPval\tAAF\t"
            + "Num_Cases\tCases_Ref\tCases_Het\tCases_Alt\tNum_Controls\tControls_Ref\tControls_Het\tControls_Alt\tInfo\n";
    private static final String STUDIES = "cohort\thtp\tld\nA\tA.htp\tA.ld\nB\tB.htp\tB.ld\n";
    private static final String ANNO = X + " G loss\n" + Y + " G miss\n";
    private static final String SETS = "G 1 100 " + X + "," + Y + "\n";
    private Path data;

    private static String row(String cohort, String id, int het, double score, double variance) {
        String[] a = id.split(":");
        double p = Erf.erfc(Math.abs(score) / Math.sqrt(2 * variance));
        // Some REGENIE files report SCORE for the minor allele. Only the effect determines the sign.
        return id + "\t1\t" + a[1] + "\t" + a[2] + "\t" + a[3] + "\tY\t" + cohort
                + "\tADD-WGR\t" + score / variance + "\tNA\tNA\t" + p + "\t" + het / 20000.0
                + "\t10000\t" + (10000-het) + "\t" + het + "\t0\tNA\tNA\tNA\tNA\tSCORE="
                + Math.abs(score) + ";SKATV=" + variance + "\n";
    }

    private void write(String name, String content) throws IOException {
        Files.writeString(data.resolve(name),content);
    }

    private static String ld(double r) {
        return "G\n1\n" + X + " " + Y + "\n1 9\n1\n0 1 " + r + "\n";
    }

    @BeforeEach void prepare() throws IOException {
        data = Files.createDirectory(temp.resolve("cohorts"));
        write("studies.tsv",STUDIES);
        write("sets",SETS);
        write("annotations",ANNO);
        write("masks","M loss,miss\n");
        write("A.htp",HEADER + row("A",X,1,1.5,1) + row("A",Y,240,-.75,4));
        write("B.htp",HEADER + row("B",X,1,.5,4) + row("B",Y,160,2.75,9));
        write("A.ld",ld(.5));
        write("B.ld",ld(-.25));
    }

    private Path run(int code, String... extra) throws IOException {
        var options = new LinkedHashMap<String,String>();
        options.put("--studies",data.resolve("studies.tsv").toString());
        options.put("--trait","Y");
        options.put("--merge-precision","full");
        options.put("--set-list",data.resolve("sets").toString());
        options.put("--anno-file",data.resolve("annotations").toString());
        options.put("--mask-def",data.resolve("masks").toString());
        options.put("--burden-aaf-bins","0.001,0.01");
        options.put("--burden-singleton-def","across");
        options.put("--skato-max-aaf","0.01");
        options.put("--acatv-max-aaf","0.01");
        Path dir = temp.resolve(UUID.randomUUID().toString());
        options.put("--out",dir.toString());
        for (int i = 0; i < extra.length; i += 2) options.put(extra[i],extra[i+1]);
        var args = new ArrayList<>(List.of("score"));
        options.forEach((k,v) -> { args.add(k); args.add(v); });
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(code,RemetaMerge.run(args.toArray(String[]::new),console,console),log::toString);
        }
        if (code != 0) {
            var marker = code == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString(UTF_8).contains(marker),log::toString);
            assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains(marker));
            try (var files = Files.list(dir)) {
                assertFalse(files.anyMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return dir;
    }

    private static List<Map<String,String>> read(Path file) throws IOException {
        try (var table = AnalysisFileSupport.open(file,"gene","test","n","p","log10p")) {
            return table.getRecords().stream().map(r -> r.toMap()).toList();
        }
    }

    private static double value(List<Map<String,String>> rows, String test, String bin, int count) {
        var matches = rows.stream().filter(r -> r.get("gene").equals("G") && r.get("test").equals(test)
                && (bin == null || (bin.equals(r.get("bin")) && "M".equals(r.get("mask"))))).toList();
        assertEquals(1,matches.size(),() -> test + " " + bin + " in " + rows);
        var result = matches.get(0);
        assertEquals(count,Integer.parseInt(result.get("n")));
        double p = Double.parseDouble(result.get("p"));
        assertTrue(p > 0 && p <= 1);
        assertEquals(-Math.log10(p),Double.parseDouble(result.get("log10p")),1e-11);
        return p;
    }

    private static double acat(double... p) {
        double t = 0;
        for (double x : p) t += 1 / Math.tan(Math.PI * x);
        return Math.atan2(1,t/p.length) / Math.PI;
    }

    @Test void poolScoresAndRescaleLdBeforeCombiningTheThreeFamilies() throws IOException {
        Path dir = run(0);
        var masks = read(dir.resolve("results.tsv"));
        assertEquals(5,masks.size());
        double narrow = value(masks,"BURDEN","0.001",1);
        double broad = value(masks,"BURDEN","0.01",2);
        // Pooled scores (2,2), variances (5,13), covariance .5*sqrt(1*4) - .25*sqrt(4*9) = -.5.
        assertEquals(Erf.erfc(2/Math.sqrt(10)),narrow,1e-11);
        assertEquals(Erf.erfc(4/Math.sqrt(34)),broad,1e-11);
        value(masks,"SKAT","0.01",2);
        double skato = value(masks,"SKATO-ACAT","0.01",2);
        // AAC=2 fails the default ACAT-V threshold, leaving Y alone.
        double acatv = value(masks,"ACATV","0.01",1);
        assertEquals(Erf.erfc(2/Math.sqrt(26)),acatv,1e-11);
        var genes = read(dir.resolve("gene.tsv"));
        assertEquals(4,genes.size());
        double burden = acat(narrow,broad);
        assertEquals(burden,value(genes,"BURDEN-ACAT",null,2),1e-11);
        assertEquals(skato,value(genes,"SKATO-ACAT",null,1),1e-11);
        assertEquals(acatv,value(genes,"ACATV-ACAT",null,1),1e-11);
        assertEquals(acat(burden,skato,acatv),value(genes,"GENE_P",null,3),1e-11);
    }

    @Test void withinAndAcrossSingletonsDifferAtOneCopyPerCohort() throws IOException {
        var within = read(run(0,"--burden-singleton-def","within").resolve("results.tsv"));
        assertEquals(Erf.erfc(2/Math.sqrt(10)),value(within,"BURDEN","singleton",1),1e-11);
        for (String rule : List.of("across","omit")) {
            var masks = read(run(0,"--burden-singleton-def",rule).resolve("results.tsv"));
            assertTrue(masks.stream().noneMatch(r -> "singleton".equals(r.get("bin"))));
        }
    }

    @Test void maxFrequencyDropsTheVariantAtTheInclusivePooledBoundary() throws IOException {
        // Y is exactly 1% overall but has AAF 1.2% in A.
        var masks = read(run(0,"--af-strategy","max","--acatv-min-aac","1").resolve("results.tsv"));
        double p = Erf.erfc(2/Math.sqrt(10));
        assertEquals(p,value(masks,"BURDEN","0.01",1),1e-11);
        assertEquals(p,value(masks,"ACATV","0.01",1),1e-11);
    }

    @Test void betaBurdenWeightsUsePooledFrequency() throws IOException {
        var masks = read(run(0,"--burden-weight-strategy","beta").resolve("results.tsv"));
        double x = Math.pow(1-2.0/40000,24), y = Math.pow(.99,24);
        double variance = 5*x*x + 13*y*y - x*y;
        assertEquals(Erf.erfc((2*x+2*y)/Math.sqrt(2*variance)),value(masks,"BURDEN","0.01",2),1e-11);
    }

    @Test void zeroAndSingularCorrelationAreValid() throws IOException {
        write("A.ld","G\n1\n" + X + " " + Y + "\n1 9\n0\n");
        write("B.ld",ld(1));
        var masks = read(run(0).resolve("results.tsv"));
        assertEquals(Erf.erfc(4/Math.sqrt(60)),value(masks,"BURDEN","0.01",2),1e-11);
    }

    @Test void gzipAndRelativeStudyPaths() throws IOException {
        try (var gz = new GZIPOutputStream(Files.newOutputStream(data.resolve("A.htp.gz")))) {
            Files.copy(data.resolve("A.htp"),gz);
        }
        write("studies.tsv",STUDIES.replace("A.htp","A.htp.gz"));
        var masks = read(run(0).resolve("results.tsv"));
        assertEquals(Erf.erfc(4/Math.sqrt(34)),value(masks,"BURDEN","0.01",2),1e-11);
    }

    @Test void missingCohortFilesSkipTheAnalysis() throws IOException {
        for (String name : List.of("B.htp","B.ld")) {
            write("studies.tsv",STUDIES.replace(name,"absent"));
            run(3);
        }
    }


    @Test void strictAndInclusiveFrequencyAreSeparateChoices() throws IOException {
        var rows = read(run(0, "--cutoff-rule","lt").resolve("results.tsv"));
        assertEquals(Erf.erfc(2/Math.sqrt(10)), value(rows, "BURDEN", "0.01", 1), 1e-11);
        assertFalse(rows.stream().anyMatch(r -> r.get("test").equals("ACATV")));
        run(2, "--cutoff-rule", "nearest");
        run(2, "--burden-aaf-bins", "0.01,1e-2");
    }

    @Test void perfectLdWithPositiveRoundingResidueRejectsProjection() throws IOException {
        write("studies.tsv","cohort\thtp\tld\nA\tA.htp\tA.ld\n");
        write("sets","G 1 100 " + X + "\n");
        write("cond","G " + Y + "\n");
        write("A.htp",HEADER + row("A",X,20,1,3) + row("A",Y,20,1,1));
        write("A.ld",ld(1));
        var dir = run(2,"--condition-map",data.resolve("cond").toString());
        assertTrue(Files.readString(dir.resolve("WARNINGS.md")).contains("perfect LD"));
    }

    @Test void conditionAfterPoolingInsteadOfConditioningEachCohort() throws IOException {
        for (String name : List.of("A", "B")) {
            boolean first = name.equals("A");
            write(name+".htp", Files.readString(data.resolve(name+".htp"))
                    + row(name,Z,4000,first?2:-1,first?4:1));
            // Cov(X,Z)=1 in A and 0 in B. Cov(Y,Z)=0.5 in A and -0.75 in B.
            write(name+".ld","G\n1\n" + X + " " + Y + " " + Z + "\n1 2 3\n3\n"
                    + (first ? "0 1 0.5\n0 2 0.5\n1 2 0.125\n" : "0 1 -0.25\n0 2 0\n1 2 -0.25\n"));
        }
        write("cond","G "+Z+"\n");
        String[] option = {"--condition-map",data.resolve("cond").toString()};
        var dir = run(0,option);
        var rows = read(dir.resolve("results.tsv"));
        assertEquals(Erf.erfc((4-.75/5)/Math.sqrt(2*(17-.75*.75/5))),
                value(rows,"BURDEN","0.01",2),1e-11);
        assertEquals(Erf.erfc((2-1.0/5)/Math.sqrt(2*(5-1.0/5))),
                value(rows,"BURDEN","0.001",1),1e-11);
        write("cond","G "+X+"\n");
        run(2,option);
        write("cond","G "+Z+"\n");
        write("B.htp", Files.readString(data.resolve("B.htp")).replace(row("B",Z,4000,-1,1),""));
        run(2,option);
    }

    @Test void varianceRecoveryAndMissingValueDiagnostics() throws IOException {
        var path = data.resolve("A.htp");
        String original = Files.readString(path);
        write("A.htp", original.replace(";SKATV=1.0","").replace("SKATV=4.0","SKATV=0.0001"));
        Path dir = run(0);
        String scores = Files.readString(dir.resolve("scores.tsv"));
        assertTrue(scores.contains("DERIVED") && scores.contains("RECOMPUTED"));
        assertEquals(Erf.erfc(4/Math.sqrt(34)),
                value(read(dir.resolve("results.tsv")),"BURDEN","0.01",2),1e-10);
        write("A.htp",original.replace("SKATV=1.0","SKATV=inf"));
        Path missing = run(0);
        assertTrue(Files.readString(missing.resolve("scores.tsv")).contains("EXCLUDED_P_OR_SKATV"));
        assertTrue(Files.readString(missing.resolve("WARNINGS.md")).contains("INCOMPLETE COHORT COVERAGE"));
    }

    @Test void reproduceHtpMaskPrecisionAndPreserveSeparateRawValues() throws IOException {
        var dir = run(0, "--merge-precision","htp");
        try (var rows = AnalysisFileSupport.open(dir.resolve("results.tsv"), "test", "p", "merge_log10p")) {
            for (var row : rows) {
                if (row.get("test").equals("SKAT")) continue;
                String p = String.format(Locale.ROOT, "%.6g", Double.parseDouble(row.get("p")));
                assertEquals(-Math.log10(Double.parseDouble(p)), Double.parseDouble(row.get("merge_log10p")),1e-13);
            }
        }
        assertEquals(420.123457,RemetaScores.htpLog(420.123456789),1e-12);
        assertEquals(0,RemetaScores.htpLog(0));
    }

    @Test void rejectBrokenLdRecords() throws IOException {
        for (String invalid : List.of(ld(1.01), ld(Double.NaN), ld(.4).replace("1 9","1 0"),
                ld(.4).replace("0 1","0 2"), ld(.4).replace("0 1 0.4","0 1"),
                ld(.4).replace(Y,"1:110:T:C"), "G\n1\n" + X + "\n1\n0\n")) {
            write("B.ld",invalid);
            run(2);
        }
    }

    @Test void rejectIndefiniteLdEvenWhenPairwiseCorrelationsAreValid() throws IOException {
        write("sets",SETS.strip() + "," + Z + "\n");
        write("annotations",ANNO + Z + " G miss\n");
        for (String study : List.of("A","B")) {
            String input = Files.readString(data.resolve(study + ".htp"));
            write(study + ".htp",input + row(study,Z,25,1,2));
            write(study + ".ld","G\n1\n" + X + " " + Y + " " + Z + "\n1 9 3\n3\n"
                    + "0 1 0.9\n0 2 0.9\n1 2 -0.9\n");
        }
        run(2);
    }

    @Test void mismatchedAllelesAndDuplicateStudiesCannotBePooled() throws IOException {
        var text = Files.readString(data.resolve("B.htp"));
        write("B.htp",text.replace("\t110\tC\tT\t","\t110\tT\tC\t"));
        run(2);
        write("B.htp",text);
        write("studies.tsv",STUDIES + "B\tB.htp\tB.ld\n");
        run(2);
    }

    @Test void missingOrNonfiniteScoresAndDuplicateRecordsRejectPartialResults() throws IOException {
        var text = Files.readString(data.resolve("B.htp"));
        for (String invalid : List.of(text.replace("SCORE=","OTHER="),
                text.replace("SCORE=0.5","SCORE=NaN"), text + row("B",Y,160,2.75,9))) {
            write("B.htp",invalid);
            run(2);
        }
    }
}
