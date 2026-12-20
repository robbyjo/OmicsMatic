/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.LinkedHashMap;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class PlinkDosageCliTest {
    @TempDir Path folder;

    private Path run(int expected, String name, String... options) throws Exception {
        Path dir = folder.resolve(name);
        var args = new ArrayList<>(List.of("--task","dosage","--no-config","--no-log","--out",dir.toString()));
        args.addAll(List.of(options));
        var text = new ByteArrayOutputStream();
        try (var stream = new PrintStream(text)) {
            assertEquals(expected,PlinkToolsCli.run(args.toArray(String[]::new),stream,stream),text::toString);
        }
        if (expected != 0) {
            assertFalse(Files.exists(dir.resolve("qualified.tsv")));
            assertFalse(Files.exists(dir.resolve("results.tsv")));
            assertFalse(Files.exists(dir.resolve("candidates.tsv")));
            assertFalse(Files.exists(dir.resolve("work")));
            assertTrue(text.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"),text::toString);
        }
        return dir;
    }

    private String input(String name,String content) throws Exception {
        return Files.writeString(folder.resolve(name),content).toString();
    }

    @Test void javaScreenWithoutPlink() throws Exception {
        String header = "ID\tBETA\tSE\tP\tMAF\tINFO\n";
        String keep = "x\t-5\t0.3\t0.001\t0.1\t0.3\n";
        String file = input("s.tsv",header+keep+"y\t0.2\t0.1\t0.7\t0.05\t0.5\n");
        Path result = run(0,"screen","--operation","cohort-qc","--summary",file,"--cases","100","--controls","470");
        assertEquals(header+keep,Files.readString(result.resolve("qualified.tsv")).replace("\r",""));
        assertTrue(Files.readString(result.resolve("cohort-qc.tsv")).contains("EFFECTIVE_COUNT_LE_5"));
        assertTrue(Files.exists(result.resolve("WARNINGS.md")));
        run(2,"wrong-mode","--operation","cohort-qc","--summary",file,"--cases","100","--controls","470",
                "--stat","r2");
        run(3,"absent","--operation","cohort-qc","--summary",file+".missing","--cases","100","--controls","470");
    }

    @Test void missingRuntimeAndConflictingArguments() throws Exception {
        String missing = folder.resolve("no-runtime").toString();
        var result = run(3,"skip","--operation","ld","--home",missing,"--vcf","test.vcf","--dosage","DS");
        String message = Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(message.contains("SKIP3") && message.contains("install_plink.py"));
        run(2,"conflict","--operation","ld","--home",missing,"--bgen","one","--ref-mode","ref-first","--pfile","two");
        run(2,"field","--operation","ld","--vcf","input.vcf","--home",missing);
        run(2,"typo","--operation","ld","--model","linear","--home",missing,"--pfile","two");
    }

    @Test void requireNamedVcfFieldAndBiallelicVariants() throws Exception {
        String h = "##fileformat=VCFv4.2\n##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"Dose\">\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\n";
        String data = h+"1\t4\tv\tA\tG\t.\tPASS\t.\tGT:DS\t0/1:0.8\t./.:.\n";
        Path path = Path.of(input("ok.vcf",data));
        var meta = new LinkedHashMap<String,Object>();
        var warnings = new ArrayList<String>();
        PlinkDosageReports.checkVcf(path,"DS",meta,warnings);
        assertEquals(1L,meta.get("vcf_dosage_missing"));
        assertEquals(1,warnings.size());
        assertThrows(java.io.IOException.class,()->PlinkDosageReports.checkVcf(path,"GP",meta,warnings));
        Path missing = Path.of(input("missing.vcf",data.replace("0/1:0.8","0/1:.")));
        assertThrows(java.io.IOException.class,()->PlinkDosageReports.checkVcf(missing,"DS",meta,warnings));
        String pvar = "#CHROM\tPOS\tID\tREF\tALT\tINFO\n1\t4\tv\tA\tG\tR2=0.9\n";
        var markers = PlinkDosageReports.markers(Path.of(input("panel.pvar",pvar)),true);
        assertEquals("G",markers.get("v").alt());
        for (String s : List.of(pvar.replace("G\t","G,C\t"),pvar.replace("R2","DR2"),pvar.replace("R2=0.9","R2=."))) {
            Path bad = Path.of(input("bad.pvar",s));
            assertThrows(java.io.IOException.class,()->PlinkDosageReports.markers(bad,true));
        }
    }

    @Test void exactCandidateRulesAndAlleleChecks() throws Exception {
        var marker = new PlinkDosageReports.Marker("1","25","C","T");
        var panel = Map.of("a",marker,"b",marker,"c",marker);
        String h = "ID\tA1\tP\tINFO\n";
        String content = h+"a\tT\t2.5e-8\t1\nb\tC\t1e-9\t0.8\nc\tT\t2.49999999999999999999e-8\t0.800000000000000000001\n";
        var f = Path.of(input("assoc.tsv",content));
        assertEquals(1,PlinkDosageReports.candidates(f,folder,panel,true,new LinkedHashMap<>()));
        assertEquals(List.of("ID\tA1\tP","c\tT\t2.49999999999999999999e-8"),Files.readAllLines(folder.resolve("candidates.tsv")));
        for (String row : List.of("b\tG\t1e-8\t1","d\tC\t1e-9\t1","c\tT\t1e-9\tNA")) {
            Path bad = Path.of(input("bad.tsv",h+row+"\n"));
            assertThrows(java.io.IOException.class,()->PlinkDosageReports.candidates(bad,folder,panel,true,new LinkedHashMap<>()));
        }
    }
}
