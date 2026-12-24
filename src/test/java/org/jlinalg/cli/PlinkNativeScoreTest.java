/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Map;
import java.util.stream.Collectors;
import java.util.stream.IntStream;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import org.yaml.snakeyaml.Yaml;

import static org.junit.jupiter.api.Assertions.*;

class PlinkNativeScoreTest {
    @TempDir Path tmp;
    private static final String HEADER = "##fileformat=VCFv4.2\n"
            + "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
            + "##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"ALT dosage\">\n"
            + "##FORMAT=<ID=GP,Number=G,Type=Float,Description=\"Genotype probabilities\">\n"
            + "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t";
    private static final String SITE = "1\t10\tx\tA\tG\t.\tPASS\t.\t";
    private static final String TWO = HEADER + "a\tb\n" + SITE + "DS\t0.5\t2\n";
    private static final String X = "1 x 10 G A 2\n";

    private Path run(int expected, String name, String... args) throws Exception {
        Path out = tmp.resolve(name);
        var options = new ArrayList<>(List.of("--task","dosage","--out",out.toString(),"--no-config","--no-log"));
        options.addAll(List.of(args));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected,PlinkToolsCli.run(options.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected != 0) {
            String tag = expected == 3 ? "SKIP3" : "FAIL2";
            assertTrue(log.toString().contains(tag),log::toString);
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(tag));
            for (String file : List.of("result.sscore","scores.tsv","score-part.tsv","chromosomes.tsv"))
                assertFalse(Files.exists(out.resolve(file)),file);
        }
        return out;
    }

    private Path score(int expected, String name, int chr, String vcf, String weights, String field,
                       String missing, String... extra) throws Exception {
        Path panel = tmp.resolve(name+".vcf");
        if (vcf != null) Files.writeString(panel,vcf);
        Path input = Files.writeString(tmp.resolve(name+".txt"),weights);
        var args = new ArrayList<>(List.of("--operation","score","--engine","native",
                "--vcf",panel.toString(),"--dosage",field,"--weights",input.toString(),
                "--chromosome",""+chr,"--model-id","study","--missing",missing,
                "--absent","skip","--ambiguous","drop","--mhc","200-300"));
        args.addAll(List.of(extra));
        return run(expected,name,args.toArray(String[]::new));
    }

    private void check(Path out, int row, String iid, int observed, int denom, double named, double sum)
            throws Exception {
        String[] f = Files.readAllLines(out.resolve("result.sscore")).get(row).split("\t");
        assertEquals("0",f[0]);
        assertEquals(iid,f[1]);
        assertEquals(observed,Integer.parseInt(f[2]));
        assertEquals(denom,Integer.parseInt(f[3]));
        assertEquals(named,Double.parseDouble(f[4]),1e-14);
        if (denom == 0) assertTrue(f[5].equals("NA") || f[5].equalsIgnoreCase("NaN"));
        else assertEquals(sum / denom,Double.parseDouble(f[5]),1e-14);
        assertEquals(sum,Double.parseDouble(f[6]),1e-14);
    }

    @Test void signedEffectsUseBothOrientationsAndObservedDenominators() throws Exception {
        String panel = HEADER + "a\tb\tc\n" + SITE + "GT:DS\t0/0:0.1\t0/1:.\t./.:.\n"
                + "1\t20\ty\tC\tT\t.\tPASS\t.\tDS\t0.25\t.\t.\n";
        Path out = score(0,"omit",1,panel,"1 y 20 C T -0.5\n" + X,"DS","omit");
        double alt = 1638.0 / 16384; // PGEN precision for 0.1.
        check(out,1,"a",4,4,alt+1.75,2*alt-0.875);
        check(out,2,"b",2,2,1,2);
        check(out,3,"c",0,0,0,0);
        String warnings = Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(warnings.contains("zero total DENOM") && warnings.contains("Used GT for 1"));
        Map<?,?> m = new Yaml().load(Files.readString(out.resolve("manifest.yaml")));
        assertEquals("java",m.get("engine"));
        assertEquals("java-dosage-v1",m.get("score_engine"));
        assertFalse(m.containsKey("upstream_engine"));
    }

    @Test void gpNormalizesMassUsesCalledFallbackAndHonorsZeroMass() throws Exception {
        String panel = HEADER + "a\tb\tc\n" + SITE
                + "GT:DS:GP\t0/0:2:0.4,0.2,0\t1/1:0:.\t1/1:1:0,0,0\n";
        Path out = score(0,"gp",1,panel,X,"GP","omit");
        double alt = 5461.0 / 16384;
        check(out,1,"a",2,2,alt,2*alt);
        check(out,2,"b",2,2,2,4);
        check(out,3,"c",0,0,0,0);
    }

    @Test void meanUsesCalledEffectDosagesAndOneCopyAtAllMissingSites() throws Exception {
        String ids = IntStream.range(0,50).mapToObj(i -> "s"+i).collect(Collectors.joining("\t"));
        String panel = HEADER + ids + "\n" + SITE + "DS\t." + "\t0.25".repeat(49) + "\n"
                + "1\t20\ty\tC\tT\t.\tPASS\t.\tDS" + "\t.".repeat(50) + "\n";
        Path out = score(0,"mean",1,panel,"1 x 10 A G -0.5\n1 y 20 T C 0.125\n","DS","mean");
        check(out,1,"s0",0,4,0,-0.75);
        check(out,2,"s1",2,4,1.75,-0.75);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("no observed alleles"));
    }

    @Test void filtersAreAuditedBeforeScoring() throws Exception {
        String panel = HEADER + "a\tb\n"
                + "6\t199\tkeep\tA\tG\t.\tPASS\t.\tDS\t1\t0.5\n"
                + "6\t200\tmhc\tA\tG\t.\tPASS\t.\tDS\t2\t1\n"
                + "6\t301\tpal\tA\tT\t.\tPASS\t.\tDS\t2\t1\n";
        Path out = score(0,"filtered",6,panel,
                "6 mhc 200 A G 10\n6 pal 301 T A 10\n6 lost 100 G A 10\n6 keep 199 A G -1\n","DS","omit");
        check(out,1,"a",2,2,1,-1);
        assertEquals(List.of("keep"),Files.readAllLines(out.resolve("result.sscore.vars")));
        String audit = Files.readString(out.resolve("weight-audit.tsv"));
        for (String reason : List.of("MHC","AMBIGUOUS","ABSENT_ID","A1_REF"))
            assertTrue(audit.contains("\t"+reason+"\n"),audit);
    }

    private Path pair() throws Exception {
        score(0,"chr1",1,TWO,X,"DS","omit");
        return score(0,"chr2",2,HEADER + "b\ta\n2\t30\tz\tT\tC\t.\tPASS\t.\tDS\t1\t2\n",
                "2 z 30 C T -0.5\n","DS","omit");
    }

    private Path combine(int code) throws Exception {
        Path plan = Files.writeString(tmp.resolve("parts.tsv"),"CHR\tDIRECTORY\n2\tchr2\n1\tchr1\n");
        return run(code,"joined","--operation","score-combine","--scope","subset",
                "--standardize","none","--parts",plan.toString());
    }

    @Test void combinesNativeReceiptsBySampleAcrossReorderedChromosomes() throws Exception {
        pair();
        var out = combine(0);
        assertEquals(List.of("FID\tIID\tALLELE_CT\tDENOM\tBETA_SUM\tZ","0\ta\t4\t4\t0.0\tNA",
                "0\tb\t4\t4\t3.5\tNA"),Files.readAllLines(out.resolve("scores.tsv")));
    }

    @ParameterizedTest @ValueSource(strings={"engine","score_engine","upstream_engine"})
    void rejectsUnrecognizedOrConflictingProvenance(String key) throws Exception {
        Path path = pair().resolve("manifest.yaml");
        var yaml = new Yaml();
        Map<String,Object> manifest = yaml.load(Files.readString(path));
        manifest.put(key,key.equals("upstream_engine") ? "plink2" : "unknown");
        Files.writeString(path,yaml.dump(manifest));
        combine(2);
    }

    @ParameterizedTest @ValueSource(strings={"1 x 11 G A 1\n","1 x 10 G C 1\n","1 x 10 G A 1e308\n",
            "1 x 10 G A NaN\n",X+X,"1 absent 9 G A 2\n"})
    void rejectsBadWeightsAndScoreOverflow(String weights) throws Exception {
        score(2,"bad",1,TWO,weights,"DS","omit");
    }

    @Test void missingInputsInvalidDosagesAndRuntimeOptionsHaveDistinctFailures() throws Exception {
        score(3,"absent",1,null,X,"DS","omit");
        score(2,"range",1,TWO.replace("0.5","2.1"),X,"DS","omit");
        score(2,"small",1,TWO,X,"DS","mean");
        score(2,"runtime",1,TWO,X,"DS","omit","--threads","2");
    }
}
