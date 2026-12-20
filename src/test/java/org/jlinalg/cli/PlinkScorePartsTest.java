/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.HashMap;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

class PlinkScorePartsTest {
    @TempDir Path tmp;
    private static final String BASE = "CHR\tDIRECTORY\n6\tchr6\n1\tchr1\n";
    private static final String PSAM = "#FID\tIID\tSEX\nF\ta\t0\nG\ta\t0\n";
    private static final String HEADER = "#FID\tIID\tALLELE_CT\tDENOM\tNAMED_ALLELE_DOSAGE_SUM\tBETA_AVG\tBETA_SUM\n";
    private static final String FIRST = "F\ta\t2\t2\t1\t0.5\t1\n", SECOND = "G\ta\t2\t2\t2\t1\t2\n";

    private Map<String,String> options(int chr) {
        return new HashMap<>(Map.of("model-id","example","chromosome",""+chr,"ambiguous","drop",
                "mhc","200-300","absent","fail","missing","omit"));
    }

    // Exercise the same receipts produced by finish without requiring the optional upstream installation.
    private Path make(int chr, String id, String psam, Map<String,String> policy) throws Exception {
        Path p = Files.createDirectory(tmp.resolve("chr"+chr));
        Files.writeString(p.resolve("result.sscore"),HEADER + (chr == 6 ? SECOND+FIRST : FIRST+SECOND));
        Files.writeString(p.resolve("panel.psam"),psam);
        Files.writeString(p.resolve("result.sscore.vars"),id+"\n");
        Files.writeString(p.resolve("weights.tsv"),"ID\tA1\tBETA\n"+id+"\tA\t1\n");
        var m = new LinkedHashMap<String,Object>();
        PlinkScoreParts.finish(PlinkScoreParts.Spec.parse(policy),1,p.resolve("panel.psam"),p,m,new ArrayList<>());
        Files.writeString(p.resolve("analysis-status.json"),"{\"status\":\"completed\",\"exit_code\":0}\n");
        m.put("operation","plink-tools dosage");
        m.put("dosage_operation","score");
        m.put("upstream_engine","plink2");
        m.put("analysis_status","completed");
        m.put("output_sha256",Map.of("score-part.tsv",FollowupSupport.hash(p.resolve("score-part.tsv")),
                "analysis-status.json",FollowupSupport.hash(p.resolve("analysis-status.json"))));
        Files.writeString(p.resolve("manifest.yaml"),new org.yaml.snakeyaml.Yaml().dump(m));
        return p;
    }

    private Path pair() throws Exception {
        make(1,"rs1",PSAM,options(1));
        return make(6,"rs6","#FID IID SEX\nG a 0\nF a 0\n",options(6));
    }

    private Path run(int expected, String plan, String scope, String... extra) throws Exception {
        Path out = tmp.resolve("combined");
        Path input = Files.writeString(tmp.resolve("parts.tsv"),plan);
        var a = new ArrayList<>(List.of("--task","dosage","--operation","score-combine",
                "--parts",input.toString(),"--scope",scope,"--standardize","sample",
                "--out",out.toString(),"--no-log","--no-config"));
        a.addAll(List.of(extra));
        var log = new ByteArrayOutputStream();
        try (var stream = new PrintStream(log)) {
            assertEquals(expected,PlinkToolsCli.run(a.toArray(String[]::new),stream,stream),log::toString);
        }
        if (expected != 0) {
            assertFalse(Files.exists(out.resolve("scores.tsv")));
            assertFalse(Files.exists(out.resolve("chromosomes.tsv")));
            assertFalse(Files.exists(out.resolve("adjusted.tsv")));
            assertTrue(log.toString().contains(expected == 3 ? "SKIP3" : "FAIL2"),log::toString);
        }
        return out;
    }

    @Test void keyedJoinAndSumBeforeScaling() throws Exception {
        pair();
        Path p = run(0,BASE,"subset");
        var s = Files.readAllLines(p.resolve("scores.tsv"));
        assertTrue(s.get(1).startsWith("F\ta\t4\t4\t2.0\t"));
        assertTrue(s.get(2).startsWith("G\ta\t4\t4\t4.0\t"));
        assertEquals(-Math.sqrt(.5),Double.parseDouble(s.get(1).split("\t")[5]),1e-14);
        assertTrue(Files.readString(p.resolve("WARNINGS.md")).contains("Partial"));
        assertTrue(Files.readString(p.resolve("manifest.yaml")).contains("chr6_report_sha256"));
    }

    @ParameterizedTest @ValueSource(strings={"score-part.tsv","result.sscore","result.sscore.vars","weights.tsv","analysis-status.json","manifest.yaml"})
    void missingPrerequisite(String name) throws Exception {
        Files.delete(pair().resolve(name));
        run(3,BASE,"subset");
    }

    @ParameterizedTest @ValueSource(strings={"score-part.tsv","result.sscore","result.sscore.vars","weights.tsv","analysis-status.json","manifest.yaml"})
    void changedInputs(String name) throws Exception {
        Path p = pair().resolve(name);
        Files.writeString(p,name.equals("manifest.yaml") ? "operation: wrong\n" : Files.readString(p)+"\n");
        run(2,BASE,"subset");
    }

    @ParameterizedTest @ValueSource(strings={"model-id","missing","absent","ambiguous","mhc"})
    void inconsistentModelOrPolicy(String change) throws Exception {
        make(1,"rs1",PSAM,options(1));
        var policy = options(6);
        policy.put(change,Map.of("model-id","other","missing","mean","absent","skip","ambiguous","keep","mhc","none").get(change));
        make(6,"rs6","#FID IID SEX\nG a 0\nF a 0\n",policy);
        run(2,BASE,"subset");
    }

    @Test void markerAcrossChromosomes() throws Exception {
        make(1,"rs1",PSAM,options(1));
        make(6,"rs1","#FID IID SEX\nG a 0\nF a 0\n",options(6));
        run(2,BASE,"subset");
    }

    @ParameterizedTest @ValueSource(strings={"#IID SEX\na 1\nb 2\n","#FID IID SEX\nF a 1\n",
            "#FID IID SID\nF a s1\nG a s2\n","#FID IID\nF a\nG a\nG b\n"})
    void wrongSampleSet(String psam) {
        assertThrows(java.io.IOException.class,()->make(1,"rs1",psam,options(1)));
    }

    @ParameterizedTest @ValueSource(strings={"CHR\tDIRECTORY\n","CHR\tDIR\n1\tchr1\n",BASE+"6\tchr6\n",
            BASE+"X\tfolder\n","CHR\tDIRECTORY\n1\tchr6\n","CHR\tDIRECTORY\n1\t\n"})
    void invalidPlan(String plan) throws Exception {
        pair();
        run(2,plan,"subset");
    }

    @Test void subsetCannotClaimAllAutosomes() throws Exception {
        pair();
        run(2,BASE,"autosomes");
    }

    @Test void noPcResultsFromIncompleteDesign() throws Exception {
        pair();
        Path pcs = Files.writeString(tmp.resolve("pcs"),"FID\tIID\tPC1\nF\ta\t1\n");
        run(2,BASE,"subset","--pcs",pcs.toString());
    }

    @ParameterizedTest @ValueSource(strings={"0-1","10-9","020-100","10:90","100","-20","10-"})
    void invalidMhc(String value) {
        var opts = options(6);
        opts.put("mhc",value);
        assertThrows(java.io.IOException.class,()->PlinkScoreParts.Spec.parse(opts));
    }

    @Test void inclusiveBuildSpecificExclusionAndAmbiguousSnps() throws Exception {
        var markers = new HashMap<String,PlinkDosageReports.Marker>();
        StringBuilder input = new StringBuilder();
        for (String row : List.of("199 A G","200 G T","300 A C","301 G A","302 A T","303 T A","304 C G","305 G C")) {
            String[] f = row.split(" ");
            markers.put("v"+f[0],new PlinkDosageReports.Marker("6",f[0],f[2],f[1]));
            input.append("6 v").append(f[0]).append(" ").append(row).append(" 0.25\n");
        }
        Path p = Files.writeString(tmp.resolve("post"),input);
        var warnings = new ArrayList<String>();
        assertEquals(2,PlinkScoreWeights.prepare(p,6,markers,false,tmp,warnings,PlinkScoreParts.Spec.parse(options(6))));
        assertEquals("ID\tA1\tBETA\nv199\tA\t0.25\nv301\tG\t0.25\n",Files.readString(tmp.resolve("weights.tsv")));
        var audit = Files.readAllLines(tmp.resolve("weight-audit.tsv"));
        assertEquals(4,audit.stream().filter(s->s.endsWith("AMBIGUOUS")).count());
        assertEquals(2,audit.stream().filter(s->s.endsWith("MHC")).count());
        assertFalse(warnings.isEmpty());
        assertNull(PlinkScoreParts.Spec.parse(options(5)).exclude(230,"A","G"));
    }
}
