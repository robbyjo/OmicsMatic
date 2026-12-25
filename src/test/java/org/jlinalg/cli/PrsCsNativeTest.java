/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

/** Native posterior inference against the archived original two-chromosome runs. */
class PrsCsNativeTest {
    private static final String SOURCE="source-fbc9ec0";
    private static final String MEANS="posterior-means.tsv", DRAWS="posterior-draws.tsv";
    private static final String PSI="shrinkage.tsv", SCORE="score-weights.tsv";
    private static final String ID="chromosome\tvariant\tposition\tea\toa\treference_ea_frequency\teffect_units";
    @TempDir Path root;
    private Path data;

    @BeforeEach void prepare() throws Exception {
        data=PrsCsInputsTest.fixture(root);
    }

    private Map<String,String> request(String label) {
        var options=new LinkedHashMap<String,String>();
        options.put("engine","native");
        options.put("profile",SOURCE);
        options.put("out",root.resolve(label).toString());
        options.put("summary",data.resolve("beta-se.txt").toString());
        options.put("target-bim",data.resolve("target.bim").toString());
        options.put("reference",data.resolve("ldblk_1kg_eur").toString());
        options.put("reference-kind","1kg");
        options.put("chromosomes","1,22");
        options.put("format","beta-se");
        options.put("trait-kind","quantitative");
        options.put("sample-size","20000");
        options.put("sample-size-kind","total");
        options.put("gwas-population","synthetic");
        options.put("ld-population","synthetic");
        options.put("assembly","synthetic-coordinate-label");
        options.put("a","1");
        options.put("b","0.5");
        options.put("phi","auto");
        options.put("iterations","40");
        options.put("burnin","20");
        options.put("thin","5");
        options.put("seed","17");
        options.put("effect-units","standardized");
        options.put("posterior","both");
        options.put("write-psi","true");
        options.put("score-export","per-allele");
        options.put("unmatched","exclude-with-warning");
        options.put("palindromic","allow-upstream-with-warning");
        options.put("strand","allow-complement-with-warning");
        options.put("positions","require-match");
        options.put("p-floor","error");
        options.put("minimum-model-variants","1");
        options.put("maximum-model-variants","100");
        options.put("maximum-input-rows","1000");
        options.put("maximum-input-mib","1");
        options.put("maximum-retained-mib","16");
        options.put("maximum-line-bytes","4096");
        options.put("maximum-ld-cells","10000");
        options.put("maximum-block-snps","100");
        options.put("maximum-blocks","100");
        options.put("maximum-report-mib","16");
        options.put("maximum-posterior-cells","1000");
        return options;
    }

    private Path invoke(Map<String,String> options, int expected) throws Exception {
        var args=new ArrayList<String>();
        options.forEach((k,v)->{args.add("--"+k); args.add(v);});
        var out=Path.of(options.get("out"));
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log,true,StandardCharsets.UTF_8)) {
            int code=PrsCsToolsCli.run(args.toArray(String[]::new),stream,stream);
            String notes=Files.exists(out.resolve("WARNINGS.md")) ? Files.readString(out.resolve("WARNINGS.md")) : "";
            assertEquals(expected,code,log.toString(StandardCharsets.UTF_8)+"\n"+notes);
            if (expected==0) {
                assertFalse(notes.isBlank());
                assertFalse(Files.exists(out.resolve("upstream-mean")));
                assertFalse(Files.exists(out.resolve("upstream-draws")));
            } else {
                assertTrue(log.size()>0);
                for (String file:List.of(MEANS,DRAWS,PSI,SCORE))
                    assertFalse(Files.exists(out.resolve(file)),file);
                if (Files.exists(out.resolve("analysis-status.json")))
                    assertFalse(Files.readString(out.resolve("analysis-status.json")).contains("passed"));
            }
        }
        return out;
    }

    private static List<String[]> table(Path dir, String file, String header, int n) throws Exception {
        var rows=Files.readAllLines(dir.resolve(file));
        assertEquals(header,rows.get(0),file);
        assertEquals(n+1,rows.size(),file);
        var result=rows.stream().skip(1).map(row->row.split("\t",-1)).toList();
        for (var row:result) assertEquals(header.split("\t").length,row.length,file);
        return result;
    }

    private static List<String[]> original(String label, String kind, String phi) throws Exception {
        var rows=new ArrayList<String[]>();
        for (int chr:List.of(1,22)) {
            String name="/org/jlinalg/genetics/prscs-reference/original-outputs/"+label
                    +"/result_pst_"+kind+"_a1_b0.5_phi"+phi+"_chr"+chr+".txt";
            try (var in=PrsCsNativeTest.class.getResourceAsStream(name)) {
                assertNotNull(in,name);
                new String(in.readAllBytes(),StandardCharsets.UTF_8).lines()
                        .forEach(line->rows.add(line.strip().split("\\s+")));
            }
        }
        assertEquals(20,rows.size());
        return rows;
    }

    // The archived Python files print seven significant digits.
    private static void matches(String expected, String actual, String id) {
        double x=Double.parseDouble(expected);
        assertEquals(x,Double.parseDouble(actual),Math.abs(x)*1e-6,id);
    }

    private static List<String[]> checkMeans(Path dir, String label, String units, boolean psi) throws Exception {
        String phi=label.contains("-auto-") ? "auto" : "1e-02";
        var expected=original(label,"eff",phi);
        var means=table(dir,MEANS,ID+"\tposterior_mean_raw",20);
        for (int i=0; i<means.size(); i++) {
            var row=means.get(i);
            assertArrayEquals(Arrays.copyOf(expected.get(i),5),Arrays.copyOf(row,5));
            assertEquals(units,row[6]);
            matches(expected.get(i)[5],row[7],row[1]);
        }
        if (psi) {
            var expectedPsi=original(label,"psi",phi);
            var shrinkage=table(dir,PSI,"chromosome\tvariant\tposterior_psi_raw",20);
            for (int i=0; i<means.size(); i++) {
                var row=shrinkage.get(i);
                assertEquals(means.get(i)[0],row[0]);
                assertEquals(means.get(i)[1],row[1]);
                assertEquals(expectedPsi.get(i)[0],row[1]);
                matches(expectedPsi.get(i)[1],row[2],row[1]);
            }
        } else assertFalse(Files.exists(dir.resolve(PSI)));
        return means;
    }

    @Test void automaticMeansDrawsShrinkageAndAlleleWeightsMatchOriginal() throws Exception {
        Path dir=invoke(request("auto"),0);
        var means=checkMeans(dir,SOURCE+"-beta-se-auto-std-mean","standardized",true);
        var expected=original(SOURCE+"-beta-se-auto-std-draws","eff","auto");
        var draws=table(dir,DRAWS,ID+"\tdraw_1\tdraw_2\tdraw_3\tdraw_4",20);
        var scores=table(dir,SCORE,"variant\tea\toa\tweight\tea_frequency",20);
        assertEquals(.915,Double.parseDouble(means.get(0)[5]),1e-15);
        for (int i=0; i<means.size(); i++) {
            var mean=means.get(i);
            var draw=draws.get(i);
            assertArrayEquals(Arrays.copyOf(mean,7),Arrays.copyOf(draw,7));
            assertArrayEquals(Arrays.copyOf(expected.get(i),5),Arrays.copyOf(draw,5));
            double sum=0;
            for (int j=0; j<4; j++) {
                matches(expected.get(i)[5+j],draw[7+j],mean[1]+" draw "+(j+1));
                sum+=Double.parseDouble(draw[7+j]);
            }
            assertEquals(sum/4,Double.parseDouble(mean[7]),1e-14,mean[1]);
            var score=scores.get(i);
            assertArrayEquals(new String[]{mean[1],mean[3],mean[4]},Arrays.copyOf(score,3));
            double p=Double.parseDouble(mean[5]);
            assertEquals(p,Double.parseDouble(score[4]));
            assertEquals(sum/4/Math.sqrt(2*p*(1-p)),Double.parseDouble(score[3]),1e-14,mean[1]);
        }
    }

    @Test void fixedPerAlleleEstimatesPassThroughWithoutDoubleRescaling() throws Exception {
        var r=request("fixed");
        r.putAll(Map.of("phi","0.01","posterior","mean","effect-units","per-allele"));
        Path dir=invoke(r,0);
        var means=checkMeans(dir,SOURCE+"-beta-se-fixed-allele-mean","per-allele",true);
        var scores=table(dir,SCORE,"variant\tea\toa\tweight\tea_frequency",20);
        for (int i=0; i<means.size(); i++) {
            assertEquals(means.get(i)[1],scores.get(i)[0]);
            assertEquals(Double.parseDouble(means.get(i)[7]),Double.parseDouble(scores.get(i)[3]));
        }
        assertFalse(Files.exists(dir.resolve(DRAWS)));
    }

    @Test void legacyProfilesRespectSourceSpecificUnitsAndCapabilities() throws Exception {
        var v110=request("or");
        v110.putAll(Map.of("profile","1.1.0","legacy-use","offline-reproduction","format","or-se",
                "summary",data.resolve("or-se.txt").toString(),"trait-kind","binary","sample-size-kind","effective",
                "phi","0.01","posterior","mean","effect-units","per-allele","score-export","none"));
        checkMeans(invoke(v110,0),"1.1.0-or-se-fixed-allele-mean","per-allele",true);
        var v100=request("p");
        v100.putAll(Map.of("profile","1.0.0","legacy-use","offline-reproduction","format","beta-p",
                "summary",data.resolve("beta-p.txt").toString(),"p-floor","original-floor-with-warning",
                "posterior","mean","write-psi","false"));
        checkMeans(invoke(v100,0),"1.0.0-beta-p-auto-std-mean","standardized",false);
    }

    @Test void eachChromosomeRestartsTheSeedAndChangingItChangesTheDraws() throws Exception {
        var r=request("both");
        r.putAll(Map.of("posterior","draws","score-export","none","write-psi","false"));
        Path joint=invoke(r,0);
        assertFalse(Files.exists(joint.resolve(MEANS)));
        assertFalse(Files.exists(joint.resolve(PSI)));
        assertFalse(Files.exists(joint.resolve(SCORE)));
        var lines=Files.readAllLines(joint.resolve(DRAWS));
        assertEquals(21,lines.size());
        for (String chrom:List.of("22","1","22,1")) {
            r.put("chromosomes",chrom);
            r.put("out",root.resolve("chr"+chrom).toString());
            var expected=new ArrayList<String>();
            expected.add(lines.get(0));
            for (String c:chrom.split(",")) lines.stream().filter(s->s.startsWith(c+"\t")).forEach(expected::add);
            assertEquals(expected,Files.readAllLines(invoke(r,0).resolve(DRAWS)));
        }
        r.putAll(Map.of("seed","18","chromosomes","1,22","out",root.resolve("different").toString()));
        var changed=Files.readAllLines(invoke(r,0).resolve(DRAWS));
        assertEquals(lines.size(),changed.size());
        assertNotEquals(lines.get(1),changed.get(1));
        assertNotEquals(lines.get(12),changed.get(12));
    }

    @Test void rejectsConflictingRuntimeAndHistoricalOptions() throws Exception {
        int i=0;
        for (var edits:List.of(Map.of("home",root.resolve("missing-home").toString()),
                Map.of("legacy-use","offline-reproduction"),
                Map.of("profile","1.1.0","posterior","mean"),
                Map.of("profile","1.1.0","legacy-use","offline-reproduction"),
                Map.of("profile","1.0.0","legacy-use","offline-reproduction","posterior","mean","write-psi","false"),
                Map.of("posterior","draws"),Map.of("engine","unknown"))) {
            var r=request("conflict"+(++i));
            r.putAll(edits);
            invoke(r,2);
        }
    }

    @Test void rejectsInadequateModelAndPosteriorCapacityWithoutResults() throws Exception {
        for (String key:List.of("maximum-model-variants","maximum-ld-cells","maximum-block-snps","maximum-posterior-cells")) {
            var r=request(key);
            r.put(key,key.equals("maximum-posterior-cells") ? "99" : "1");
            invoke(r,2);
        }
    }

    @Test void malformedSelectedSummaryNeverProducesWeights() throws Exception {
        Path file=data.resolve("beta-se.txt");
        var rows=Files.readAllLines(file);
        String[] fields=rows.get(1).split(" ");
        fields[4]="NaN";
        rows.set(1,String.join(" ",fields));
        Files.write(file,rows);
        invoke(request("bad-se"),2);
    }

    @Test void damagedLdFileDoesNotProducePartialChromosomeResults() throws Exception {
        Files.write(data.resolve("ldblk_1kg_eur/ldblk_1kg_chr22.hdf5"),new byte[]{0,1,2,3});
        invoke(request("broken-panel"),2);
    }
}
