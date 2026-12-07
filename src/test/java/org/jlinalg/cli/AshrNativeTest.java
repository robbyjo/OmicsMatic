/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.LinkedHashMap;
import java.util.List;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AshrNativeTest {
    @TempDir Path tmp;

    private int run(String... args) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return AshrCli.run(args,stream,stream);
    }
    private Path table(String name,String text) throws Exception {
        return Files.writeString(tmp.resolve(name),text);
    }
    private static List<Map<String,String>> rows(Path p) throws Exception {
        var lines = Files.readAllLines(p);
        var names = lines.get(0).split("\t");
        var data = new ArrayList<Map<String,String>>();
        for (String line : lines.subList(1,lines.size())) {
            var values = line.split("\t",-1);
            assertEquals(names.length,values.length);
            var record = new LinkedHashMap<String,String>();
            for (int i=0; i<names.length; i++) record.put(names[i],values[i]);
            data.add(record);
        }
        return data;
    }
    private void check(double expected,Map<String,String> row,String field) {
        assertEquals(expected,Double.parseDouble(row.get(field)),3e-13,field);
    }

    @Test void scalarNormalConjugacyAndCredibleBounds() throws Exception {
        Path input = table("e","id\tbetahat\tsebetahat\ncase\t2\t1\n");
        Path prior = table("g","component\tweight\tmean\tsd\n1\t1\t0\t1\n");
        Path out = tmp.resolve("post");
        assertEquals(0,run("posterior","--input",input.toString(),"--prior-file",prior.toString(),
                "--ci-level","0.95","--responsibilities","true","--out",out.toString()));
        var a = rows(out.resolve("results.tsv")).get(0);
        check(1,a,"PosteriorMean");
        check(Math.sqrt(.5),a,"PosteriorSD");
        check(0,a,"lfdr");
        check(.9213503964748574,a,"PositiveProb");
        var ci = rows(out.resolve("credible-intervals.tsv")).get(0);
        assertEquals(1-1.959963984540054/Math.sqrt(2),Double.parseDouble(ci.get("lower")),0.0011);
        assertEquals(1+1.959963984540054/Math.sqrt(2),Double.parseDouble(ci.get("upper")),0.0011);
        assertEquals(1,Double.parseDouble(rows(out.resolve("responsibilities.tsv")).get(0).get("component1")));
    }
    @Test void zeroAtomMissingObservationAndTiedRunningAveragesMatchOriginal() throws Exception {
        Path input = table("effects","id\tbetahat\tsebetahat\nfirst\t1\t1\nsecond\t1\t1\nmissing\tNA\t1\n");
        Path prior = table("prior","component\tweight\tmean\tsd\natom\t0.5\t0\t0\nslab\t0.5\t0\t1\n");
        Path out = tmp.resolve("posterior");
        assertEquals(0,run("posterior","--input",input.toString(),"--prior-file",prior.toString(),"--out",out.toString()));
        var r = rows(out.resolve("results.tsv"));
        check(.23793767465598362,r.get(0),"PosteriorMean");
        check(.52412465068803271,r.get(0),"lfdr");
        check(.63821579475845647,r.get(0),"lfsr");
        check(.44410789737922823,r.get(0),"svalue");
        check(.50881052983897102,r.get(1),"svalue");
        check(.51206232534401641,r.get(0),"qvalue");
        check(.51608310045868844,r.get(1),"qvalue");
        check(.75,r.get(2),"NegativeProb");
        check(0,r.get(2),"PositiveProb");
        check(.25,r.get(2),"lfsr");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("inclusive"));
    }
    @Test void fixedUniformComponentTruncationReproducesOriginalValues() throws Exception {
        Path input = table("e","id\tbetahat\tsebetahat\ncenter\t0\t0.5\nedge\t1\t0.5\n");
        Path prior = table("g","component\tweight\ta\tb\n1\t0.3\t0\t0\n2\t0.7\t-1\t1\n");
        Path out = tmp.resolve("post");
        assertEquals(0,run("posterior","--input",input.toString(),"--prior-file",prior.toString(),"--out",out.toString()));
        var r = rows(out.resolve("results.tsv"));
        check(.41741987493767574,r.get(0),"lfdr");
        check(.33569566030409159,r.get(0),"PosteriorSD");
        check(.80545201458614646,r.get(1),"PositiveProb");
        check(.50726040805790729,r.get(1),"PosteriorMean");
        check(.35233003254550810,r.get(1),"PosteriorSD");
    }
    @Test void mixtureFitCreatesPriorThatCanBeReusedForIdenticalPosteriors() throws Exception {
        Path data = table("e","id\tbetahat\tsebetahat\na\t-3\t0.4\nb\t0.03\t0.3\nc\t2.2\t0.2\nd\t0\t0.5\n");
        Path out = tmp.resolve("fit");
        assertEquals(0,run("fit","--input",data.toString(),"--family","normal","--mixsd","0.5,2","--out",out.toString()));
        var prior = rows(out.resolve("fitted-prior.tsv"));
        assertEquals(3,prior.size());
        assertEquals(1,prior.stream().mapToDouble(x -> Double.parseDouble(x.get("weight"))).sum(),1e-12);
        Path post = tmp.resolve("reused");
        assertEquals(0,run("posterior","--input",data.toString(),"--prior-file",out.resolve("fitted-prior.tsv").toString(),"--out",post.toString()));
        var original = rows(out.resolve("results.tsv"));
        var rerun = rows(post.resolve("results.tsv"));
        assertEquals(4,original.size());
        for(int i=0; i<original.size(); i++) for (String key : List.of("PosteriorMean","PosteriorSD","PositiveProb","lfdr","lfsr"))
            check(Double.parseDouble(original.get(i).get(key)),rerun.get(i),key);
    }
    @Test void sourceMissingComponentMatrixPreservesColumnMajorReplacement() throws Exception {
        Path data=table("obs","id\tbetahat\tsebetahat\nvalid\t1\t1\na\tNA\t1\nb\t0\tNA\n");
        Path prior=table("prior","component\tweight\tmean\tsd\n1\t0.2\t0\t0\n2\t0.8\t0\t1\n");
        Path out=tmp.resolve("recycled");
        assertEquals(0,run("posterior","--input",data.toString(),"--prior-file",prior.toString(),
                "--responsibilities","true","--out",out.toString()));
        var weights=rows(out.resolve("responsibilities.tsv"));
        check(.2,weights.get(1),"component1"); check(.2,weights.get(1),"component2");
        check(.8,weights.get(2),"component1"); check(.8,weights.get(2),"component2");
        assertEquals("NA",rows(out.resolve("likelihood.tsv")).get(0).get("loglik"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("nonunit"));
    }
    @Test void emptyOrMissingInputsLeaveDurableDiagnosticsAndProtectExistingBundles() throws Exception {
        Path out = tmp.resolve("absent");
        assertEquals(3,run("fit","--input",tmp.resolve("missing.tsv").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
        Path allMissing = table("e","id\tbetahat\tsebetahat\na\tNA\t1\n");
        Path fail = tmp.resolve("failed");
        assertEquals(2,run("fit","--input",allMissing.toString(),"--out",fail.toString()));
        assertFalse(Files.exists(fail.resolve("results.tsv")));
        assertTrue(Files.readString(fail.resolve("WARNINGS.md")).contains("No finite effects"));
        byte[] before = Files.readAllBytes(fail.resolve("manifest.yaml"));
        assertEquals(2,run("fit","--input",allMissing.toString(),"--out",fail.toString()));
        assertTrue(Arrays.equals(before,Files.readAllBytes(fail.resolve("manifest.yaml"))));
    }
}
