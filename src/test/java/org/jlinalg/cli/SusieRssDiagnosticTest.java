/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import javax.xml.parsers.DocumentBuilderFactory;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class SusieRssDiagnosticTest {
    @TempDir Path root;
    private static final String SIZE_UNKNOWN = "not-provided";
    private static final String SUMMARY = "variant_id\tz\nlate\t3\nearly\t1\n";

    private static String matrix(double r) {
        return "variant_id\tlate\tearly\nlate\t1\t"+r+"\nearly\t"+r+"\t1\n";
    }

    private Path run(String name,int expected,String variants,String ld,String size,String... options)
            throws Exception {
        Path input = root.resolve(name+"-stats.tsv"), panel = root.resolve(name+"-panel.tsv");
        Path out = root.resolve(name);
        if (variants != null) Files.writeString(input,variants);
        if (ld != null) Files.writeString(panel,ld);
        var args = new ArrayList<>(List.of("--variants",input.toString(),"--ld",panel.toString(),
                "--sample-size",size,"--out",out.toString(),"--no-config","--no-log"));
        args.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var stream = new PrintStream(bytes,true,StandardCharsets.UTF_8)) {
            assertEquals(expected,SusieRssDiagnostic.run(args.toArray(String[]::new),stream,stream),
                    () -> bytes.toString(StandardCharsets.UTF_8));
        }
        assertFalse(Files.exists(out.resolve("work")));
        if (expected != 0) {
            String marker = expected==3 ? "SKIP3" : "FAIL2";
            assertTrue(bytes.toString(StandardCharsets.UTF_8).contains(marker));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(marker));
            for (String f : List.of("variants.tsv","mixture.tsv","diagnostic.svg","diagnostic.tsv","regularized.tsv"))
                assertFalse(Files.exists(out.resolve(f)),f);
        } else assertTrue(Files.isRegularFile(out.resolve("diagnostic.tsv")));
        return out;
    }

    private static List<Map<String,String>> read(Path dir,String file) throws Exception {
        var lines = Files.readAllLines(dir.resolve(file+".tsv"));
        String[] columns = lines.get(0).split("\t",-1);
        var data = new ArrayList<Map<String,String>>();
        for (int i=1;i<lines.size();i++) {
            String[] values = lines.get(i).split("\t",-1);
            assertEquals(columns.length,values.length);
            var row = new LinkedHashMap<String,String>();
            for (int j=0;j<columns.length;j++) assertNull(row.put(columns[j],values[j]));
            data.add(row);
        }
        return data;
    }

    private static double number(Map<String,String> row,String key) {
        return Double.parseDouble(row.get(key));
    }

    @Test void fixedSWithSampleAdjustmentPreservesInputAndOrder() throws Exception {
        var out = run("adjusted",0,SUMMARY,matrix(-.75),"11","--s",".2");
        var summary = read(out,"diagnostic").get(0);
        assertEquals("fixed",summary.get("method"));
        assertEquals(.2,number(summary,"s_used"));
        var data = read(out,"variants");
        assertEquals(List.of("late","early"),data.stream().map(r -> r.get("variant_id")).toList());
        // n=11. z1 *= sqrt(10/(9+9)), z2 *= sqrt(10/(1+9)).
        double[] z = {Math.sqrt(5),1};
        double r = -.6, variance = .64;
        for (int i=0;i<2;i++) {
            var row = data.get(i);
            double mean = r*z[1-i];
            assertEquals(i==0 ? 3 : 1,number(row,"input_z"));
            assertEquals(z[i],number(row,"z"),1e-12);
            assertEquals(mean,number(row,"condmean"),1e-12);
            assertEquals(variance,number(row,"condvar"),1e-12);
            assertEquals((z[i]-mean)/.8,number(row,"z_std_diff"),1e-12);
        }
        var mixture = read(out,"mixture");
        assertTrue(mixture.stream().allMatch(rw -> number(rw,"weight")>=0));
        assertEquals(1,mixture.stream().mapToDouble(rw -> number(rw,"weight")).sum(),1e-12);
    }

    @Test void partialLikelihoodUsesOnlyNullSpaceAndRetainsTheUnboundedEstimate() throws Exception {
        var out = run("singular",0,SUMMARY,matrix(1),SIZE_UNKNOWN,"--method","null-partialmle");
        var fit = read(out,"diagnostic").get(0);
        // The null vector is (1,-1)/sqrt(2), with squared z projection (3-1)^2/2.
        assertEquals("1",fit.get("rank"));
        assertEquals(2,number(fit,"s"),1e-12);
        assertEquals(.8,number(fit,"s_used"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("0.8"));
        var rows = read(out,"variants");
        assertEquals(.2,number(rows.get(0),"condmean"),1e-12);
        assertEquals(.6,number(rows.get(1),"condmean"),1e-12);
        assertEquals(.96,number(rows.get(0),"condvar"),1e-12);
        var full = run("full",0,SUMMARY,matrix(.7),SIZE_UNKNOWN,"--operation","estimate","--method","null-partialmle");
        var fullFit = read(full,"diagnostic").get(0);
        assertEquals("2",fullFit.get("rank"));
        assertEquals(0,number(fullFit,"s"));
        assertEquals("NA",fullFit.get("s_used"));
        assertFalse(Files.exists(full.resolve("variants.tsv")));
        assertFalse(Files.exists(full.resolve("diagnostic.svg")));
    }

    @Test void fullAndConditionalLikelihoodAgreeWithAnalyticOptimumAndRegularizeOnce() throws Exception {
        // With z=(.8,0), both derivatives vanish at rho^2 = 1-.8^2 = .36.
        String stats = "variant_id\tz\nlate\t.8\nearly\t0\n";
        Path out = run("once",0,stats,matrix(.9),SIZE_UNKNOWN,"--operation","regularize");
        var fit = read(out,"diagnostic").get(0);
        double s = number(fit,"s");
        assertEquals(1.0/3,s,1e-6);
        assertEquals(0,number(fit,"s_after_one_pass"),1e-6);
        var panel = read(out,"regularized");
        assertEquals("late",panel.get(0).get("variant_id"));
        assertEquals("early",panel.get(1).get("variant_id"));
        assertEquals(1,number(panel.get(0),"late"));
        assertEquals(1,number(panel.get(1),"early"));
        assertEquals(.9*(1-s),number(panel.get(0),"early"),1e-14);
        assertEquals(.9*(1-s),number(panel.get(1),"late"),1e-14);
        assertFalse(Files.exists(out.resolve("variants.tsv")));
        assertEquals(matrix(.9),Files.readString(root.resolve("once-panel.tsv")));
        var pseudo = run("pseudo",0,stats,matrix(.9),SIZE_UNKNOWN,"--operation","estimate","--method","null-pseudomle");
        assertEquals(1.0/3,number(read(pseudo,"diagnostic").get(0),"s"),1e-6);
    }

    @Test void adversePostCheckPublishesNoPartiallyWrittenMatrix() throws Exception {
        // Negative direction (-1,1,1) has zero z projection. MLE needs little regularization.
        String ld = "variant_id\ta\tb\tc\na\t1\t.9\t.9\nb\t.9\t1\t-.9\nc\t.9\t-.9\t1\n";
        Path out = run("indefinite",2,"variant_id\tz\na\t1\nb\t1\nc\t0\n",ld,SIZE_UNKNOWN,
                "--operation","regularize");
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("still indefinite"));
    }

    @Test void explicitZeroReplacementKeepsTheMissingValueVisible() throws Exception {
        String stats = SUMMARY.replace("early\t1","early\tNA");
        run("reject",2,stats,matrix(.5),"100","--s","1");
        var out = run("replace",0,stats,matrix(.5),"100","--s","1","--missing-z","zero");
        var row = read(out,"variants").get(1);
        assertEquals("NA",row.get("input_z"));
        assertEquals(0,number(row,"z"));
        assertEquals(0,number(row,"condmean"),1e-12);
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NA z"));
    }

    @Test void residualOutlierWithoutSwitchAndSafeSvgLabels() throws Exception {
        String id = "rs<&>\"'01";
        String stats = SUMMARY.replace("late",id);
        var out = run("outlier",0,stats,matrix(.8).replace("late",id),SIZE_UNKNOWN,
                "--s","1","--test-count","10");
        var row = read(out,"variants").get(0);
        assertEquals(id,row.get("variant_id"));
        // s=1 removes all conditional association. Both signs have identical mixture likelihoods.
        assertEquals(0,number(row,"logLR"),1e-12);
        assertEquals("false",row.get("possible_switch"));
        assertEquals(.00269979606326019,number(row,"two_sided_p"),1e-12);
        assertEquals(.0269979606326019,number(row,"bonferroni_p"),1e-12);
        assertEquals("true",row.get("bonferroni_outlier"));
        assertEquals(1,number(read(out,"variants").get(1),"bonferroni_p"));
        var svg = out.resolve("diagnostic.svg");
        String text = Files.readString(svg);
        assertTrue(text.contains("rs&lt;&amp;&gt;"));
        var parser = DocumentBuilderFactory.newDefaultInstance();
        parser.setFeature("http://apache.org/xml/features/disallow-doctype-decl",true);
        var doc = parser.newDocumentBuilder().parse(svg.toFile());
        assertTrue(doc.getDocumentElement().getTextContent().contains(id));
    }

    @Test void absentInputSkipsButMismatchedOrderFails() throws Exception {
        run("noVariants",3,null,matrix(.1),"10");
        run("noLd",3,SUMMARY,null,"10");
        run("wrongOrder",2,SUMMARY,matrix(.1).replace("late\tearly","early\tlate"),"10");
    }

    @ParameterizedTest @ValueSource(strings={"--method unknown","--s -1","--s NaN","--s .1 --method null-mle",
            "--test-count 1","--alpha 1","--alpha 0","--r-tol 0","--max-iterations 0","--operation typo",
            "--operation estimate --s .3","--operation regularize --method null-partialmle",
            "--operation estimate --alpha .05"})
    void invalidOptionsNeverPublish(String flags) throws Exception {
        run("bad",2,SUMMARY,matrix(.35),"100",flags.split(" "));
    }

    @Test void invalidSampleSizeNeverPublishes() throws Exception {
        run("tooSmall",2,SUMMARY,matrix(.35),"1");
    }
}
