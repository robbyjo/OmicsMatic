/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class MetalContrastTest {
    @TempDir Path temp;

    private static final String PAIRED = "COHORT MARKER ALLELE1 ALLELE2 STRAND STRATUM EFFECT STDERR";
    private static final String SUPPLIED = "COHORT MARKER ALLELE1 ALLELE2 STRAND EFFECT STDERR";
    private static final String FIRST = "B x A C + e43+e44 .3 .04";
    private static final String SECOND = "B x A C + e33 .2 .03";

    private String input(String header, String... rows) throws IOException {
        var text = new StringBuilder(header).append('\n');
        for (String row : rows) text.append(row).append('\n');
        return Files.writeString(Files.createTempFile(temp,"study ", ".tsv"),
                text.toString().replace(' ', '\t')).toString();
    }

    private Path run(int expected, String... options) {
        Path out = temp.resolve(UUID.randomUUID().toString());
        var args = new ArrayList<>(List.of(options));
        args.addAll(List.of("--out",out.toString(),"--no-config","--no-log"));
        var log = new ByteArrayOutputStream();
        try (var console = new PrintStream(log,true,UTF_8)) {
            assertEquals(expected,MetalNative.run(args.toArray(String[]::new),console,console),log::toString);
        }
        if (expected != 0) {
            String message = log.toString(UTF_8);
            assertTrue(message.contains(expected == 3 ? "SKIP3" : "FAIL2"),message);
            for (String name : List.of("primary.tsv","contrasts.tsv","post-gc.tsv"))
                assertFalse(Files.exists(out.resolve(name)),name);
        }
        return out;
    }

    private static Map<String,Map<String,String>> table(Path out, String file, String... keys) throws IOException {
        var lines = Files.readAllLines(out.resolve(file));
        var names = lines.get(0).split("\t",-1);
        var result = new LinkedHashMap<String,Map<String,String>>();
        for (String line : lines.subList(1,lines.size())) {
            var fields = line.split("\t",-1);
            assertEquals(names.length,fields.length,line);
            var row = new HashMap<String,String>();
            for (int i=0; i<fields.length; i++) assertNull(row.put(names[i],fields[i]),names[i]);
            var key = new StringJoiner("/");
            for (String name : keys) {
                assertNotNull(row.get(name),name);
                key.add(row.get(name));
            }
            assertNull(result.put(key.toString(),row),line);
        }
        return result;
    }

    private static Map<String,Map<String,String>> primary(Path out) throws IOException {
        return table(out,"primary.tsv","MarkerName");
    }

    private static void number(Map<String,String> row, String field, double expected) {
        assertNotNull(row.get(field),field);
        assertEquals(expected,Double.parseDouble(row.get(field)),1e-10,field);
    }

    @Test void alignsStrandAndEffectAlleleBeforePairingUnorderedStrata() throws IOException {
        String f = input(PAIRED,
                "west x C A - e33 .2 .3",
                "east x T G + e43+e44 .9 .6",
                "north x G T + e33 .1 .3",
                "south x G T + e43+e44 .1 .3",
                "east x C A - e33 .1 .8",
                "west x A C - e43+e44 -.7 .4");
        var out = run(0,"--contrast","p107","--estimates",f);
        var audit = table(out,"contrasts.tsv","COHORT","MARKER");
        assertEquals(Set.of("west/x","east/x","north/x","south/x"),audit.keySet());
        // Count G (the complement of the first C), preserving the first input's order.
        assertEquals("MATCHED",audit.get("west/x").get("STATUS"));
        number(audit.get("west/x"),"DELTA",.5);
        number(audit.get("west/x"),"SE",.5);
        number(audit.get("east/x"),"DELTA",-1);
        number(audit.get("east/x"),"SE",1);
        assertEquals("MISSING_FIRST",audit.get("north/x").get("STATUS"));
        assertEquals("MISSING_SECOND",audit.get("south/x").get("STATUS"));
        for (String id : List.of("north/x","south/x")) {
            assertEquals("NA",audit.get(id).get("DELTA"));
            assertEquals("NA",audit.get(id).get("SE"));
        }
        var x = primary(out).get("x");
        assertEquals("G",x.get("Allele1"));
        assertEquals("T",x.get("Allele2"));
        assertEquals("+-??",x.get("Direction"));
        number(x,"Cohorts",2);
        // Inverse variances 4 and 1 give Q = 4(.5-.2)^2 + (-1-.2)^2 = 1.8.
        number(x,"Effect",.2);
        number(x,"StdErr",Math.sqrt(.2));
        number(x,"Zscore",Math.sqrt(.2));
        number(x,"HetChiSq",1.8);
        number(x,"HetDf",1);
        number(x,"HetISq",100.*4/9);
        number(x,"log10HetP",-.745421726628619);
        assertEquals("NO",x.get("Pass"));
    }

    @Test void subtractsWithinCohortBeforePoolingWhenStratumPrecisionsDiffer() throws IOException {
        // Pooling the strata separately would give a difference near .4.
        String f = input(PAIRED,
                "A x A C + e33 .1 .01", "B x A C + e33 .4 .2",
                "A x A C + e43+e44 .2 .2", "B x A C + e43+e44 .5 .01");
        var x = primary(run(0,"--contrast","p107","--estimates",f)).get("x");
        number(x,"Effect",.1);
        number(x,"StdErr",Math.sqrt(.0401/2));
        number(x,"HetChiSq",0);
        number(x,"HetISq",0);
        number(x,"Cohorts",2);
    }

    @Test void precomputedDifferencesStillNeedAlleleAlignment() throws IOException {
        String f = input(SUPPLIED,"A x A C + .5 .5","B x G T - 1 1");
        var out = run(0,"--contrast","p107","--differences",f);
        var rows = table(out,"contrasts.tsv","COHORT","MARKER");
        assertEquals("SUPPLIED",rows.get("B/x").get("STATUS"));
        number(rows.get("B/x"),"DELTA",-1);
        var x = primary(out).get("x");
        assertEquals("+-",x.get("Direction"));
        number(x,"Effect",.2);
        number(x,"StdErr",Math.sqrt(.2));
        number(x,"HetChiSq",1.8);
    }

    @Test void usesTheUnrounded29TestCutoffAndKeepsExtremeLogProbabilities() throws IOException {
        String f = input(SUPPLIED,"A edge A C + .3135 .1","A above A C + .3134 .1",
                "A tail A C + -4 .1","A zero A C + 0 .1");
        var result = primary(run(0,"--contrast","p107","--differences",f));
        // .00171854 is greater than the printed .0017 but less than .05/29.
        number(result.get("edge"),"log10P",-2.764840073048221);
        assertEquals("YES",result.get("edge").get("Pass"));
        assertEquals("NO",result.get("above").get("Pass"));
        number(result.get("tail"),"Zscore",-40);
        number(result.get("tail"),"log10P",-349.1359764636818);
        assertEquals("YES",result.get("tail").get("Pass"));
        number(result.get("zero"),"log10P",0);
        assertEquals("0",result.get("zero").get("Direction"));
        assertEquals("NO",result.get("zero").get("Pass"));
    }

    @Test void genericContrastHonorsStratumOrderAndDeclaredFamilySize() throws IOException {
        String f = input(PAIRED,"A trait - - + low .2 .03","A trait - - + high .3 .04");
        var forward = primary(run(0,"--contrast","difference","--estimates",f,
                "--strata","high,low","--tests","1")).get("trait");
        var reverse = primary(run(0,"--contrast","difference","--estimates",f,
                "--strata","low,high","--tests","2")).get("trait");
        number(forward,"Effect",.1);
        number(reverse,"Effect",-.1);
        for (var row : List.of(forward,reverse)) {
            number(row,"StdErr",.05);
            number(row,"log10P",-1.341986084476953);
        }
        assertEquals("YES",forward.get("Pass"));
        assertEquals("NO",reverse.get("Pass"));
    }

    @Test void noMatchedCohortAndMarkerProducesAuditOnly() throws IOException {
        String f = input(PAIRED,FIRST,"A x A C + e33 .1 .1","B y A C + e33 .1 .2");
        var out = run(0,"--contrast","p107","--estimates",f);
        assertTrue(primary(out).isEmpty());
        var rows = table(out,"contrasts.tsv","COHORT","MARKER");
        assertEquals(Set.of("B/x","A/x","B/y"),rows.keySet());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void invalidLateRowsDoNotPublishPartialResults() throws IOException {
        for (String bad : List.of(FIRST,SECOND,"B x C A + e33 .1 .04",
                "B y A C + e44 .1 .1","B y A C + e43 .1 .1",
                "C x T G + e33 .1 .1","C x A G + e33 .1 .1",
                "B y - - + e33 .1 .1","B y A A + e33 .1 .1","B y A C ? e33 .1 .1",
                "B y A C + e33 NA .1","B y A C + e33 .2 0","B y A C + e33 .2 -.1",
                "B y A C + e33 .2 1e-500","B y A C + e33 .1 NaN","B y A C + e33 .1"))
            run(2,"--contrast","p107","--estimates",input(PAIRED,FIRST,SECOND,bad));
        run(2,"--contrast","p107","--differences",input(SUPPLIED,"B x A C + .2 .1","B x C A + .1 .2"));
        run(2,"--contrast","p107","--estimates",input(PAIRED.replace("EFFECT","OR"),FIRST,SECOND));
    }

    @Test void contrastRejectsPoolingOptionsAndAmbiguousInputModes() throws IOException {
        String f = input(PAIRED,FIRST,SECOND);
        String d = input(SUPPLIED,"B x A C + .1 .05");
        for (String[] extra : List.of(new String[]{"--scheme","stderr"},new String[]{"--gc","auto"},
                new String[]{"--overlap","on"},new String[]{"--qc-profile","p107"},new String[]{"--inputs",f},
                new String[]{"--tests","1"},new String[]{"--strata","e33,e43+e44"},
                new String[]{"--differences",d}))
            run(2,"--contrast","p107","--estimates",f,extra[0],extra[1]);
        run(2,"--contrast","p107");
        run(2,"--contrast","difference","--estimates",f,"--strata","e43+e44,e33");
        run(2,"--contrast","difference","--estimates",f,"--tests","2");
        run(2,"--contrast","difference","--estimates",f,"--strata","e33,e33","--tests","2");
        run(2,"--contrast","difference","--estimates",f,"--strata","e43+e44,e33","--tests","0");
    }

    @Test void missingSourceIsSkippedWithNoAnalysisTables() throws IOException {
        var out = run(3,"--contrast","p107","--estimates",temp.resolve("absent.tsv").toString());
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("skipped"));
    }
}
