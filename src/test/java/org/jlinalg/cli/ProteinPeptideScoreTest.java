/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static java.nio.charset.StandardCharsets.UTF_8;
import static org.junit.jupiter.api.Assertions.*;

class ProteinPeptideScoreTest {
    @TempDir Path temp;
    private static final String GROUPS =
            "id\tPeptide IDs\tPeptide is razor\tOnly identified by site\tReverse\tPotential contaminant\tScore\tQ-value\tName\n"
            + "10\t7;8\tTrue;True\t\t\t\t4.50\t0.4\t\"target\"\n"
            + "11\t8;9\tFalse;True\t\t\t\t3\t0.3\t\n"
            + "12\t10\tTrue\t\t+\t\t2\t0.2\tdecoy\n"
            + "13\t11\tTrue\t+\t\t\t-2\t1\tsite\n"
            + "14\t12\tTrue\t\t\t+\t1\t0.1\tcontaminant\n";
    // Peptide 8 is shared. Peptide 9 has just one exported group but is marked non-unique.
    private static final String PEPTIDES =
            "id\tSequence\tPEP\tProtein group IDs\tUnique (Groups)\n"
            + "9\tCCCCC\t0.01\t11\tno\n"
            + "8\tAAAAA\t0.1\t11;10\tno\n"
            + "7\tDDDDD\t1e-3\t10\tyes\n"
            + "10\tEEEEE\t1\t12\tyes\n"
            + "11\tFFFFF\t0.2\t13\tyes\n"
            + "12\tGGGGG\t0.1\t14\tyes\n";

    private Path input(String text) throws IOException {
        Path p = temp.resolve(UUID.randomUUID()+".tsv.gz");
        if (text!=null) try (var stream = new GZIPOutputStream(Files.newOutputStream(p))) {
            stream.write(text.getBytes(UTF_8));
        }
        return p;
    }

    private Path run(int code, String... args) throws IOException {
        Path dest = temp.resolve(UUID.randomUUID().toString());
        var cli = new ArrayList<>(List.of(args));
        cli.addAll(List.of("--out",dest.toString()));
        var messages = new ByteArrayOutputStream();
        try (var log = new PrintStream(messages,true,UTF_8)) {
            assertEquals(code,ProteinGroupsCli.run(cli.toArray(String[]::new),log,log),messages::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) {
            String label = code==3 ? "SKIP3" : "FAIL2";
            assertTrue(messages.toString(UTF_8).contains(label));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains(label));
            try (var files = Files.walk(dest)) {
                assertTrue(files.noneMatch(p -> p.toString().endsWith(".tsv")));
            }
        }
        return dest;
    }

    private Path score(int code, String groups, String peptides, String... extra) throws IOException {
        var args = new ArrayList<>(List.of("score","--input",input(groups).toString(),
                "--peptides",input(peptides).toString()));
        args.addAll(List.of(extra));
        return run(code,args.toArray(String[]::new));
    }

    // MaxQuant uses literal tabs, so preserve quote characters and trailing empty fields.
    private static Map<String,Map<String,String>> table(Path out, String file) throws IOException {
        var rows = new LinkedHashMap<String,Map<String,String>>();
        var lines = Files.readAllLines(out.resolve(file+".tsv"));
        String[] header = lines.get(0).split("\t",-1);
        assertEquals(header.length,new HashSet<>(List.of(header)).size());
        for (String line : lines.subList(1,lines.size())) {
            String[] cells = line.split("\t",-1);
            assertEquals(header.length,cells.length);
            var row = new HashMap<String,String>();
            for (int i=0; i<header.length; i++) row.put(header[i],cells[i]);
            assertNull(rows.put(row.get("id"),row));
        }
        return rows;
    }

    private static double value(Map<String,String> row, String key) {
        return Double.parseDouble(row.get(key));
    }

    private static void excluded(Map<String,String> row, String status, double original) {
        assertEquals(status,row.get("status"));
        assertEquals("0",row.get("used_peptides"));
        assertEquals("0",row.get("zero_peps"));
        for (String key : List.of("raw_score","score","delta")) assertEquals("NA",row.get(key));
        assertEquals(original,value(row,"reported_score"));
    }

    @Test void razorKeepsOneOwnerAndPreservesOriginalFields() throws IOException {
        Path dest = score(0,GROUPS,PEPTIDES);
        var rows = table(dest,"scores");
        assertEquals(Set.of("10","11","12","13","14"),rows.keySet());
        var first = rows.get("10");
        assertEquals("SCORED",first.get("status"));
        assertEquals("2",first.get("used_peptides"));
        assertEquals("0",first.get("zero_peps"));
        assertEquals(4.0,value(first,"score"),1e-12);
        assertEquals(4.5,value(first,"reported_score"));
        assertEquals(-0.5,value(first,"delta"),1e-12);
        assertEquals(2.0,value(rows.get("11"),"score"),1e-12);
        excluded(rows.get("13"),"SITE_ONLY",-2);
        var exported = table(dest,"rescored");
        assertEquals(Set.of("10","11","12","14"),exported.keySet());
        var target = exported.get("10");
        assertEquals("4.50",target.get("Original Score"));
        assertEquals("0.4",target.get("Original Q-value"));
        assertFalse(target.containsKey("Q-value"));
        assertEquals(4.0,value(target,"Score"),1e-12);
        assertEquals("\"target\"",target.get("Name"));
        assertEquals("",exported.get("11").get("Name"));
        assertEquals("+",exported.get("12").get("Reverse"));
        assertEquals("+",exported.get("14").get("Potential contaminant"));
    }

    @Test void assignmentChangesThePeptideSetWithoutInferringUniqueness() throws IOException {
        Path all = score(0,GROUPS,PEPTIDES,"--assignment","all");
        var shared = table(all,"scores").get("11");
        assertEquals("2",shared.get("used_peptides"));
        assertEquals(3.0,value(shared,"score"),1e-12);
        Path unique = score(0,GROUPS,PEPTIDES,"--assignment","unique");
        var rows = table(unique,"scores");
        assertEquals(3.0,value(rows.get("10"),"score"),1e-12);
        excluded(rows.get("11"),"NO_PEPTIDES",3);
        assertEquals(Set.of("10","12","14"),table(unique,"rescored").keySet());
    }

    @Test void exactZeroAndTinyProbabilitiesStayFiniteAndCapOnlyOnRequest() throws IOException {
        String p = PEPTIDES.replace("1e-3","0").replace("0.1\t11;10","1e-300\t11;10");
        double limit = -Math.log10(Double.MIN_VALUE);
        for (String cap : List.of("none","double")) {
            Path out = score(0,GROUPS,p,"--cap",cap,"--assignment","razor");
            var row = table(out,"scores").get("10");
            assertEquals("1",row.get("zero_peps"));
            assertEquals(limit+300,value(row,"raw_score"),1e-10);
            double expected = cap.equals("double") ? limit : limit+300;
            assertEquals(expected,value(row,"score"),1e-10);
            assertEquals(expected,value(table(out,"rescored").get("10"),"Score"),1e-10);
        }
    }

    @Test void noQColumnAndSubnormalProbability() throws IOException {
        Path out = score(0,GROUPS.replace("Q-value","other"),PEPTIDES.replace("1e-3","4.9e-324"));
        var row = table(out,"rescored").get("10");
        assertFalse(row.containsKey("Original Q-value"));
        assertEquals("0.4",row.get("other"));
        assertEquals(1-Math.log10(2*Double.MIN_VALUE),value(row,"Score"),1e-10);
    }

    @Test void signedScoreHandoffRequiresOptInAndExcludesDecoysAndContaminants() throws IOException {
        Path out = score(0,GROUPS,PEPTIDES,"--divisor","0.1");
        var rows = table(out,"rescored");
        assertEquals(2.0,value(rows.get("10"),"Score"),1e-12);
        assertEquals(-1.0,value(rows.get("12"),"Score"),1e-12);
        String file = out.resolve("rescored.tsv").toString();
        run(2,"fdr","--input",file);
        run(2,"fdr","--input",file,"--signed-scores","no");
        run(2,"fdr","--input",file,"--signed-scores","sometimes");
        Path fdr = run(0,"fdr","--input",file,"--signed-scores","yes");
        assertEquals(Set.of("10","11"),table(fdr,"selected").keySet());
        var decoy = table(fdr,"groups").get("12");
        assertEquals("NA",decoy.get("reported_q"));
        assertEquals(1.0/3,value(decoy,"q_value"),1e-12);
        assertEquals("NO_Q",decoy.get("reported_match"));
    }

    @Test void negativeScoreTieEntersAsOneFdrBlock() throws IOException {
        String p = PEPTIDES.replace("0.01\t11\tno","1\t11\tno");
        Path out = score(0,GROUPS,p,"--divisor","0.1");
        Path fdr = run(0,"fdr","--input",out.resolve("rescored.tsv").toString(),
                "--signed-scores","yes","--fdr","0.3");
        var rows = table(fdr,"groups");
        assertEquals(value(rows.get("11"),"q_value"),value(rows.get("12"),"q_value"));
        assertEquals(Set.of("10"),table(fdr,"selected").keySet());
    }

    @Test void missingEitherTableSkips() throws IOException {
        score(3,null,PEPTIDES);
        score(3,GROUPS,null);
    }

    @ParameterizedTest
    @ValueSource(strings={"0","-0.1","1.1","NaN","Infinity","1e-500"})
    void invalidDivisor(String v) throws IOException {
        score(2,GROUPS,PEPTIDES,"--divisor",v);
    }

    @ParameterizedTest
    @ValueSource(strings={"","-0.1","1.01","NaN","Infinity","1e-500","NA"})
    void invalidPep(String v) throws IOException {
        score(2,GROUPS,PEPTIDES.replace("1e-3",v));
    }

    @Test void unknownOptionsAndAmbiguousColumns() throws IOException {
        score(2,GROUPS,PEPTIDES,"--assignment","guess");
        score(2,GROUPS,PEPTIDES,"--cap","100");
        score(2,GROUPS.replace("Name","Original Score"),PEPTIDES);
        score(2,GROUPS.replace("Name","Original Q-value"),PEPTIDES);
        score(2,GROUPS.replace("Name","Score"),PEPTIDES);
        score(2,GROUPS,PEPTIDES.replace("PEP","id"));
        score(2,GROUPS,PEPTIDES.replace("Sequence","Other"));
    }

    @ParameterizedTest
    @ValueSource(strings={"7", "7;7", "7;08", "7; 8", "7;-8", "7;", "7;999", "9;8"})
    void malformedOrUnmatchedMembership(String ids) throws IOException {
        score(2,GROUPS.replace("7;8",ids),PEPTIDES);
    }

    @Test void ambiguousOwnershipAndInconsistentLinks() throws IOException {
        score(2,GROUPS.replace("False;True","True;True"),PEPTIDES);
        score(2,GROUPS.replace("True;True","True;False"),PEPTIDES);
        score(2,GROUPS.replace("False;True","False"),PEPTIDES);
        score(2,GROUPS.replace("False;True","?;True"),PEPTIDES);
        score(2,GROUPS,PEPTIDES.replace("11;10\tno","11;10\tyes"));
        score(2,GROUPS,PEPTIDES.replace("11;10","11;10;14"));
        score(2,GROUPS,PEPTIDES.replace("11;10","11;10;10"));
        score(2,GROUPS,PEPTIDES.replace("11;10","11"));
        score(2,GROUPS,PEPTIDES.replace("11;10","11;10;999"));
        score(2,GROUPS,PEPTIDES.replace("14\tyes","14\tmaybe"));
    }

    @Test void duplicateIdentitiesAndLateBadRowsWithdrawProducts() throws IOException {
        score(2,GROUPS,PEPTIDES.replace("GGGGG","CCCCC"));
        score(2,GROUPS,PEPTIDES.replace("GGGGG","gGGGG"));
        score(2,GROUPS,PEPTIDES.replace("12\tGGGGG","9\tGGGGG"));
        score(2,GROUPS.replace("14\t12\tTrue","10\t12\tTrue"),PEPTIDES);
        score(2,GROUPS+"short\n",PEPTIDES);
        score(2,GROUPS,PEPTIDES+"short\n");
    }
}
